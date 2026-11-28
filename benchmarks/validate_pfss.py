#!/usr/bin/env python3
"""Untimed acceptance checks for the benchmark's pixels and tracing adapters.

Run in the frozen benchmark environment. Synthetic validation is deliberately
small and separate from performance measurements and step sensitivity studies.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from benchmark_pfss import configure_environment, sha, write_json


def invoke(solver, folder, name, config, timeout):
    path = folder/f'{name}.txt'
    path.write_text(''.join(f'{k} {v}\n' for k, v in config.items()))
    started = perf_counter()
    with open(folder/f'{name}.log', 'w') as log:
        result = subprocess.run([str(solver), str(path)], cwd=REPO, stdout=log,
                                stderr=subprocess.STDOUT, timeout=timeout)
    if result.returncode:
        raise RuntimeError(f'C++ validation failed; see {folder/name}.log')
    return perf_counter()-started


def line_xyz(line):
    import numpy as np
    return np.column_stack((line._x, line._y, line._z))


def analytic_dipole(xyz, rss=2.5):
    """Unit polar Br at r=1, zero tangential field at r=rss."""
    import numpy as np
    r = np.linalg.norm(xyz, axis=-1)
    mu = xyz[..., 2]/r
    den = 1+2*rss**3
    br = mu*(1+2*rss**3/r**3)/den
    bt = np.sqrt(1-mu**2)*(rss**3/r**3-1)/den
    return np.column_stack((br, bt, np.zeros_like(br)))


def invariant_drift(xyz, rss=2.5):
    import numpy as np
    r = np.linalg.norm(xyz, axis=1)
    q = (1-(xyz[:, 2]/r)**2)*(r*r+2*rss**3/r)
    return float(np.ptp(q)/np.mean(q)) if len(q) and np.mean(q) else 0.0


def run(args):
    root = args.outdir.resolve()
    folder = root/'validation'
    folder.mkdir(parents=True, exist_ok=True)
    configure_environment(root, 1)
    import numpy as np
    import pfsspy
    import sunpy.map
    import astropy.units as u
    from astropy.io import fits
    from astropy.utils import iers
    iers.conf.auto_download = False
    from benchmark_pfss import canonical_header, source_map
    # Use the sibling module: some scientific environments install an unrelated
    # top-level ``benchmarks`` package that shadows this namespace directory.
    from pfss_worker import CachedFortranTracer
    import threadpoolctl

    result = {'status': 'running', 'checks': {}, 'settings': {
        'threads': 1, 'rss': 2.5, 'nrho': 120, 'resolution': [90, 45]},
        'timing_note': 'Validation is outside benchmark timing regions.',
        'sources': ['https://pfsspy.readthedocs.io/en/stable/api/pfsspy.Output.html',
                    'https://github.com/dstansby/pfsspy/blob/main/pfsspy/tracing.py']}
    write_json(root/'validation.json', result)
    try:
        with threadpoolctl.threadpool_limits(1):
            # All values differ; latitude and longitude both contribute. A flip
            # or cyclic longitude displacement cannot pass a pixel equality test.
            nx, ny = 12, 6
            asymmetric = np.arange(nx*ny, dtype=float).reshape(ny, nx)
            asymmetric = asymmetric**2 + 3*np.arange(nx)[None, :]
            asymmetric -= asymmetric.mean()
            header = canonical_header(nx, ny, '2024-05-08')
            asym_path = folder/'asymmetric.fits.gz'
            fits.PrimaryHDU(asymmetric, header).writeto(asym_path, overwrite=True)
            pixels, lon, mu, _, _ = source_map(asym_path)
            np.testing.assert_array_equal(pixels, asymmetric)
            np.testing.assert_allclose(lon, np.linspace(0, 360, nx+1), atol=1e-12)
            np.testing.assert_allclose(mu, np.linspace(-1, 1, ny+1), atol=1e-12)
            cpp_boundary = folder/'asymmetric_cpp.csv'
            invoke(args.solver, folder, 'asymmetric', {'modules': 'magnetogram output',
                'magnetogram_file': asym_path, 'remove_monopole': 'false',
                'output_file': cpp_boundary}, args.timeout)
            table = np.genfromtxt(cpp_boundary, delimiter=',', names=True)
            north_mu = 1-(np.arange(ny)+.5)*2/ny
            phi = (np.arange(nx)+.5)*2*np.pi/nx
            expected_xyz = np.stack(np.broadcast_arrays(
                np.sqrt(1-north_mu[:, None]**2)*np.cos(phi),
                np.sqrt(1-north_mu[:, None]**2)*np.sin(phi),
                north_mu[:, None]), axis=-1).reshape(-1, 3)
            np.testing.assert_allclose(np.column_stack([table[x] for x in ('x', 'y', 'z')]),
                                       expected_xyz, rtol=0, atol=1e-14)
            np.testing.assert_array_equal(table['grad_r'], asymmetric[::-1].ravel())
            m = sunpy.map.Map(asym_path)
            inp = pfsspy.Input(m, 12, 2.5)
            np.testing.assert_array_equal(inp.br, asymmetric)
            # Verify actual WCS physical pixel centres, not merely the array shape.
            world = m.pixel_to_world(np.arange(nx)*u.pix,
                                     np.full(nx, ny//2)*u.pix)
            np.testing.assert_allclose(world.lon.wrap_at(360*u.deg).deg,
                                       (np.arange(nx)+.5)*360/nx, atol=1e-9)
            np.testing.assert_allclose(np.sin(world.lat), mu[ny//2]+1/ny, atol=1e-9)
            result['checks']['asymmetric_boundary_parity'] = {'passed': True,
                'pixel_count': nx*ny, 'sha256': sha(asym_path),
                'cpp_row_order': 'north to south; FITS and SunPy south to north',
                'longitude_origin_degrees': 0, 'signed_flux': float(table['grad_r']@table['area'])}

            nx, ny = 90, 45
            dipole = np.broadcast_to((-1+(np.arange(ny)+.5)*2/ny)[:, None], (ny, nx)).copy()
            dipole_path = folder/'dipole.fits.gz'
            fits.PrimaryHDU(dipole, canonical_header(nx, ny, '2024-05-08')).writeto(
                dipole_path, overwrite=True)
            solved = pfsspy.pfss(pfsspy.Input(sunpy.map.Map(dipole_path), 120, 2.5))
            lat = np.deg2rad(np.array([-65, -35, -15, 15, 35, 65]))
            phi = np.deg2rad(np.array([11, 71, 143, 207, 269, 321]))
            xyz = 1.06*np.column_stack((np.cos(lat)*np.cos(phi),
                                        np.cos(lat)*np.sin(phi), np.sin(lat)))
            np.savetxt(folder/'seeds.csv', xyz, delimiter=',', header='x,y,z',
                       comments='', fmt='%.17g')
            adapter = CachedFortranTracer(solved)
            sky, strum = adapter.prepare_seeds(xyz)
            # Public seeds are in Carrington coordinates; this confirms their
            # transformation returns exactly the benchmark Cartesian seeds.
            from pfsspy.tracing import FortranTracer
            np.testing.assert_allclose(np.column_stack(adapter.public.coords_to_xyz(sky, solved)),
                                       xyz, rtol=0, atol=2e-15)
            xs, rots = adapter.integrate(strum)
            cached, diagnostics = adapter.convert(xs, rots)
            public = FortranTracer(max_steps=10000, step_size=.5).trace(sky, solved)
            maximum = 0.0
            for a, b in zip(cached, public):
                xa, xb = line_xyz(a), line_xyz(b)
                np.testing.assert_allclose(xa, xb, rtol=0, atol=1e-13)
                maximum = max(maximum, float(np.max(np.abs(xa-xb))))
            assert all(d['finite'] and d['n_points'] > 1 for d in diagnostics)
            assert {d['status'] for d in diagnostics} <= {'open', 'closed'}
            result['checks']['cached_public_adapter'] = {'passed': True,
                'seed_count': len(xyz), 'maximum_coordinate_difference': maximum,
                'statuses': [d['status'] for d in diagnostics],
                'seed_cartesian_tolerance': 2e-15}

            drifts = [invariant_drift(line_xyz(line)) for line in cached]
            sample_xyz = xyz/1.06*1.6
            sample_sky, _ = adapter.prepare_seeds(sample_xyz)
            actual = solved.get_bvec(sample_sky, out_type='spherical').to_value(u.G)
            expected = analytic_dipole(sample_xyz)
            relative = float(np.max(np.linalg.norm(actual-expected, axis=1)/
                                    np.linalg.norm(expected, axis=1)))
            assert relative < .03, f'Analytic dipole vector relative error {relative}'
            assert max(drifts) < .03, f'Analytic dipole invariant drift {drifts}'
            result['checks']['analytic_pfss_dipole'] = {'passed': True,
                'pfsspy_max_relative_vector_error_r1_6': relative,
                'pfsspy_flux_invariant_relative_ranges': drifts,
                'tolerance': .03,
                'invariant': '(1-z^2/r^2)*(r^2+2*R_ss^3/r)',
                'note': 'Finite grid and native integration errors; no equal-accuracy claim.'}

            low = CachedFortranTracer(solved, max_steps=2)
            _, low_strum = low.prepare_seeds(xyz)
            lx, lr = low.integrate(low_strum)
            _, low_diagnostics = low.convert(lx, lr)
            assert all(d['status'] == 'truncated' for d in low_diagnostics)
            assert all(d['finite'] and d['n_points'] <= 5 for d in low_diagnostics)
            result['checks']['fortran_step_budget'] = {'passed': True, 'max_steps': 2,
                'diagnostics': low_diagnostics}

            # Omitted batch/output flags exercise their backward-compatible
            # defaults. A forced short budget makes this arithmetic regression fast.
            ordinary = folder/'ordinary.csv'; batched = folder/'batched.csv'
            config = {'modules': 'magnetogram fieldline_trace',
                'magnetogram_file': dipole_path, 'remove_monopole': 'false',
                'source_surface_radius': 2.5, 'fieldline_seed_mode': 'file',
                'fieldline_seed_file': folder/'seeds.csv', 'fieldline_r_seed': 1.06,
                'fieldline_r_end': 1.03, 'fieldline_step': .003481428,
                'fieldline_max_steps': 2, 'fieldline_output_file': ordinary,
                'fieldline_diagnostics_file': folder/'ordinary_diagnostics.csv'}
            invoke(args.solver, folder, 'ordinary', config, args.timeout)
            config.update(fieldline_batch_size=2, fieldline_write_output='true',
                fieldline_output_file=batched,
                fieldline_diagnostics_file=folder/'batched_diagnostics.csv')
            invoke(args.solver, folder, 'batched', config, args.timeout)
            assert ordinary.read_bytes() == batched.read_bytes(), 'Batching changed trace arithmetic'
            assert (folder/'ordinary_diagnostics.csv').read_bytes() == (
                folder/'batched_diagnostics.csv').read_bytes(), 'Batching changed diagnostics'
            import csv
            cpp_diags = list(csv.DictReader(open(folder/'ordinary_diagnostics.csv')))
            assert all(d['status'] == 'truncated' and d['finite'] == '1'
                       and int(d['n_points']) == 5 for d in cpp_diags)
            result['checks']['cpp_defaults_and_batch_regression'] = {'passed': True,
                'line_count': len(cpp_diags), 'batch_size': 2,
                'max_steps_per_direction': 2, 'csv_bitwise_equal': True,
                'diagnostics_bitwise_equal': True}
            # Full direct-integral paths validate analytic direction and the
            # native open/closed stops, independently of adapter/public parity.
            config.update(fieldline_batch_size=0, fieldline_max_steps=10000,
                fieldline_output_file=folder/'cpp_dipole.csv',
                fieldline_diagnostics_file=folder/'cpp_dipole_diagnostics.csv')
            invoke(args.solver, folder, 'cpp_dipole', config, args.timeout)
            cpp_paths = np.genfromtxt(folder/'cpp_dipole.csv', delimiter=',', names=True)
            cpp_diags = list(csv.DictReader(open(folder/'cpp_dipole_diagnostics.csv')))
            assert all(d['finite'] == '1' and int(d['n_points']) > 1 and
                       d['status'] in ('open', 'closed') for d in cpp_diags)
            cpp_drifts, field_errors = [], []
            for i in range(len(xyz)):
                line = cpp_paths[cpp_paths['line_id'] == i]
                positions = np.column_stack([line[k] for k in ('x', 'y', 'z')])
                selected = np.linalg.norm(positions, axis=1) >= 1.15
                positions = positions[selected]
                if not len(positions):
                    continue
                cpp_drifts.append(invariant_drift(positions))
                r = np.linalg.norm(positions, axis=1)
                mu = positions[:, 2]/r
                sin_theta = np.sqrt(1-mu*mu)
                phi = np.arctan2(positions[:, 1], positions[:, 0])
                br, bt, _ = analytic_dipole(positions).T
                expected_cart = np.column_stack((br*sin_theta*np.cos(phi)+bt*mu*np.cos(phi),
                    br*sin_theta*np.sin(phi)+bt*mu*np.sin(phi), br*mu-bt*sin_theta))
                actual_cart = np.column_stack([line[k][selected] for k in ('bx', 'by', 'bz')])
                field_errors.append(float(np.max(np.linalg.norm(actual_cart-expected_cart, axis=1)/
                                                 np.linalg.norm(expected_cart, axis=1))))
            assert field_errors and max(field_errors) < .08, f'C++ dipole vector errors {field_errors}'
            assert max(cpp_drifts) < .08, f'C++ dipole invariant drifts {cpp_drifts}'
            result['checks']['cpp_analytic_pfss_dipole'] = {'passed': True,
                'maximum_relative_field_error_above_r1_15': max(field_errors),
                'flux_invariant_relative_ranges_above_r1_15': cpp_drifts,
                'tolerance': .08, 'statuses': [d['status'] for d in cpp_diags],
                'note': 'Coarse validation quadrature; near-boundary errors excluded from field check.'}
        result['status'] = 'passed'
    except Exception as exc:
        result['status'] = 'failed'
        result['error'] = f'{type(exc).__name__}: {exc}'
        write_json(root/'validation.json', result)
        raise
    write_json(root/'validation.json', result)
    print(json.dumps({'status': result['status'], 'checks': list(result['checks']),
                      'report': str(root/'validation.json')}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', type=Path, default=REPO/'benchmarks/results')
    parser.add_argument('--solver', type=Path, default=REPO/'build/executables/potential_solver')
    parser.add_argument('--timeout', type=float, default=180)
    args = parser.parse_args()
    args.solver = args.solver.resolve()
    run(args)
