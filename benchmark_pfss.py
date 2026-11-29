#!/usr/bin/env python3
"""Reproducible, process-isolated PFSS solve/tracing benchmark.

See benchmarks/README.md. Numerical packages are imported only after thread
limits and writable cache locations have been established.
"""
import argparse
import csv
import hashlib
import importlib.metadata
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parent
GIB = 2**30
SERIES = 'hmi.synoptic_mr_polfil_720s'
PACKAGES = ('pfsspy', 'streamtracer', 'sunpy', 'astropy', 'numpy', 'scipy',
            'numba', 'psutil', 'matplotlib', 'threadpoolctl')


def configure_environment(root, threads=1):
    root = Path(root).resolve()
    for key, folder in [('SUNPY_CONFIGDIR', 'sunpy'), ('MPLCONFIGDIR', 'mpl'),
                        ('NUMBA_CACHE_DIR', 'numba'), ('XDG_CACHE_HOME', 'cache')]:
        path = root / '.cache' / folder
        path.mkdir(parents=True, exist_ok=True)
        os.environ[key] = str(path)
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS',
                'NUMBA_NUM_THREADS'):
        os.environ[key] = str(threads)
    os.environ['OMP_DYNAMIC'] = 'FALSE'
    os.environ['MPLBACKEND'] = 'Agg'
    # Astropy otherwise creates a symlink to its user cache. Precreate its
    # XDG subdirectory to keep all benchmark caches inside the output tree.
    (Path(os.environ['XDG_CACHE_HOME'])/'astropy').mkdir(exist_ok=True)


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')
    tmp.replace(path)


def read_jsonl(path):
    if not Path(path).exists():
        return []
    rows = []
    for line in Path(path).read_text().splitlines():
        try:
            rows.append(json.loads(line))
        except json.JSONDecodeError:
            pass  # a worker killed during its final write; earlier rows survive
    return rows


def append_jsonl(path, value):
    with open(path, 'a') as f:
        f.write(json.dumps(value, sort_keys=True) + '\n')
        f.flush()


def resolutions(text):
    result = []
    for size in text.split(','):
        x, y = map(int, size.lower().split('x'))
        if min(x, y) < 2:
            raise argparse.ArgumentTypeError('Resolution must be at least 2x2')
        if [x, y] not in result:
            result.append([x, y])
    return result


def memory_budget(nphi, ntheta, nrho, factor=24):
    return factor * 8 * (nphi+1) * (ntheta+1) * (nrho+1) + GIB


def memory_gate(estimate, limit_gib=None):
    import psutil
    m = psutil.virtual_memory()
    ceiling = min(int(.6*m.total), max(0, m.available - 2*GIB))
    if limit_gib is not None:
        ceiling = min(ceiling, int(limit_gib * GIB))
    return {'allowed': estimate <= ceiling, 'estimated_bytes': estimate,
            'ceiling_bytes': ceiling, 'physical_bytes': m.total,
            'available_bytes': m.available}


def environment():
    return {'python': sys.version, 'platform': platform.platform(),
            'machine': platform.machine(),
            'packages': {k: importlib.metadata.version(k) for k in PACKAGES}}


def code_identity(solver_bin=None):
    solver_bin = Path(solver_bin).resolve() if solver_bin else (REPO/'build/executables/potential_solver')
    cmake_cache = solver_bin.parent.parent/'CMakeCache.txt'
    paths = [REPO/'benchmark_pfss.py', *sorted((REPO/'benchmarks').glob('*.py')),
             REPO/'executables/potential_solver.cpp', REPO/'CMakeLists.txt',
             *sorted((REPO/'src').rglob('*.cpp')), *sorted((REPO/'src').rglob('*.hpp')),
             solver_bin, cmake_cache]
    out = {}
    for p in paths:
        if p.is_file():
            try:
                key = str(p.relative_to(REPO))
            except ValueError:
                key = str(p)
            out[key] = sha(p)
    return out


def overlap_weights(source_edges, target_edges, periodic=False):
    """Conservative pixel-overlap matrix, averaging piecewise constant cells."""
    import numpy as np
    from scipy.sparse import csr_matrix
    source_edges = np.asarray(source_edges)
    rows, cols, values = [], [], []
    for j, (a, b) in enumerate(zip(target_edges[:-1], target_edges[1:])):
        for shift in (-360, 0, 360) if periodic else (0,):
            shifted = source_edges + shift
            lo = max(0, np.searchsorted(shifted, a, side='right')-1)
            hi = min(len(shifted)-1, np.searchsorted(shifted, b, side='left')+1)
            for i in range(lo, hi):
                width = min(b, shifted[i+1])-max(a, shifted[i])
                if width > 0:
                    rows.append(j); cols.append(i); values.append(width/(b-a))
    w = csr_matrix((values, (rows, cols)), shape=(len(target_edges)-1, len(source_edges)-1))
    if not np.allclose(np.asarray(w.sum(axis=1)).ravel(), 1, atol=1e-8):
        raise ValueError('Source does not cover the requested full-Sun domain')
    return w


def source_map(path):
    import numpy as np
    from astropy.io import fits
    import astropy.units as u
    import sunpy.map
    import pfsspy  # registers GONG metadata repair and HMI is repaired by SunPy
    with fits.open(path, memmap=False) as hdus:
        candidates = [h for h in hdus if h.data is not None and h.data.ndim == 2]
        if len(candidates) != 1:
            raise ValueError('Expected exactly one 2D magnetogram image HDU')
        h = candidates[0]
        original = h.header.copy()
        m = sunpy.map.Map(np.asarray(h.data, dtype='float64'), original)
    meta = m.meta
    if not all(str(meta[f'ctype{i}']).upper().endswith('CEA') for i in (1, 2)):
        raise ValueError('Only full-Sun CEA magnetograms are supported')
    for key in ('pc1_2', 'pc2_1', 'cd1_2', 'cd2_1'):
        if abs(float(meta.get(key, 0))) > 1e-12:
            raise ValueError('Rotated CEA axes are unsupported')
    data = np.nan_to_num(np.asarray(m.data, dtype='float64'), nan=0, posinf=0, neginf=0)
    unit = str(meta.get('bunit', ''))
    if unit.lower() in ('gauss', 'g', 'mx/cm^2', 'mx / cm2'):
        scale = 1.0
    else:
        scale = u.Unit(unit).to(u.G)
    data *= scale
    ny, nx = data.shape
    # HMI stores a Carrington-time increment in CDELT1. Its public SunPy
    # scale converts this to increasing physical longitude. GONG's public
    # scale also repairs its legacy sine-latitude increment.
    dx = m.scale.axis1.to_value(u.deg/u.pix)
    dy = m.scale.axis2.to_value(u.deg/u.pix)
    lon = float(meta['crval1']) + (np.arange(nx+1)+.5-float(meta['crpix1']))*dx
    mu = (float(meta['crval2']) + (np.arange(ny+1)+.5-float(meta['crpix2']))*dy)*np.pi/180
    if dx < 0:
        lon = lon[::-1]; data = data[:, ::-1]
    if dy < 0:
        mu = mu[::-1]; data = data[::-1]
    if abs(lon[-1]-lon[0]-360) > 1e-5 or not np.allclose(mu[[0, -1]], [-1, 1], atol=3e-5):
        raise ValueError('Map is not full-Sun, equal-area CEA')
    # GONG rounded its sine-latitude increment in older headers.
    mu = np.linspace(-1, 1, ny+1)
    lon -= math.floor(lon[0]/360)*360
    return data, lon, mu, original, meta


def map_date(meta):
    from sunpy.time import parse_time
    return parse_time(meta.get('date-obs', meta.get('t_obs', '2000-01-01')))


def canonical_header(nphi, ntheta, date):
    from astropy.io import fits
    from pfsspy.utils import carr_cea_wcs_header
    import astropy.units as u
    header = carr_cea_wcs_header(date, (nphi, ntheta), map_center_longitude=180*u.deg)
    header['bunit'] = 'G'
    header['instrume'] = 'PFSS-BENCHMARK'
    header['telescop'] = 'CANONICAL'
    return fits.Header({k.upper(): v for k, v in header.items()})


def acquisition(root, email, hmi_file):
    """Query a frozen CR prime key, preserve export URL and interval evidence."""
    from sunpy.coordinates.sun import carrington_rotation_number, carrington_rotation_time
    from sunpy.time import parse_time
    target = parse_time('2024-05-08')
    rotation = math.floor(carrington_rotation_number(target))
    record = f'{SERIES}[{rotation}]'
    info = {'series': SERIES, 'target_date': target.isot, 'carrington_rotation': rotation,
            'requested_record': record,
            'rotation_interval': [carrington_rotation_time(rotation).isot,
                                  carrington_rotation_time(rotation+1).isot]}
    path = root/'hmi_acquisition.json'
    if hmi_file:
        if path.exists():
            previous = json.loads(path.read_text())
            if previous.get('file') == str(Path(hmi_file).resolve()):
                info.update(previous)
        info.update(status='local_file', file=str(Path(hmi_file).resolve()))
        info.setdefault('url', None)
        info.pop('error', None)
    else:
        try:
            if not email:
                raise ValueError('Set JSOC_EMAIL or pass --hmi-file for HMI acquisition')
            from sunpy.net import Fido, attrs as a
            query = [a.Time(target, target), a.jsoc.Series(SERIES),
                     a.jsoc.PrimeKey('CAR_ROT', rotation), a.jsoc.Notify(email)]
            info['query'] = {'time': target.isot, 'series': SERIES, 'CAR_ROT': rotation,
                             'segment': 'Mr_polfil', 'notify_provided': True}
            write_json(path, info)  # freeze intent before network access
            result = Fido.search(*query)
            table = result[0]
            if len(table) != 1 or int(table[0]['CAR_ROT']) != rotation:
                raise ValueError(f'Expected one CR {rotation} record, got {result}')
            info['query_result'] = {k: str(table[0][k]) for k in table.colnames}
            info['record_id'] = record
            write_json(path, info)
            files = Fido.fetch(result, path=str(root/'downloads'/'{file}'), progress=False)
            urls = [str(url) for request in (getattr(table, 'requests', None) or [])
                    for url in request.urls.url]
            info['export_urls'] = urls
            if len(files) != 1 or files.errors:
                raise RuntimeError(f'HMI fetch failed: {files.errors}')
            info.update(status='downloaded', file=str(Path(files[0]).resolve()),
                        url=urls[0] if urls else None)
        except Exception as exc:
            info.update(status='acquisition_failed', error=f'{type(exc).__name__}: {exc}')
            write_json(path, info)
            return None, info
    try:
        data, lon, mu, header, meta = source_map(info['file'])
        if int(header.get('CAR_ROT', header.get('CARROT', -1))) != rotation:
            raise ValueError('HMI file has the wrong Carrington rotation')
        intervals = [('T_START', 'T_STOP'), ('T_FIRST', 'T_LAST')]
        pair = next(((x, y) for x, y in intervals if x in header and y in header), None)
        if pair is None:
            raise ValueError('No observation interval (T_START/T_STOP or T_FIRST/T_LAST) in HMI header')
        first, last = map(parse_time, (header[pair[0]], header[pair[1]]))
        if not first <= target <= last:
            raise ValueError('HMI observation interval does not contain 2024-05-08')
        info.update(verified=True, record_id=record, observation_interval=[first.isot, last.isot],
                    interval_keywords=pair, sha256=sha(info['file']), dimensions=[data.shape[1], data.shape[0]])
        (root/'hmi_original_header.txt').write_text(header.tostring(sep='\n'))
    except Exception as exc:
        info.update(status='verification_failed', verified=False,
                    error=f'{type(exc).__name__}: {exc}')
        write_json(path, info)
        return None, info
    write_json(path, info)
    return Path(info['file']), info


def prepare(args):
    import numpy as np
    from scipy.stats import qmc
    from astropy.io import fits
    from sunpy.time import parse_time
    root = args.outdir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    env = environment()
    write_json(root/'environment.json', env)
    freeze = subprocess.check_output([sys.executable, '-m', 'pip', 'freeze'], text=True) if importlib.util.find_spec('pip') else '\n'.join(f'{d.metadata["Name"]}=={d.version}' for d in importlib.metadata.distributions())
    (root/'requirements-freeze.txt').write_text(freeze + '\n')
    native = memory_gate(memory_budget(3600, 1440, args.nrho), args.memory_limit)
    native['retained_array_estimate_gib'] = 12*8*3601*1441*(args.nrho+1)/GIB
    native['note'] = 'Native HMI is never launched by the default ladder; acquisition is untimed.'
    write_json(root/'memory_preflight.json', native)
    print(f'Native HMI retained estimate: {native["retained_array_estimate_gib"]:.1f} GiB; worker budget {native["estimated_bytes"]/GIB:.1f} GiB', flush=True)
    hmi, hmi_info = (None, {'status': 'not_requested'})
    if args.hmi_file or args.download_hmi:
        hmi, hmi_info = acquisition(root, args.jsoc_email or os.environ.get('JSOC_EMAIL'), args.hmi_file)
        print('HMI:', hmi_info['status'], hmi_info.get('error', ''), flush=True)
    elif (root/'hmi_acquisition.json').exists():
        hmi_info = json.loads((root/'hmi_acquisition.json').read_text())
        if hmi_info.get('verified'):
            hmi = Path(hmi_info['file'])
    sources = {'gong': args.gong_file.resolve()}
    if hmi:
        sources['hmi'] = hmi
    cases = []
    for dataset, source in sources.items():
        data, lon, mu, header, meta = source_map(source)
        source_sha = sha(source)
        (root/f'{dataset}_original_header.txt').write_text(header.tostring(sep='\n'))
        requested = args.resolutions + (args.hmi_resolutions if dataset == 'hmi' else [])
        for nx, ny in requested:
            case_id = f'{dataset}_{nx}x{ny}'
            case = {'id': case_id, 'dataset': dataset, 'nphi': nx, 'ntheta': ny,
                    'source': str(source), 'source_sha256': source_sha,
                    'source_dimensions': [data.shape[1], data.shape[0]],
                    'preparation_method': 'original-map conservative overlap; nonfinite=0; mean removed',
                    'longitude_origin_deg': 0, 'latitude_order': 'south_to_north', 'unit': 'G'}
            case['memory'] = memory_gate(memory_budget(nx, ny, args.nrho), args.memory_limit)
            if nx > data.shape[1] or ny > data.shape[0]:
                case['status'] = 'excluded_upsampling'; cases.append(case); continue
            # Preparing a small boundary is safe even if the volumetric worker is excluded.
            wphi = overlap_weights(lon, np.linspace(0, 360, nx+1), periodic=True)
            wmu = overlap_weights(mu, np.linspace(-1, 1, ny+1))
            br = wmu @ (wphi @ data.T).T
            mean = float(br.mean())
            br -= mean
            area = 4*np.pi/(nx*ny)
            path = root/'maps'/f'{case_id}.fits.gz'
            path.parent.mkdir(exist_ok=True)
            cfg_id = fingerprint({k: v for k, v in case.items() if k != 'memory'})
            meta_path = path.with_suffix('.json')
            if path.exists():
                old = json.loads(meta_path.read_text())
                if old['preparation_fingerprint'] != cfg_id or old['sha256'] != sha(path):
                    raise ValueError(f'Prepared artifact changed: {path}. Use a new output directory.')
            else:
                out_header = canonical_header(nx, ny, map_date(meta))
                fits.PrimaryHDU(np.asarray(br, dtype=np.float64), out_header).writeto(path)
            case.update(status='prepared' if case['memory']['allowed'] else 'memory_excluded',
                        file=str(path), sha256=sha(path), preparation_fingerprint=cfg_id,
                        removed_mean_g=mean, signed_flux=float(br.sum()*area),
                        unsigned_flux=float(np.abs(br).sum()*area), max_abs_br=float(np.abs(br).max()),
                        source_unsigned_flux=float(np.abs(data-data.mean()).sum()*4*np.pi/data.size))
            if not np.isfinite(br).all() or abs(case['signed_flux']) > max(1e-10, case['unsigned_flux']*1e-12):
                raise ValueError('Invalid canonical boundary flux')
            write_json(meta_path, case)
            cases.append(case)
            print(case_id, case['status'], f'budget={case["memory"]["estimated_bytes"]/GIB:.2f} GiB', flush=True)
    if not hmi:
        cases.append({'id': 'hmi_unavailable', 'dataset': 'hmi', 'status': hmi_info['status'],
                      'error': hmi_info.get('error', 'HMI acquisition not requested')})
    count = max(args.seed_milestones)
    uv = qmc.Sobol(d=2, scramble=True, seed=20772284).random_base2(math.ceil(math.log2(count)))[:count]
    z = 2*uv[:, 1]-1; phi = 2*np.pi*uv[:, 0]
    xyz = 1.06*np.column_stack((np.sqrt(1-z*z)*np.cos(phi), np.sqrt(1-z*z)*np.sin(phi), z))
    seeds = root/'seeds.csv'
    stored_seed_count = count
    if seeds.exists():
        old = np.loadtxt(seeds, delimiter=',', skiprows=1, ndmin=2)
        if old.shape[0] < count or not np.array_equal(old[:count], xyz):
            raise ValueError('Existing seed artifact differs. Use a new output directory.')
        stored_seed_count = len(old)
    else:
        np.savetxt(seeds, xyz, delimiter=',', header='x,y,z', comments='', fmt='%.17g')
    write_json(root/'manifest.json', {'schema': 1, 'cases': cases, 'seeds': str(seeds),
        'seeds_sha256': sha(seeds), 'seed_count': stored_seed_count,
        'seed_specification': 'scrambled Sobol seed=20772284, uniform longitude and sin(latitude), radius=1.06',
        'hmi': hmi_info, 'nrho_for_memory_estimate': args.nrho})


def monitor(cmd, folder, timeout, deadline, ceiling):
    """Sequential workers; tree RSS monitoring and independent process wall time."""
    import psutil
    log = open(folder/'worker.log', 'w')
    started = time.perf_counter_ns()
    process = subprocess.Popen(cmd, cwd=REPO, stdout=log, stderr=subprocess.STDOUT,
                               env=os.environ.copy(), start_new_session=True)
    peak = 0; status = 'complete'; samples = 0
    try:
        while process.poll() is None:
            try:
                parent = psutil.Process(process.pid)
                tree = [parent, *parent.children(recursive=True)]
                rss = sum(p.memory_info().rss for p in tree if p.is_running())
                peak = max(peak, rss); samples += 1
            except psutil.NoSuchProcess:
                pass
            except (PermissionError, psutil.AccessDenied):
                # An unobservable worker cannot safely enforce the RAM ceiling.
                status = 'monitor_failed'
            elapsed = (time.perf_counter_ns()-started)/1e9
            if peak > ceiling:
                status = 'memory_aborted'
            elif elapsed > timeout:
                status = 'timeout'
            elif time.monotonic() > deadline:
                status = 'invocation_timeout'
            if status != 'complete':
                break
            time.sleep(.05)
    finally:
        if process.poll() is None:
            import signal
            try:
                os.killpg(process.pid, signal.SIGTERM)
                process.wait(timeout=2)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
            except ProcessLookupError:
                pass
        log.close()
    code = process.wait()
    log.close()
    if code != 0 and status == 'complete':
        status = 'failed'
    return {'status': status, 'returncode': code, 'process_wall': (time.perf_counter_ns()-started)/1e9,
            'sampled_peak_rss_bytes': peak, 'rss_samples': samples, 'memory_ceiling_bytes': ceiling}


def run(args):
    import numpy as np
    root = args.outdir.resolve()
    manifest = json.loads((root/'manifest.json').read_text())
    if max(args.seed_milestones) > manifest['seed_count']:
        raise ValueError('Prepare more seeds before running')
    if sha(manifest['seeds']) != manifest['seeds_sha256']:
        raise ValueError('Seed artifact checksum changed')
    env = environment(); code = code_identity()
    common_settings = {'nrho': args.nrho, 'rss': 2.5, 'seed_radius': 1.06,
                       'footpoint_radius_cpp': 1.03, 'cpp_step': .003481428,
                       'fortran_step': .5, 'max_steps': 10000,
                       'seed_milestones': args.seed_milestones,
                       'seeds_sha256': manifest['seeds_sha256']}
    experiment = fingerprint({'environment': env, 'code': code, 'settings': common_settings})
    write_json(root/'run_environment.json', {'environment': env, 'code': code, 'comparison_fingerprint': experiment})
    cases = [c for c in manifest['cases'] if c.get('file') and (not args.datasets or c['dataset'] in args.datasets)]
    seeds = np.loadtxt(manifest['seeds'], delimiter=',', skiprows=1, ndmin=2)
    deadline = time.monotonic()+args.invocation_timeout
    # First obtain 192-seed shared comparisons everywhere, then grow prefixes.
    phases = sorted(set([min(args.seed_milestones), max(args.seed_milestones)]))
    jobs = []
    for phase in phases:
        for rep in range(-int(not args.no_warmup), args.repetitions):
            for threads in args.threads:
                backends = args.backends if rep % 2 == 0 else list(reversed(args.backends))
                for case in sorted(cases, key=lambda c: (c['nphi']*c['ntheta'], c['dataset'])):
                    if len(phases) > 1 and phase == phases[0] and case['nphi']*case['ntheta'] > 360*180:
                        continue
                    if rep == -1 and (phase != phases[0] or case['id'] != cases[0]['id']):
                        continue
                    for backend in backends:
                        jobs.append((case, backend, threads, rep, phase, False))
    # Independently measured ordinary first-call API; one cold case per size/profile/repetition.
    for rep in range(args.repetitions):
        for threads in args.threads:
            for case in cases:
                if 'pfsspy' in args.backends:
                    jobs.append((case, 'pfsspy', threads, rep, min(args.seed_milestones), True))
    model_path = root/'memory_model.json'
    factor = 24
    if model_path.exists():
        model = json.loads(model_path.read_text())
        if model.get('environment_fingerprint') == fingerprint(env):
            factor = max(factor, model['factor'])
    for case, backend, threads, rep, phase, cold in jobs:
        settings = {'backend': backend, 'threads': threads, 'repetition': rep,
                    'warmup': rep == -1, 'cold_public_api': cold, 'max_seeds': phase,
                    'milestones': [k for k in args.seed_milestones if k <= phase], 'nrho': args.nrho,
                    'rss': 2.5, 'seed_radius': 1.06, 'footpoint_radius_cpp': 1.03,
                    'cpp_step': .003481428, 'fortran_step': .5, 'max_steps': 10000,
                    'batch_size': math.gcd(192, *[k for k in args.seed_milestones if k <= phase])}
        ident = fingerprint({'case_sha': case['sha256'], 'seeds_sha': manifest['seeds_sha256'],
                             'settings': settings, 'code': code, 'environment': env})
        key = f'{case["id"]}_{backend}_t{threads}_r{rep}_k{phase}' + ('_cold' if cold else '')
        folder = root/'runs'/key/ident[:12]
        folder.mkdir(parents=True, exist_ok=True)
        result_path = folder/'result.json'
        if args.resume and result_path.exists():
            previous = json.loads(result_path.read_text())
            if previous['fingerprint'] == ident and previous['status'] == 'complete':
                print('resume:', key, flush=True); continue
        if sha(case['file']) != case['sha256']:
            raise ValueError(f'Canonical input changed: {case["file"]}')
        if backend == 'pfsspy':
            estimated = memory_budget(case['nphi'], case['ntheta'], args.nrho, factor)
        elif backend == 'cpp_volume':
            estimated = 4 * 8 * case['nphi'] * case['ntheta'] * (args.nrho + 1) + GIB // 4
        else:
            estimated = GIB
        gate = memory_gate(estimated, args.memory_limit)
        base = {'comparison_fingerprint': experiment, 'case': case, 'settings': settings, 'fingerprint': ident, 'folder': str(folder),
                'memory': gate, 'started_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}
        if time.monotonic() >= deadline or not gate['allowed']:
            base['status'] = 'invocation_incomplete' if time.monotonic() >= deadline else 'memory_excluded'
            write_json(result_path, base); append_jsonl(root/'measurements.jsonl', base); continue
        configure_environment(root, threads)
        np.savetxt(folder/'seeds.csv', seeds[:phase], delimiter=',', header='x,y,z', comments='', fmt='%.17g')
        worker = {'case': case, 'settings': settings, 'folder': str(folder), 'root': str(root), 'seed_file': str(folder/'seeds.csv')}
        write_json(folder/'worker.json', worker)
        if backend in ('cpp', 'cpp_volume'):
            cfg = {'modules': 'magnetogram radial_grid b_field fieldline_trace' if backend == 'cpp_volume' else 'magnetogram fieldline_trace',
                   'magnetogram_file': case['file'],
                   'remove_monopole': 'false', 'source_surface_radius': 2.5,
                   'fieldline_eval_mode': 'interp' if backend == 'cpp_volume' else 'direct',
                   'fieldline_seed_mode': 'file', 'fieldline_seed_file': folder/'seeds.csv',
                   'fieldline_batch_size': settings['batch_size'], 'fieldline_write_output': 'false',
                   'fieldline_r_seed': 1.06, 'fieldline_r_end': 1.03,
                   'fieldline_r_max': 2.5, 'fieldline_step': settings['cpp_step'],
                   'fieldline_max_steps': 10000, 'fieldline_metrics_file': folder/'checkpoints.jsonl',
                   'fieldline_diagnostics_file': folder/'diagnostics.csv',
                   'fieldline_representative_file': folder/'representative.csv'}
            if backend == 'cpp_volume':
                cfg.update({'n_radial': args.nrho + 1, 'r_max': 2.5, 'radial_grid_type': 'log'})
            (folder/'namelist.txt').write_text(''.join(f'{k} {v}\n' for k, v in cfg.items()))
            cmd = [str(args.solver_bin), str(folder/'namelist.txt')]
        else:
            cmd = [sys.executable, str(REPO/'benchmarks/pfss_worker.py'), str(folder/'worker.json')]
        # Retry from scratch: retain previous failure result in raw measurements, no stale checkpoints.
        for filename in ('checkpoints.jsonl', 'diagnostics.csv', 'representative.csv', 'worker_metadata.json'):
            if (folder/filename).exists():
                (folder/filename).unlink()
        print('run:', key, flush=True)
        measured = monitor(cmd, folder, args.timeout, deadline, gate['ceiling_bytes'])
        rows = read_jsonl(folder/'checkpoints.jsonl')
        metadata_path = folder/'worker_metadata.json'
        metadata = json.loads(metadata_path.read_text()) if metadata_path.exists() else {}
        metadata['initialization_events'] = [r for r in rows if r.get('type') == 'initialization']
        measured['peak_rss_bytes'] = max(measured['sampled_peak_rss_bytes'], metadata.get('self_peak_rss_bytes', 0))
        checkpoints = [r for r in rows if r.get('type') == 'checkpoint']
        boundary = sum(r['seconds'] for r in rows if r.get('type') == 'module' and r['module'] == 'magnetogram')
        cpp_solve = sum(r['seconds'] for r in rows if r.get('type') == 'module' and r['module'] in ('radial_grid', 'b_field')) if backend == 'cpp_volume' else None
        for cp in checkpoints:
            cp.setdefault('boundary', boundary)
            cp.setdefault('solve', cpp_solve)
            cp.setdefault('tracer_setup', cp.get('preparation', 0)+cp.get('seed_setup', 0))
            cp['cumulative'] = cp['boundary']+(cp['solve'] or 0)+cp['tracer_setup']+cp['integration']+cp['conversion']
        completed = sorted(set(c['seeds'] for c in checkpoints) & set(settings['milestones']))
        if measured['status'] == 'complete' and completed != settings['milestones']:
            measured['status'] = 'failed_missing_checkpoints'
        base.update(measured, checkpoints=checkpoints, metadata=metadata,
                    completed_milestones=completed, incomplete_milestones=sorted(set(settings['milestones'])-set(completed)))
        if measured['peak_rss_bytes'] > estimated and backend == 'pfsspy':
            factor = max(factor, math.ceil((measured['peak_rss_bytes']-GIB)/(8*(case['nphi']+1)*(case['ntheta']+1)*(args.nrho+1))*1.2))
            base['revised_memory_factor'] = factor
            write_json(model_path, {'factor': factor, 'environment_fingerprint': fingerprint(env),
                                   'evidence_worker': str(folder), 'observed_peak_rss_bytes': measured['peak_rss_bytes']})
        write_json(result_path, base); append_jsonl(root/'measurements.jsonl', base)
        print(measured['status'], f'wall={measured["process_wall"]:.2f}s', 'milestones=', completed, flush=True)
    configure_environment(root, 1)
    report(args)


def report(args):
    import numpy as np
    import matplotlib.pyplot as plt
    root = args.outdir.resolve()
    results = [json.loads(p.read_text()) for p in sorted((root/'runs').glob('*/*/result.json'))]
    if (root/'run_environment.json').exists():
        comparison = json.loads((root/'run_environment.json').read_text()).get('comparison_fingerprint')
        results = [r for r in results if r.get('comparison_fingerprint') == comparison]
    # Select latest attempt per case/settings/code/environment identity; different fingerprints stay explicit.
    table, summaries = [], []
    for r in results:
        settings = r['settings']; case = r['case']
        for cp in r.get('checkpoints', []):
            if cp['seeds'] not in settings['milestones']:
                continue
            row = {'dataset': case['dataset'], 'nphi': case['nphi'], 'ntheta': case['ntheta'],
                   'pixels': case['nphi']*case['ntheta'], 'backend': settings['backend'],
                   'threads': settings['threads'], 'repetition': settings['repetition'],
                   'warmup': settings['warmup'], 'cold_public_api': settings['cold_public_api'],
                   'study_max_seeds': settings['max_seeds'], 'seeds': cp['seeds'], 'status': r['status'],
                   'fingerprint': r['fingerprint'], 'boundary': cp['boundary'],
                   'solve': 'not required' if cp['solve'] is None else cp['solve'],
                   'tracer_setup': cp['tracer_setup'], 'integration': cp['integration'],
                   'conversion': cp['conversion'], 'serialization': cp['serialization'],
                   'cumulative': cp['cumulative'], 'throughput': cp['seeds']/max(cp['integration'], 1e-12),
                   'process_wall': r['process_wall'], 'peak_rss_gib': r['peak_rss_bytes']/GIB,
                   'folder': r['folder']}
            table.append(row)
    if table:
        with open(root/'summary.csv', 'w') as f:
            w = csv.DictWriter(f, fieldnames=list(table[0])); w.writeheader(); w.writerows(table)
    else:
        (root/'summary.csv').write_text('dataset,backend,status\n')
    usable = [r for r in table if not r['warmup'] and not r['cold_public_api']]
    figures = []
    # Separate figures by dataset/thread; only identical model/seed settings are compared.
    for dataset, threads in sorted(set((r['dataset'], r['threads']) for r in usable)):
        rows = [r for r in usable if r['dataset'] == dataset and r['threads'] == threads]
        fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained')
        all_sizes = sorted(set(r['pixels'] for r in rows))
        size_pos = {s: idx for idx, s in enumerate(all_sizes)}
        backend_specs = [('cpp', 'tab:blue', -0.26), ('cpp_volume', 'tab:green', 0.0), ('pfsspy', 'tab:orange', 0.26)]
        for backend, color, dx in backend_specs:
            sizes = sorted(set(r['pixels'] for r in rows if r['backend'] == backend))
            if not sizes:
                continue
            # Resolution view uses the priority smallest-seed solve-once worker.
            k0 = min(r['seeds'] for r in rows)
            at_k0 = [r for r in rows if r['backend'] == backend and r['seeds'] == k0]
            selected = [r for r in at_k0 if r['study_max_seeds'] == min(
                v['study_max_seeds'] for v in at_k0 if v['pixels'] == r['pixels'])]
            sizes = sorted(set(r['pixels'] for r in selected))
            xs = np.array([size_pos[s] + dx for s in sizes])
            bottoms = np.zeros(len(sizes))
            for stage, alpha in [('boundary', .35), ('solve', .55), ('tracer_setup', .7), ('integration', 1), ('conversion', .85)]:
                vals = [np.median([0 if r[stage] == 'not required' else r[stage] for r in selected if r['pixels'] == size]) for size in sizes]
                axes[0, 0].bar(xs, vals, width=0.24, bottom=bottoms,
                               color=color, alpha=alpha, label=f'{backend}: {stage}')
                bottoms += vals
            for pixels in sorted(set(r['pixels'] for r in rows if r['backend'] == backend)):
                curve = [r for r in rows if r['backend'] == backend and r['pixels'] == pixels]
                max_study = max(r['study_max_seeds'] for r in curve)
                curve = [r for r in curve if r['study_max_seeds'] == max_study]
                ks = sorted(set(r['seeds'] for r in curve))
                ys = [np.median([r['cumulative'] for r in curve if r['seeds'] == k]) for k in ks]
                axes[0, 1].plot(ks, ys, 'o-', label=f'{backend} {pixels} pixels')
            for axis, metric in [(axes[1, 0], 'throughput'), (axes[1, 1], 'peak_rss_gib')]:
                vals = [np.median([r[metric] for r in selected if r['pixels'] == s]) for s in sizes]
                axis.plot(sizes, vals, 'o-', color=color, label=backend)
        axes[0, 0].set_xticks(range(len(all_sizes)))
        axes[0, 0].set_xticklabels([f'{s:,}' for s in all_sizes], rotation=20, fontsize=7)
        titles = ['Stage times at smallest seed milestone', 'Solve once: cumulative T(K)', 'Integration throughput', 'Peak process RSS']
        ylabs = ['Seconds', 'Seconds', 'Seeds / second', 'GiB']
        for ax, title, ylabel in zip(axes.ravel(), titles, ylabs):
            ax.set_title(title); ax.set_ylabel(ylabel); ax.set_xlabel('Seeds' if ax is axes[0, 1] else 'Magnetogram pixels')
            ax.grid(alpha=.2); ax.legend(fontsize=6)
        fig.suptitle(f'{dataset.upper()} — {threads} requested threads; medians of completed milestones')
        stem = f'timing_{dataset}_t{threads}'
        for ext in ('png', 'pdf'):
            fig.savefig(root/f'{stem}.{ext}', dpi=160)
        figures.append(stem); plt.close(fig)
    text = ['# PFSS solve and field-line tracing benchmark', '',
        'Both backends read the same canonical float64, primary-HDU gzipped CEA map and ordered Cartesian seed prefixes.',
        'C++ evaluates B directly during RK4 tracing; its separate potential solve is **not required**.',
        'T(K) = boundary + solve + tracer setup + integration through K + conversion through K. Serialization and process startup are separate.', '',
        'R_ss=2.5; pfsspy nrho is recorded per run (default 120). Sobol seeds: radius 1.06, scramble=20772284; batches of 192.',
        'C++ stops below 1.03 or above 2.5, step=0.003481428 R_sun, 10000 steps per direction. FortranTracer uses step_size=0.5 times log-r grid spacing, native photospheric/polar bounds and 10000 steps per direction.',
        'These steps and stopping rules are different. Timing does not establish equal accuracy. Step-budget exhaustion is reported independently from the open/closed classification.', '',
        'Warm-ups are excluded. Each repetition is a fresh process: first-call initialization/JIT can recur and remains in solve time. Numba compile events separately measure its JIT subset, without double counting T(K); imports are recorded separately. Requested thread limits and loaded library configuration are saved per worker. Streamtracer OpenMP support and maximum threads are recorded; requested limits alone do not establish actual parallel speedup.', '',
        'The resolution panels use the smallest available solve-once worker prefix for each size; larger HMI cases can use a checkpoint from a longer worker. Seed setup then includes that full prefix. The selected study_max_seeds is recorded in summary.csv.', '',
        'Only timings with matching dataset, resolution, seed count, thread profile, code and dependency fingerprints should be compared. No crossover is inferred between unmeasured points.', '',
        '## Completed milestones', '',
        '| Dataset / size | Backend | Threads | Seeds | Rep | T(K), s | Integration, s | Peak RSS, GiB |',
        '|---|---|---:|---:|---:|---:|---:|---:|']
    for r in usable:
        text.append(f'| {r["dataset"]} {r["nphi"]}x{r["ntheta"]} | {r["backend"]} | {r["threads"]} | {r["seeds"]} | {r["repetition"]} | {r["cumulative"]:.4f} | {r["integration"]:.4f} | {r["peak_rss_gib"]:.3f} |')
    if not usable:
        text.append('| No completed measured milestones | | | | | | | |')
    text += ['', '## Incomplete and excluded work', '', '| Case | Status | Completed milestones |', '|---|---|---|']
    for r in results:
        if r['status'] != 'complete':
            text.append(f'| {Path(r["folder"]).parent.name} | {r["status"]} | {r.get("completed_milestones", [])} |')
    if (root/'manifest.json').exists():
        manifest = json.loads((root/'manifest.json').read_text())
        for c in manifest['cases']:
            if c['status'] != 'prepared':
                text.append(f'| {c["id"]} | {c["status"]} | {c.get("error", "Memory gate will be rechecked on run")} |')
        text += ['', 'HMI acquisition: `' + manifest['hmi']['status'] + '`. Full provenance is in `hmi_acquisition.json` and original headers.']
    text += ['', '## Timing integrity and cold public API', '']
    for r in results:
        if r.get('checkpoints'):
            last = r['checkpoints'][-1]
            stages = last['cumulative']+last['serialization']
            overhead = r['process_wall']-stages
            text.append(f'- `{Path(r["folder"]).parent.name}`: wall {r["process_wall"]:.3f}s, accounted computation/output {stages:.3f}s, startup/other overhead {overhead:.3f}s; warmup={r["settings"]["warmup"]}, cold_public_api={r["settings"]["cold_public_api"]}.')
            for initialization in r.get('metadata', {}).get('initialization_events', []):
                text.append(f'  Imports: {initialization["imports"]:.3f}s; JIT compilation within solve: {initialization["jit_compile_seconds_within_solve"]:.3f}s; solve excluding JIT: {initialization["solve_excluding_jit_seconds"]:.3f}s.')
    text += ['', 'Peak RSS is sampled every 50 ms; pfsspy also records resource.getrusage high-water RSS. The conservative memory gate is rechecked before every worker and live tree RSS enforces the launch ceiling.',
             'Timeouts keep flushed batch checkpoints. Their timeout limits are never plotted as measured durations.', '',
             '## Validation and accuracy', '']
    for name in ('validation.json', 'accuracy.json'):
        if (root/name).exists():
            text += [f'`{name}`:', '```json', (root/name).read_text().strip(), '```', '']
        else:
            text.append(f'`{name}` has not been generated; this acceptance check is incomplete.')
    for stem in figures:
        text += ['', f'![{stem}]({stem}.png)']
    text += ['', 'Raw attempts: `measurements.jsonl`; per-attempt `result.json`, stage checkpoints, diagnostics, representative traces, namelists/configurations and logs in `runs/`. Dependency freeze: `requirements-freeze.txt`.']
    (root/'report.md').write_text('\n'.join(text)+'\n')
    print('Report:', root/'report.md', flush=True)


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    for command in ('prepare', 'run', 'report'):
        q = sub.add_parser(command)
        q.add_argument('--outdir', type=Path, default=REPO/'benchmarks/results')
        if command != 'report':
            q.add_argument('--nrho', type=int, default=120)
            q.add_argument('--seed-milestones', type=lambda x: sorted(set(map(int, x.split(',')))), default=[192, 768, 3072])
            q.add_argument('--memory-limit', type=float, help='GiB, in addition to system gate')
        if command == 'prepare':
            q.add_argument('--gong-file', type=Path, default=REPO/'initial_data/cr2077.gz')
            q.add_argument('--hmi-file', type=Path)
            q.add_argument('--download-hmi', action='store_true')
            q.add_argument('--jsoc-email', help='Registered email; defaults to JSOC_EMAIL')
            q.add_argument('--resolutions', type=resolutions, default=resolutions('90x45,180x90,360x180'))
            q.add_argument('--hmi-resolutions', type=resolutions, default=resolutions('600x240,720x360,900x360,1200x480'))
        if command == 'run':
            q.add_argument('--threads', type=lambda x: list(map(int, x.split(','))), default=[1, 14])
            q.add_argument('--repetitions', type=int, default=3)
            q.add_argument('--backends', nargs='+', choices=['cpp', 'cpp_volume', 'pfsspy'], default=['cpp', 'cpp_volume', 'pfsspy'])
            q.add_argument('--datasets', nargs='+', choices=['gong', 'hmi'])
            q.add_argument('--timeout', type=float, default=600, help='Seconds per worker')
            q.add_argument('--invocation-timeout', type=float, default=3600, help='Seconds for this invocation')
            q.add_argument('--resume', action='store_true')
            q.add_argument('--no-warmup', action='store_true')
            q.add_argument('--solver-bin', type=Path, default=REPO/'build/executables/potential_solver',
                           help='Path to potential_solver executable')
    return p


def main():
    args = parser().parse_args()
    if args.command != 'report':
        if args.nrho < 2 or not args.seed_milestones or min(args.seed_milestones) < 1:
            raise ValueError('Positive seed milestones and nrho>=2 required')
        if args.memory_limit is not None and args.memory_limit <= 0:
            raise ValueError('Memory limit must be positive')
    if args.command == 'run' and (min(args.threads) < 1 or args.repetitions < 1 or min(args.timeout, args.invocation_timeout) <= 0):
        raise ValueError('Threads, repetitions and timeouts must be positive')
    configure_environment(args.outdir, 1)
    globals()[args.command](args)


if __name__ == '__main__':
    main()
