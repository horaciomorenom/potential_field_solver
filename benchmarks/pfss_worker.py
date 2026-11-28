#!/usr/bin/env python3
"""Fresh-process pfsspy worker and cached FortranTracer adapter.

Private pfsspy interfaces are version-fingerprinted and validated against its
public tracer in validate_pfss.py. This follows pfsspy 1.2.0 tracing.py.
"""
import json
import os
from pathlib import Path
import resource
import sys
from time import perf_counter_ns

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmark_pfss import append_jsonl, configure_environment, write_json


def elapsed(start):
    return (perf_counter_ns()-start)/1e9


class CachedFortranTracer:
    def __init__(self, output, step_size=.5, max_steps=10000):
        from pfsspy.tracing import FortranTracer
        self.output = output
        self.public = FortranTracer(max_steps=max_steps, step_size=step_size)
        # vector_grid forces lazy output.bg construction exactly once.
        self.grid = self.public.vector_grid(output)
        self.public.tracer.ds = step_size*output.grid._grid_spacing[2]

    def prepare_seeds(self, xyz):
        import numpy as np
        import astropy.coordinates as c
        import astropy.units as u
        from astropy.constants import R_sun
        r, lat, phi = c.cartesian_to_spherical(*xyz.T)
        sky = c.SkyCoord(phi + self.output._lon0 - 180*u.deg, lat,
                         r*R_sun, frame=self.output.coordinate_frame)
        # Deliberately exercise the public coordinate conversion for parity.
        x, y, z = self.public.coords_to_xyz(sky, self.output)
        r, lat, phi = c.cartesian_to_spherical(x, y, z)
        strum = np.atleast_2d(np.stack((c.Longitude(phi).to_value(u.rad),
                                      np.sin(lat).to_value(u.one), np.log(r)), axis=-1))
        return sky, strum

    def integrate(self, strum):
        self.public.tracer.trace(strum, self.grid)
        return self.public.tracer.xs, self.public.tracer.ROT.copy()

    def convert(self, xs, rots, offset=0):
        import numpy as np
        import pfsspy
        from pfsspy.fieldline import FieldLine, FieldLines
        rho_ss = np.log(self.output.grid.rss)
        coords = []
        diagnostics = []
        for i, (x, rot) in enumerate(zip(xs, rots)):
            x = x[(x[:, 2] <= rho_ss) & (x[:, 2] >= 0) & (np.abs(x[:, 1]) < 1)]
            xyz = np.stack(pfsspy.coords.strum2cart(x[:, 2], x[:, 1], x[:, 0]), axis=-1)
            line = FieldLine(*xyz.T, self.output)
            coords.append(line)
            truncated = bool(np.any(rot == 1))
            nan_stop = bool(np.any(rot == -1))
            if truncated:
                status = 'truncated'
            elif nan_stop:
                status = 'null'
            elif len(xyz) < 2:
                status = 'empty'
            else:
                status = 'open' if line.is_open else 'closed'
            endpoint = [None]*6 if len(xyz) == 0 else [*xyz[0], *xyz[-1]]
            diagnostics.append({'seed_id': offset+i, 'status': status,
                'public_is_open': bool(line.is_open), 'forward_rot': int(rot[0]),
                'backward_rot': int(rot[1]), 'n_points': len(xyz),
                'finite': bool(np.isfinite(xyz).all()),
                **dict(zip(('x0', 'y0', 'z0', 'x1', 'y1', 'z1'), endpoint))})
        return FieldLines(coords), diagnostics


def metadata(started, imported, solved, adapter, settings):
    import threadpoolctl
    import numba
    import numpy as np
    try:
        layer = numba.threading_layer()
    except ValueError:
        layer = 'not_initialized'
    usage = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    from streamtracer.fortran.streamtracer import streamtracer as fortran
    return {'streamtracer_implementation': 'Fortran',
            'streamtracer_openmp_enabled': bool(fortran.openmp_enabled),
            'streamtracer_max_threads': int(fortran.get_max_threads()),
            'initialization_import_seconds': imported,
            'elapsed_since_worker_start': elapsed(started),
            'self_peak_rss_bytes': int(usage if sys.platform == 'darwin' else usage*1024),
            'thread_environment': {k: v for k, v in os.environ.items() if 'THREAD' in k or k == 'OMP_DYNAMIC'},
            'threadpools': threadpoolctl.threadpool_info(),
            'numba_num_threads': numba.get_num_threads(), 'numba_threading_layer': layer,
            'grid_shape': list(solved.bg.shape) if adapter is not None else None,
            'tracer_vector_shape': list(adapter.grid.vectors.shape) if adapter is not None else None,
            'settings': settings,
            'streamtracer_threading_note': 'Record loaded libraries; requested OMP limit is not a guarantee of tracer parallelism.'}


def main(config):
    started = perf_counter_ns()
    spec = json.loads(Path(config).read_text()); settings = spec['settings']
    folder = Path(spec['folder']); root = Path(spec['root']) if 'root' in spec else folder.parents[2]
    configure_environment(root, settings['threads'])
    import csv
    import numpy as np
    import pfsspy
    import sunpy.map
    import astropy.coordinates as c
    import astropy.units as u
    from astropy.constants import R_sun
    import threadpoolctl
    from numba.core import event
    from astropy.utils import iers
    iers.conf.auto_download = False
    imported = elapsed(started)
    # Context enforces limits on libraries loaded during imports as well.
    with threadpoolctl.threadpool_limits(settings['threads']):
        t = perf_counter_ns()
        m = sunpy.map.Map(spec['case']['file'])
        xyz = np.loadtxt(spec['seed_file'], delimiter=',', skiprows=1, ndmin=2)
        inp = pfsspy.Input(m, settings['nrho'], settings['rss'])
        boundary = elapsed(t)
        class CompileTimeAccumulator(event.Listener):
            def __init__(self):
                self._starts = []
                self.total = 0.0
            def on_start(self, ev):
                self._starts.append(perf_counter_ns())
            def on_end(self, ev):
                if self._starts:
                    self.total += (perf_counter_ns() - self._starts.pop()) / 1e9

        t = perf_counter_ns()
        compilation = CompileTimeAccumulator()
        with event.install_listener('numba:compile', compilation):
            output = pfsspy.pfss(inp)
        solve = elapsed(t)
        jit_compile = compilation.total
        append_jsonl(folder/'checkpoints.jsonl', {'type': 'initialization',
            'imports': imported, 'jit_compile_seconds_within_solve': jit_compile,
            'solve_excluding_jit_seconds': max(0, solve-jit_compile)})
        write_json(folder/'worker_metadata.json', metadata(started, imported, output, None, settings))
        if settings['cold_public_api']:
            # No access to bg/VectorGrid before this call: genuinely cold public trace.
            t = perf_counter_ns()
            r, lat, phi = c.cartesian_to_spherical(*xyz.T)
            seeds = c.SkyCoord(phi+output._lon0-180*u.deg, lat, r*R_sun, frame=output.coordinate_frame)
            seed_setup = elapsed(t)
            tracer = pfsspy.tracing.FortranTracer(max_steps=settings['max_steps'], step_size=settings['fortran_step'])
            t = perf_counter_ns()
            lines = tracer.trace(seeds, output)
            public_trace = elapsed(t)
            append_jsonl(folder/'checkpoints.jsonl', {'type': 'checkpoint', 'seeds': len(xyz),
                'boundary': boundary, 'solve': solve, 'tracer_setup': seed_setup,
                'integration': public_trace, 'conversion': 0, 'serialization': 0,
                'cold_public_trace_includes_lazy_setup_and_conversion': True})
            write_json(folder/'worker_metadata.json', metadata(started, imported, output, None, settings))
            return
        t = perf_counter_ns()
        adapter = CachedFortranTracer(output, settings['fortran_step'], settings['max_steps'])
        sky, strum = adapter.prepare_seeds(xyz)
        setup = elapsed(t)
        write_json(folder/'worker_metadata.json', metadata(started, imported, output, adapter, settings))
        integration = conversion = serialization = 0.0
        fields = ['seed_id', 'status', 'public_is_open', 'forward_rot', 'backward_rot', 'n_points', 'finite',
                  'x0', 'y0', 'z0', 'x1', 'y1', 'z1']
        with open(folder/'diagnostics.csv', 'w') as diag_file, open(folder/'representative.csv', 'w') as rep_file:
            diag = csv.DictWriter(diag_file, fieldnames=fields); diag.writeheader()
            rep = csv.writer(rep_file); rep.writerow(['line_id', 'x', 'y', 'z'])
            # Respect all requested milestones even when not multiples of 192.
            begin = 0
            for milestone in settings['milestones']:
                while begin < milestone:
                    end = min(begin+settings['batch_size'], milestone)
                    t = perf_counter_ns()
                    xs, rots = adapter.integrate(strum[begin:end])
                    batch_integration = elapsed(t); integration += batch_integration
                    t = perf_counter_ns()
                    lines, diagnostics = adapter.convert(xs, rots, begin)
                    conversion += elapsed(t)
                    t = perf_counter_ns()
                    diag.writerows(diagnostics); diag_file.flush()
                    for j, line in enumerate(lines):
                        if begin+j < 24:
                            rep.writerows((begin+j, *pos) for pos in np.column_stack((line._x, line._y, line._z)))
                    rep_file.flush()
                    serialization += elapsed(t)
                    append_jsonl(folder/'checkpoints.jsonl', {'type': 'checkpoint', 'seeds': end,
                        'boundary': boundary, 'solve': solve, 'tracer_setup': setup,
                        'integration': integration, 'conversion': conversion, 'serialization': serialization,
                        'batch_integration': batch_integration})
                    begin = end
        write_json(folder/'worker_metadata.json', metadata(started, imported, output, adapter, settings))


if __name__ == '__main__':
    main(sys.argv[1])
