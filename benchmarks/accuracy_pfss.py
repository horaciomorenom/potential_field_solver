#!/usr/bin/env python3
"""Outside-timing PFSS path diagnostics and 24-seed sensitivity experiments.

Read existing artifacts:
  .venv-benchmark-fortran/bin/python benchmarks/accuracy_pfss.py --outdir benchmarks/results
Run the small sensitivity protocol (separate from timing measurements):
  .venv-benchmark-fortran/bin/python benchmarks/accuracy_pfss.py --outdir benchmarks/results --sensitivity --resume

Protocol: use the first 24 fixed Sobol seeds from manifest.json; default to the
smallest prepared map per dataset (override with repeatable --case). Compare
C++ at the benchmark step and half that step, and FortranTracer at steps .5/.25
with nrho 60/120. Each combination runs in a fresh, sequential, memory-monitored
process. Keep R_ss=2.5, seed radius=1.06, C++ footpoint radius=1.03, and 10000
steps per direction. Different native stopping rules and radial discretizations
remain visible; these diagnostics do not establish equivalent accuracy.

Path metric: split each polyline at the point closest to its seed, clip each
connected branch to the spherical domain 1.03<=r<=2.5, pair forward/backward
branches by the smaller geometric discrepancy, and interpolate each pair at
equal arclength from the seed through the shorter branch. Endpoint distances
use the clipped branch ends, not the pfsspy photospheric endpoints. Report
common lengths and seed anchoring errors so truncation or coordinate mistakes
cannot masquerade as accuracy. All distances are in solar-radius units.
"""
import argparse
import csv
import json
from pathlib import Path
import sys
import time

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from benchmark_pfss import (GIB, code_identity, configure_environment, environment,
                            fingerprint, memory_budget, memory_gate, monitor,
                            read_jsonl, sha, write_json)


def load_paths(path):
    import numpy as np
    paths = {}
    if not path.exists():
        return paths
    with path.open() as stream:
        for row in csv.DictReader(stream):
            paths.setdefault(int(row['line_id']), []).append(
                [float(row[key]) for key in ('x', 'y', 'z')])
    return {key: np.asarray(value) for key, value in paths.items()}


def load_diagnostics(path):
    if not path.exists():
        return {}
    with path.open() as stream:
        return {int(row['seed_id']): row for row in csv.DictReader(stream)}


def exhausted(row):
    return (row.get('status') == 'truncated' or
            'truncated' in (row.get('backward'), row.get('forward')) or
            any(row.get(key) == '1' for key in ('forward_rot', 'backward_rot')))


def usable(row):
    return (not exhausted(row) and row.get('status') in ('open', 'closed') and
            str(row.get('finite', '')).lower() in ('true', '1'))


def clip_branch(branch, rmin=1.03, rmax=2.5):
    """Keep the connected seed-side component; intersect the first exit sphere."""
    import numpy as np
    if not len(branch):
        return branch
    result = [branch[0]]
    for point in branch[1:]:
        radius = np.linalg.norm(point)
        if rmin <= radius <= rmax:
            result.append(point)
            continue
        start = result[-1]
        delta = point-start
        target = rmin if radius < rmin else rmax
        roots = np.roots([np.dot(delta, delta), 2*np.dot(start, delta),
                         np.dot(start, start)-target**2]) if np.any(delta) else []
        candidates = [float(t.real) for t in roots if abs(t.imag) < 1e-9 and -1e-10 <= t.real <= 1+1e-10]
        if candidates:
            result.append(start+min(candidates)*delta)
        break
    return np.asarray(result)


def split_paths(path, seed):
    import numpy as np
    if len(path) < 2 or not np.isfinite(path).all():
        raise ValueError('Empty, one-point or nonfinite path')
    index = int(np.argmin(np.linalg.norm(path-seed, axis=1)))
    anchor_error = float(np.linalg.norm(path[index]-seed))
    # Exact seeds are present in native outputs. Never translate/rotate a path
    # to hide a discrepancy; measure anchor error before comparing branches.
    return [clip_branch(path[index::-1]), clip_branch(path[index:])], anchor_error


def interpolate(branch, positions):
    import numpy as np
    arc = np.r_[0., np.cumsum(np.linalg.norm(np.diff(branch, axis=0), axis=1))]
    keep = np.r_[True, np.diff(arc) > 1e-14]
    arc, points = arc[keep], branch[keep]
    return np.column_stack([np.interp(positions, arc, points[:, axis]) for axis in range(3)]), float(arc[-1])


def compare_paths(left, right, seed, samples=256):
    import numpy as np
    a, anchor_a = split_paths(left, seed)
    b, anchor_b = split_paths(right, seed)
    options = []
    for reversed_b in (False, True):
        bb = b[::-1] if reversed_b else b
        branches = []
        errors = []
        for branch_a, branch_b in zip(a, bb):
            _, length_a = interpolate(branch_a, [0])
            _, length_b = interpolate(branch_b, [0])
            common = min(length_a, length_b)
            if common <= 1e-10:
                continue
            coordinates_a, _ = interpolate(branch_a, np.linspace(0, common, samples))
            coordinates_b, _ = interpolate(branch_b, np.linspace(0, common, samples))
            distances = np.linalg.norm(coordinates_a-coordinates_b, axis=1)
            errors.extend(distances.tolist())
            branches.append({'common_length': common, 'left_length': length_a, 'right_length': length_b,
                'rms_separation': float(np.sqrt(np.mean(distances**2))),
                'max_separation': float(distances.max()),
                'clipped_endpoint_separation': float(np.linalg.norm(branch_a[-1]-branch_b[-1])),
                'left_endpoint_radius': float(np.linalg.norm(branch_a[-1])),
                'right_endpoint_radius': float(np.linalg.norm(branch_b[-1]))})
        if errors:
            options.append({'branches_reversed': reversed_b,
                'rms_common_path_separation': float(np.sqrt(np.mean(np.asarray(errors)**2))),
                'max_common_path_separation': float(max(errors)), 'branches': branches})
    if not options:
        raise ValueError('No common nonempty branch above r=1.03')
    best = min(options, key=lambda item: item['rms_common_path_separation'])
    best.update(left_seed_anchor_error=anchor_a, right_seed_anchor_error=anchor_b)
    return best


def compare_artifacts(left_folder, right_folder, seeds):
    import numpy as np
    left_folder, right_folder = Path(left_folder), Path(right_folder)
    a = load_diagnostics(left_folder/'diagnostics.csv')
    b = load_diagnostics(right_folder/'diagnostics.csv')
    ids = sorted(a.keys() & b.keys())
    eligible = [key for key in ids if usable(a[key]) and usable(b[key])]
    paths_a = load_paths(left_folder/'representative.csv')
    paths_b = load_paths(right_folder/'representative.csv')
    details = []
    for key in sorted(paths_a.keys() & paths_b.keys()):
        row = {'seed_id': key, 'left_status': a.get(key, {}).get('status'),
               'right_status': b.get(key, {}).get('status')}
        if key not in eligible:
            row.update(status='excluded_termination', left_exhausted=exhausted(a.get(key, {})),
                       right_exhausted=exhausted(b.get(key, {})))
        elif key >= len(seeds):
            row['status'] = 'missing_seed'
        else:
            try:
                row.update(compare_paths(paths_a[key], paths_b[key], seeds[key]), status='compared',
                           classifications_match=a[key]['status'] == b[key]['status'])
            except ValueError as exc:
                row.update(status='invalid_path', error=str(exc))
        details.append(row)
    valid = [row for row in details if row['status'] == 'compared']
    matches = sum(a[key]['status'] == b[key]['status'] for key in eligible)
    endpoints = [branch['clipped_endpoint_separation'] for row in valid
                 if row['classifications_match'] for branch in row['branches']]
    return {'left_folder': str(left_folder), 'right_folder': str(right_folder),
        'common_seed_count': len(ids), 'left_only_seed_count': len(a.keys()-b.keys()),
        'right_only_seed_count': len(b.keys()-a.keys()),
        'left_truncated_count': sum(exhausted(row) for row in a.values()),
        'right_truncated_count': sum(exhausted(row) for row in b.values()),
        'classification_eligible_count': len(eligible), 'classification_matches': matches,
        'classification_agreement_fraction': matches/len(eligible) if eligible else None,
        'classification_disagreement_seed_ids': [key for key in eligible if a[key]['status'] != b[key]['status']],
        'representative_paths_compared': len(valid),
        'median_common_path_rms': float(np.median([row['rms_common_path_separation'] for row in valid])) if valid else None,
        'max_common_path_separation': max((row['max_common_path_separation'] for row in valid), default=None),
        'median_clipped_endpoint_separation_matching_classification': float(np.median(endpoints)) if endpoints else None,
        'details': details}


def existing_comparisons(root, seeds):
    results = [json.loads(path.read_text()) for path in sorted((root/'runs').glob('*/*/result.json'))]
    env_file = root/'run_environment.json'
    if env_file.exists():
        active = json.loads(env_file.read_text()).get('comparison_fingerprint')
        results = [row for row in results if row.get('comparison_fingerprint') == active]
    groups = {}
    for row in results:
        s = row['settings']
        if s['warmup'] or s['cold_public_api']:
            continue
        # Require identical maps, seeds, workload and recorded environment/code.
        workload = {key: value for key, value in s.items() if key != 'backend'}
        key = fingerprint({'case': row['case']['sha256'], 'workload': workload,
                           'comparison': row.get('comparison_fingerprint')})
        groups.setdefault(key, {})[s['backend']] = row
    comparisons = []
    for pair in groups.values():
        if not {'cpp', 'pfsspy'} <= pair.keys():
            continue
        a, b = pair['cpp'], pair['pfsspy']
        summary = compare_artifacts(a['folder'], b['folder'], seeds)
        summary.update(case=a['case']['id'], threads=a['settings']['threads'],
            repetition=a['settings']['repetition'], max_seeds=a['settings']['max_seeds'],
            cpp_status=a['status'], pfsspy_status=b['status'])
        comparisons.append(summary)
    return comparisons


def sensitivity(args, manifest, seeds):
    import numpy as np
    root = args.outdir.resolve()
    candidates = [case for case in manifest['cases'] if case.get('file')]
    if args.case:
        cases = [case for case in candidates if case['id'] in args.case]
        unknown = set(args.case)-{case['id'] for case in cases}
        if unknown:
            raise ValueError(f'Unknown cases: {sorted(unknown)}')
    else:
        cases = [min([case for case in candidates if case['dataset'] == dataset],
                     key=lambda case: case['nphi']*case['ntheta'])
                 for dataset in sorted({case['dataset'] for case in candidates})]
    if len(seeds) < 24:
        raise ValueError('Sensitivity protocol requires at least 24 prepared Sobol seeds')
    seeds = seeds[:24]
    code, env = code_identity(), environment()
    deadline = time.monotonic()+args.invocation_timeout
    results, comparisons = [], []
    variants = [('cpp_base', 'cpp', 120, 1), ('cpp_half', 'cpp', 120, .5),
                ('pfss120_base', 'pfsspy', 120, 1), ('pfss120_half', 'pfsspy', 120, .5),
                ('pfss60_base', 'pfsspy', 60, 1), ('pfss60_half', 'pfsspy', 60, .5)]
    for case in cases:
        if sha(case['file']) != case['sha256']:
            raise ValueError(f'Canonical map changed: {case["file"]}')
        local = {}
        for name, backend, nrho, step_factor in variants:
            settings = {'backend': backend, 'threads': args.threads, 'nrho': nrho, 'rss': 2.5,
                'cpp_step': .003481428*step_factor, 'fortran_step': .5*step_factor,
                'max_steps': int(round(10000 / step_factor)), 'batch_size': 24, 'milestones': [24],
                'cold_public_api': False, 'seed_radius': 1.06, 'footpoint_radius_cpp': 1.03}
            ident = fingerprint({'case_sha': case['sha256'], 'seeds': seeds.tolist(),
                                 'settings': settings, 'code': code, 'environment': env})
            folder = root/'accuracy_runs'/case['id']/name/ident[:12]
            folder.mkdir(parents=True, exist_ok=True)
            result_path = folder/'result.json'
            if args.resume and result_path.exists():
                prior = json.loads(result_path.read_text())
                if (prior.get('fingerprint') == ident and prior['status'] == 'complete' and
                        (folder/'diagnostics.csv').exists() and (folder/'representative.csv').exists()):
                    results.append(prior); local[name] = prior; continue
            gate = memory_gate(memory_budget(case['nphi'], case['ntheta'], nrho) if backend == 'pfsspy' else GIB,
                               args.memory_limit)
            result = {'case': case['id'], 'variant': name, 'settings': settings, 'folder': str(folder),
                      'fingerprint': ident, 'memory': gate, 'map_sha256': case['sha256']}
            if not gate['allowed'] or time.monotonic() >= deadline:
                result['status'] = 'memory_excluded' if not gate['allowed'] else 'invocation_incomplete'
            else:
                configure_environment(root, args.threads)
                np.savetxt(folder/'seeds.csv', seeds, delimiter=',', header='x,y,z', comments='', fmt='%.17g')
                write_json(folder/'worker.json', {'case': case, 'settings': settings, 'folder': str(folder),
                                                'root': str(root), 'seed_file': str(folder/'seeds.csv')})
                if backend == 'cpp':
                    config = {'modules': 'magnetogram fieldline_trace', 'magnetogram_file': case['file'],
                        'remove_monopole': 'false', 'source_surface_radius': 2.5,
                        'fieldline_seed_mode': 'file', 'fieldline_seed_file': folder/'seeds.csv',
                        'fieldline_batch_size': 24, 'fieldline_write_output': 'false',
                        'fieldline_r_seed': 1.06, 'fieldline_r_end': 1.03, 'fieldline_r_max': 2.5,
                        'fieldline_step': settings['cpp_step'], 'fieldline_max_steps': settings['max_steps'],
                        'fieldline_metrics_file': folder/'checkpoints.jsonl',
                        'fieldline_diagnostics_file': folder/'diagnostics.csv',
                        'fieldline_representative_file': folder/'representative.csv'}
                    (folder/'namelist.txt').write_text(''.join(f'{key} {value}\n' for key, value in config.items()))
                    command = [str(REPO/'build/executables/potential_solver'), str(folder/'namelist.txt')]
                else:
                    command = [sys.executable, str(REPO/'benchmarks/pfss_worker.py'), str(folder/'worker.json')]
                for filename in ('checkpoints.jsonl', 'diagnostics.csv', 'representative.csv', 'worker_metadata.json'):
                    (folder/filename).unlink(missing_ok=True)
                print(f'accuracy: {case["id"]} {name}', flush=True)
                result.update(monitor(command, folder, args.timeout, deadline, gate['ceiling_bytes']))
                complete = any(row.get('seeds') == 24 for row in read_jsonl(folder/'checkpoints.jsonl'))
                if result['status'] == 'complete' and not complete:
                    result['status'] = 'failed_missing_checkpoint'
            write_json(result_path, result)
            results.append(result); local[name] = result
        pairs = [('cpp_base', 'cpp_half', 'cpp_step_halving'),
                 ('pfss120_base', 'pfss120_half', 'fortran_step_halving_nrho120'),
                 ('pfss60_base', 'pfss60_half', 'fortran_step_halving_nrho60'),
                 ('pfss60_base', 'pfss120_base', 'radial_resolution_base_step'),
                 ('pfss60_half', 'pfss120_half', 'radial_resolution_half_step'),
                 ('cpp_base', 'pfss120_base', 'cross_backend_base'),
                 ('cpp_half', 'pfss120_half', 'cross_backend_half')]
        for a, b, label in pairs:
            if local[a]['status'] != 'complete' or local[b]['status'] != 'complete':
                comparisons.append({'case': case['id'], 'comparison': label, 'status': 'incomplete',
                                    'left_status': local[a]['status'], 'right_status': local[b]['status']})
                continue
            comparison = compare_artifacts(local[a]['folder'], local[b]['folder'], seeds)
            comparison.update(case=case['id'], comparison=label, status='complete')
            comparisons.append(comparison)
    return {'workers': results, 'comparisons': comparisons, 'environment': env,
            'code': code, 'seeds_sha256': manifest['seeds_sha256'],
            'status': 'complete' if all(row['status'] == 'complete' for row in results) else 'incomplete'}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--outdir', type=Path, default=REPO/'benchmarks/results')
    parser.add_argument('--sensitivity', action='store_true')
    parser.add_argument('--case', action='append', help='Prepared case ID; repeat to select multiple')
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--timeout', type=float, default=600)
    parser.add_argument('--invocation-timeout', type=float, default=1800)
    parser.add_argument('--memory-limit', type=float, help='Additional maximum worker RSS, GiB')
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    if min(args.threads, args.timeout, args.invocation_timeout) <= 0 or (args.memory_limit is not None and args.memory_limit <= 0):
        parser.error('Threads, timeouts and memory limits must be positive')
    configure_environment(args.outdir, args.threads)
    import numpy as np
    root = args.outdir.resolve()
    manifest = json.loads((root/'manifest.json').read_text())
    if sha(manifest['seeds']) != manifest['seeds_sha256']:
        raise ValueError('Seed artifact checksum changed')
    seeds = np.loadtxt(manifest['seeds'], delimiter=',', skiprows=1, ndmin=2)
    existing = existing_comparisons(root, seeds)
    output = {'schema': 1, 'status': 'complete' if existing else 'no_matched_timing_artifacts',
        'seeds_sha256': manifest['seeds_sha256'],
        'units': 'solar_radius', 'protocol': __doc__, 'timing_artifact_comparisons': existing,
        'notes': ['Diagnostics run outside timing measurements.',
                  'Direction is paired geometrically; no rotations/translations are fitted.',
                  'Exhaustion excludes a seed even if its other direction reaches the source surface.',
                  'Endpoint distances use clipped branches; compare matching topology separately.',
                  'nrho changes also change the native Fortran physical step at fixed step_size.',
                  'Shorter common path length is reported; this metric is not an error relative to truth.']}
    accuracy_path = root/'accuracy.json'
    if args.sensitivity:
        output['sensitivity'] = sensitivity(args, manifest, seeds)
        output['status'] = output['sensitivity']['status']
    elif accuracy_path.exists():
        # Refreshing artifact diagnostics must not discard an expensive protocol.
        prior = json.loads(accuracy_path.read_text())
        if 'sensitivity' in prior:
            output['sensitivity'] = prior['sensitivity']
    write_json(accuracy_path, output)
    print(f'Accuracy: {accuracy_path}; matched comparisons={len(existing)}', flush=True)


if __name__ == '__main__':
    main()
