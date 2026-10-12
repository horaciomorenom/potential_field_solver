"""Fast control-flow and boundary-preparation checks; no production solve."""
import argparse
import json
from pathlib import Path
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import benchmark_pfss as bench


class BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        bench.configure_environment(self.root)

    def test_overlap_conserves_area_and_wraps_longitude(self):
        import numpy as np
        source = np.linspace(30, 390, 13)
        target = np.linspace(0, 360, 9)
        w = bench.overlap_weights(source, target, periodic=True)
        data = np.arange(12, dtype=float)
        result = w @ data
        self.assertAlmostEqual(float(np.dot(result, np.diff(target))),
                               float(np.dot(data, np.diff(source))), places=10)
        np.testing.assert_allclose(w @ np.ones(12), 1)
        with self.assertRaises(ValueError):
            bench.overlap_weights([0, 1], [0, 2])

    def test_memory_gate_uses_both_system_limits_and_user_limit(self):
        from types import SimpleNamespace
        with patch('psutil.virtual_memory', return_value=SimpleNamespace(
                total=24*bench.GIB, available=8*bench.GIB)):
            self.assertEqual(bench.memory_gate(5*bench.GIB)['ceiling_bytes'], 6*bench.GIB)
            self.assertFalse(bench.memory_gate(7*bench.GIB)['allowed'])
            self.assertFalse(bench.memory_gate(5*bench.GIB, 4)['allowed'])
        self.assertEqual(bench.memory_budget(90, 45, 120),
                         24*8*91*46*121+bench.GIB)

    def test_partial_jsonl_keeps_completed_checkpoints(self):
        path = self.root/'checkpoints.jsonl'
        path.write_text('{"seeds":192}\n{"seeds":')
        self.assertEqual(bench.read_jsonl(path), [{'seeds': 192}])

    def test_source_map_axis_reversal_units_and_nonfinite(self):
        import numpy as np
        from astropy.io import fits
        header = bench.canonical_header(6, 4, '2024-05-08')
        data = np.arange(24, dtype=float).reshape(4, 6)
        data[0, 1] = np.nan
        data[1, 2] = np.inf
        # Tesla-to-Gauss scaling and both negative WCS axes exercise the
        # physical interpretation independently of the canonical output format.
        header['BUNIT'] = 'T'
        for axis, size in [(1, 6), (2, 4)]:
            header[f'CDELT{axis}'] *= -1
            header[f'CRPIX{axis}'] = size+1-header[f'CRPIX{axis}']
        path = self.root/'reversed.fits.gz'
        fits.PrimaryHDU(data[::-1, ::-1], header).writeto(path)
        actual, lon, mu, _, _ = bench.source_map(path)
        np.testing.assert_array_equal(actual, np.nan_to_num(data, posinf=0)*1e4)
        np.testing.assert_allclose(lon, np.linspace(0, 360, 7), atol=1e-12)
        np.testing.assert_allclose(mu, np.linspace(-1, 1, 5), atol=1e-12)

    def test_timeout_preserves_completed_checkpoint(self):
        path = self.root/'checkpoints.jsonl'
        script = ('import pathlib,sys,time; '
                  'pathlib.Path(sys.argv[1]).write_text(\'{"seeds":192}\\n\'); '
                  'time.sleep(10)')
        result = bench.monitor([sys.executable, '-c', script, str(path)],
                               self.root, .3, time.monotonic()+5, 2*bench.GIB)
        self.assertEqual(result['status'], 'timeout')
        self.assertEqual(bench.read_jsonl(path), [{'seeds': 192}])
        self.assertLess(result['process_wall'], 5)

    def test_live_memory_abort_and_invocation_timeout(self):
        command = [sys.executable, '-c', 'import time; time.sleep(10)']
        result = bench.monitor(command, self.root, 5, time.monotonic()+5, 1)
        self.assertEqual(result['status'], 'memory_aborted')
        result = bench.monitor(command, self.root, 5, time.monotonic()-1, 2*bench.GIB)
        self.assertEqual(result['status'], 'invocation_timeout')

    def manifest(self):
        import numpy as np
        boundary = self.root/'map.fits.gz'; boundary.write_bytes(b'fixture')
        seeds = self.root/'seeds.csv'
        np.savetxt(seeds, [[1.06, 0, 0], [0, 1.06, 0]], delimiter=',',
                   header='x,y,z', comments='')
        case = {'id': 'fixture_4x2', 'dataset': 'fixture', 'nphi': 4, 'ntheta': 2,
                'file': str(boundary), 'sha256': bench.sha(boundary)}
        bench.write_json(self.root/'manifest.json', {'seed_count': 2,
            'seeds': str(seeds), 'seeds_sha256': bench.sha(seeds), 'cases': [case]})
        return argparse.Namespace(outdir=self.root, seed_milestones=[2], datasets=None,
            invocation_timeout=10, no_warmup=True, repetitions=1, threads=[1],
            backends=['cpp'], nrho=12, memory_limit=None, resume=True, timeout=5)

    def test_resume_and_fingerprint_change(self):
        args = self.manifest()
        gate = {'allowed': True, 'ceiling_bytes': 10*bench.GIB}
        def completed(command, folder, *unused):
            bench.append_jsonl(folder/'checkpoints.jsonl', {'type': 'checkpoint',
                'seeds': 2, 'integration': .1, 'conversion': .01,
                'serialization': .005, 'preparation': .01, 'seed_setup': .01})
            return {'status': 'complete', 'process_wall': .2,
                    'sampled_peak_rss_bytes': 100, 'returncode': 0}
        with patch.object(bench, 'environment', return_value={'fixture': 1}), \
             patch.object(bench, 'code_identity', return_value={'fixture': 1}), \
             patch.object(bench, 'memory_gate', return_value=gate), \
             patch.object(bench, 'report'), \
             patch.object(bench, 'monitor', side_effect=completed) as monitor:
            bench.run(args)
            self.assertEqual(monitor.call_count, 1)
            bench.run(args)
            self.assertEqual(monitor.call_count, 1)
            args.nrho = 13
            bench.run(args)
            self.assertEqual(monitor.call_count, 2)
        self.assertEqual(len(list((self.root/'runs').glob('*/*/result.json'))), 2)

    def test_tampered_seed_rejected_and_memory_exclusion_recorded(self):
        args = self.manifest()
        with patch.object(bench, 'environment', return_value={}), \
             patch.object(bench, 'code_identity', return_value={}), \
             patch.object(bench, 'report'), \
             patch.object(bench, 'memory_gate', return_value={'allowed': False,
                 'ceiling_bytes': 0}), patch.object(bench, 'monitor') as monitor:
            bench.run(args)
            monitor.assert_not_called()
        row = bench.read_jsonl(self.root/'measurements.jsonl')[0]
        self.assertEqual(row['status'], 'memory_excluded')
        (self.root/'seeds.csv').write_text('tampered')
        with self.assertRaisesRegex(ValueError, 'checksum'):
            bench.run(args)

    def test_failed_download_is_explicit_and_does_not_block_gong(self):
        from sunpy.net import Fido
        with patch.object(Fido, 'search', side_effect=RuntimeError('mock network failure')):
            path, info = bench.acquisition(self.root, 'test@example.org', None)
        self.assertIsNone(path)
        self.assertEqual(info['status'], 'acquisition_failed')
        self.assertIn('mock network failure', info['error'])
        self.assertEqual(json.loads((self.root/'hmi_acquisition.json').read_text()), info)


if __name__ == '__main__':
    unittest.main()
