import tempfile
import unittest
from pathlib import Path

from run_manifest import bind_output, completed_names, file_identity, fingerprint, lock_output


class RunManifestTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.output = self.root / 'audit_cc02.jsonl'

    def test_content_fingerprint(self):
        source = self.root / 'map.pcd'
        source.write_bytes(b'old')
        a = file_identity(source)
        source.write_bytes(b'new')
        b = file_identity(source)
        self.assertEqual(a['bytes'], b['bytes'])
        self.assertNotEqual(a['sha256'], b['sha256'])
        self.assertEqual(fingerprint({'b': 1, 'a': 2}), fingerprint({'a': 2, 'b': 1}))

    def test_resume_requires_identical_configuration(self):
        contract = {'seq': 'cc02', 'every': 1, 'map': 'hash'}
        manifest = bind_output(self.output, contract)
        self.output.write_text('{"name":"scan1"}\n')
        self.assertEqual(bind_output(self.output, contract), manifest)
        self.assertEqual(completed_names(self.output), {'scan1'})
        with self.assertRaisesRegex(ValueError, 'configuration differs'):
            bind_output(self.output, {**contract, 'every': 2})

    def test_historical_outputs_not_adopted(self):
        self.output.write_text('{"name":"scan1"}\n')
        with self.assertRaisesRegex(ValueError, 'unversioned'):
            bind_output(self.output, {'seq': 'cc02'})
        self.assertEqual(self.output.read_text(), '{"name":"scan1"}\n')

    def test_duplicate_or_partial_records_rejected(self):
        self.output.write_text('{"name":"a"}\n{"name":"a"}\n')
        with self.assertRaises(ValueError):
            completed_names(self.output)
        self.output.write_text('{"name":"a"}\n{"name":')
        with self.assertRaises(ValueError):
            completed_names(self.output)

        self.output.write_text('{"name":"a"}')
        with self.assertRaisesRegex(ValueError, 'Unterminated'):
            completed_names(self.output)

    def test_concurrent_writer_rejected(self):
        with lock_output(self.output):
            with self.assertRaises(RuntimeError):
                lock_output(self.output)
        with lock_output(self.output):
            pass


if __name__ == '__main__':
    unittest.main()
