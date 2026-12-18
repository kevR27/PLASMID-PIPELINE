"""Small offline regression tests for the assembly process guard."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from bounded_process import AssemblyFailure, bounded_run


class TestAssemblyGuard(unittest.TestCase):
    def test_normal_exit(self):
        with tempfile.TemporaryDirectory() as folder:
            log = Path(folder) / 'log'
            bounded_run([sys.executable, '-c', 'print("finished")'], log, 5)
            self.assertEqual(log.read_text(), 'finished\n')

    def test_empty_queries(self):
        with tempfile.TemporaryDirectory() as folder:
            log = Path(folder) / 'log'
            script = 'import time; print("Warning: [blastn] Query is Empty!\\n"*5, flush=True); time.sleep(20)'
            with self.assertRaisesRegex(AssemblyFailure, 'Repeated empty BLAST queries'):
                bounded_run([sys.executable, '-c', script], log, 5, max_empty_queries=3)
            self.assertIn('Query is Empty!', log.read_text())

    def test_timeout(self):
        with tempfile.TemporaryDirectory() as folder:
            log = Path(folder) / 'log'
            with self.assertRaisesRegex(AssemblyFailure, 'timed out'):
                bounded_run([sys.executable, '-c', 'import time; time.sleep(20)'], log, 1)


if __name__ == '__main__':
    unittest.main()
