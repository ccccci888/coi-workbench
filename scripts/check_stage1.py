"""Run focused correctness tests and preserve their actual result summary."""
from pathlib import Path
import sys
import unittest

from fishbarcode.data import save_json

suite = unittest.defaultTestLoader.discover("tests")
result = unittest.TextTestRunner(verbosity=2).run(suite)
save_json(Path("reports/test_results.json"), {
    "tests_run": result.testsRun,
    "failures": len(result.failures), "errors": len(result.errors), "skipped": len(result.skipped),
    "successful": result.wasSuccessful(),
    "notes": "Tests include source-derived split determinism when local data are present; no final-test prediction metrics are computed.",
})
sys.exit(0 if result.wasSuccessful() else 1)
