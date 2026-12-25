"""Record the current correctness suite separately from the stage-one historical result."""
from pathlib import Path
import sys
import unittest

from fishbarcode.data import save_json

suite = unittest.defaultTestLoader.discover("tests")
result = unittest.TextTestRunner(verbosity=2).run(suite)
save_json(Path("reports/stage2_tests.json"), {
    "tests_run": result.testsRun, "failures": len(result.failures), "errors": len(result.errors),
    "skipped": len(result.skipped), "successful": result.wasSuccessful(),
    "scope": "Data invariants, simulation provenance, fold separation, decision gates, macro metrics, frozen-policy reference binding and development cache integrity.",
})
sys.exit(0 if result.wasSuccessful() else 1)
