"""Preserve the actual test result without overwriting previous experiment records."""
from pathlib import Path
import sys
import unittest

from fishbarcode.data import save_json

result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.discover("tests"))
save_json(Path("reports/stage3_tests.json"), {
    "tests_run": result.testsRun, "failures": len(result.failures), "errors": len(result.errors),
    "skipped": len(result.skipped), "successful": result.wasSuccessful(),
    "scope": "Includes mandatory cross-species tie review, common-genus evidence limits, complete-pool species removal, calibration-only inputs and the known-correct selection floor.",
})
sys.exit(0 if result.wasSuccessful() else 1)
