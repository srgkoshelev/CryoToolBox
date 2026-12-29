"""Run the test suite and show every failure on the GitHub summary page.

GitHub shows the full log only to signed-in users and prints one line per
failed step. This script adds one annotation per failed test. It gives the
same result as ``python -m unittest`` run from the repository root.
"""

import os
import sys
import unittest

MAX_ANNOTATIONS = 9  # GitHub shows at most 10 errors per step


def escape(text):
    return text.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")


def annotate(result):
    problems = [("FAIL", test.id(), text) for test, text in result.failures]
    problems += [("ERROR", test.id(), text) for test, text in result.errors]
    problems += [
        ("FIXED?", test.id(), "Passes now: remove its @known_defect marker.")
        for test in result.unexpectedSuccesses
    ]
    shown, rest = problems[:MAX_ANNOTATIONS], problems[MAX_ANNOTATIONS:]
    for kind, name, text in shown:
        print(f"::error title={kind} {name}::{escape(text[-1500:])}")
    if rest:
        names = "\n".join(f"{kind} {name}" for kind, name, _ in rest)
        print(f"::error title={len(rest)} more::{escape(names)}")


if __name__ == "__main__":
    sys.path.insert(0, os.getcwd())
    suite = unittest.defaultTestLoader.discover(".")
    result = unittest.TextTestRunner(verbosity=1).run(suite)
    if result.testsRun == 0:
        sys.exit("No tests were found.")
    if os.environ.get("GITHUB_ACTIONS"):
        annotate(result)
    sys.exit(not result.wasSuccessful())
