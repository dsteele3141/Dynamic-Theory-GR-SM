"""Tests for the audit toolkit (plain Python, no SageMath needed).

    python3 -m unittest discover -s audit/tests -t .

Each test builds a tiny record in a temporary directory and checks that lint
passes it when sound and catches each kind of defect it claims to catch.
"""
import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest

from audit import core

GOOD = '''from audit.harness import Record
rec = Record("demo")
x = 2
rec.check("x + x = 4", x + x == 4)    # pinned input below
rec.control("x + x = 5", x + x == 5)
rec.done()
'''


class AuditTest(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.write("demo.py", GOOD)
        self.cfg = {"name": "demo", "results": "results", "scripts": ["demo.py"],
                    "steps": [{"tag": "D1", "title": "demo", "scripts": {"demo.py": 2}}],
                    "inputs": [{"input": "x", "file": "demo.py", "lines": [3, 3],
                                "contains": "x = 2"}]}

    def tearDown(self):
        shutil.rmtree(self.d)

    def write(self, name, text):
        with open(os.path.join(self.d, name), "w") as fh:
            fh.write(text)

    def cfg_load(self):
        p = os.path.join(self.d, "audit.json")
        with open(p, "w") as fh:
            json.dump(self.cfg, fh)
        return core.load(p)

    def run_and_lint(self, rerun=True):
        cfg = self.cfg_load()
        with contextlib.redirect_stdout(io.StringIO()):
            if rerun:
                core.run(cfg)
            return core.lint(cfg, quiet=True)

    def test_sound_record_is_clean(self):
        self.assertEqual(self.run_and_lint(), 0)

    def test_stale_output_is_caught(self):
        self.run_and_lint()
        self.write("demo.py", GOOD.replace("x = 2", "x = 2  # edited"))
        self.assertGreater(self.run_and_lint(rerun=False), 0)

    def test_failed_check_is_caught(self):
        self.write("demo.py", GOOD.replace("x + x == 4", "x + x == 3"))
        self.assertGreater(self.run_and_lint(), 0)

    def test_control_that_holds_is_caught(self):
        self.write("demo.py", GOOD.replace("x + x == 5", "x + x == 4"))
        self.assertGreater(self.run_and_lint(), 0)

    def test_incomplete_run_is_caught(self):
        self.write("demo.py", GOOD.replace("rec.done()", "raise SystemExit(0)"))
        self.assertGreater(self.run_and_lint(), 0)

    def test_script_without_checks_is_caught(self):
        self.write("demo.py", 'print("x + x = 4")\nprint("RESULT: 0 checks and 0 controls passed")\n')
        self.cfg["steps"] = []
        self.assertGreater(self.run_and_lint(), 0)

    def test_wrong_stated_count_is_caught(self):
        self.cfg["steps"][0]["scripts"]["demo.py"] = 3
        self.assertGreater(self.run_and_lint(), 0)

    def test_drifted_input_pin_is_caught(self):
        self.write("demo.py", "# a new first line\n" + GOOD)
        self.assertGreater(self.run_and_lint(), 0)


if __name__ == "__main__":
    unittest.main()
