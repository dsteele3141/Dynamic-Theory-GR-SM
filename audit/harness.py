"""Assertion harness for derivation scripts (SageMath or plain Python).

Every result a script establishes is a CHECK: a computed boolean, printed as
``[PASS] label`` and asserted, so a run stops at the first failure.  A CONTROL is
a deliberately wrong alternative that must FAIL; it shows the check can tell a
right answer from a wrong one.  ``done()`` prints the closing RESULT line that
``audit.lint`` requires, so a script that dies part-way is caught.

    from audit.harness import Record
    rec = Record("so4_algebra")
    rec.check("[H, L_i] = 0", zero(comm(H, L(0))(f)))
    rec.control("unsymmetrised Runge-Lenz vector is not conserved",
                zero(comm(H, A_classical(0))(f)))
    rec.done()
"""
import sys

__all__ = ["Record"]


class Record:
    def __init__(self, name):
        self.name = name
        self.checks = 0
        self.controls = 0
        print("=" * 72)
        print(name)
        print("=" * 72)

    @staticmethod
    def _truth(cond):
        return bool(cond)

    def section(self, title):
        print("\n" + title)

    def check(self, label, cond):
        """A result: cond must be true."""
        ok = self._truth(cond)
        print("  [%s] %s" % ("PASS" if ok else "FAIL", label))
        if not ok:
            print("RESULT: FAILED at check: " + label)
            sys.stdout.flush()
            raise AssertionError("check failed: " + label)
        self.checks += 1

    def control(self, label, cond):
        """A negative control: cond states a WRONG alternative and must be false."""
        wrong_holds = self._truth(cond)
        print("  [%s] control: %s" % ("FAIL" if wrong_holds else "PASS", label))
        if wrong_holds:
            print("RESULT: FAILED at control: " + label)
            sys.stdout.flush()
            raise AssertionError("control did not fail: " + label)
        self.controls += 1

    def done(self):
        print("\nRESULT: %d checks and %d controls passed (%s)"
              % (self.checks, self.controls, self.name))
