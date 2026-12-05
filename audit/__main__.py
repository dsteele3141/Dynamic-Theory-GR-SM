"""python3 -m audit {run|lint|tables} path/to/audit.json"""
import sys

from . import core


def main(argv):
    if len(argv) != 2 or argv[0] not in ("run", "lint", "tables"):
        print(__doc__)
        return 2
    cfg = core.load(argv[1])
    if argv[0] == "run":
        bad = core.run(cfg)
        return 1 if bad or core.lint(cfg, quiet=True) else 0
    if argv[0] == "lint":
        return 1 if core.lint(cfg) else 0
    return core.tables(cfg)


sys.exit(main(sys.argv[1:]))
