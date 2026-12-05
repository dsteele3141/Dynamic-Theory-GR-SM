"""run / lint / tables for a derivation record described by an audit.json file.

audit.json (paths relative to the file's directory):
{
  "name": "hydrogen SO(4)",
  "results": "results",
  "scripts": ["so4_algebra.sage", "spectrum.sage"],
  "steps":  [{"tag": "H1", "title": "SO(4) algebra",
              "scripts": {"so4_algebra.sage": 13}}],
  "inputs": [{"input": "Hamiltonian", "paper": "eq:H",
              "file": "so4_algebra.sage", "lines": [21, 22], "contains": "def H("}]
}

run    executes every script, storing its output as <results>/<stem>.out.txt with a
       first line recording the SHA-256 of the script that produced it.
lint   checks the stored record without re-running anything:
         * every script has a stored output, produced by the CURRENT script (hash);
         * the output contains no [FAIL] and ends with the harness RESULT line;
         * every script contains at least one check;
         * every step's stated count equals the checks + controls its scripts ran;
         * every input pin: the stated lines of the stated file contain the snippet,
           so a table that cites file:line cannot drift from the code.
tables prints LaTeX rows for the step index and the inputs table, generated from the
       same file, for \\input into a paper.
"""
import hashlib
import json
import os
import re
import subprocess
import sys

HEADER = "# audit-run script=%s sha256=%s"
RESULT = re.compile(r"^RESULT: (\d+) checks and (\d+) controls passed")
CHECK_CALL = re.compile(r"\.(check|control)\(")


def load(cfg_path):
    with open(cfg_path) as fh:
        cfg = json.load(fh)
    cfg["_dir"] = os.path.dirname(os.path.abspath(cfg_path))
    cfg.setdefault("results", "results")
    cfg.setdefault("steps", [])
    cfg.setdefault("inputs", [])
    return cfg


def sha(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def out_path(cfg, script):
    stem = os.path.splitext(os.path.basename(script))[0]
    return os.path.join(cfg["_dir"], cfg["results"], stem + ".out.txt")


def interpreter(script):
    if script.endswith(".sage"):
        return [os.environ.get("SAGE", "sage")]
    if script.endswith(".py"):
        return [sys.executable]
    raise SystemExit("no interpreter for " + script)


def repo_root():
    # the directory that contains the audit package
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def run(cfg):
    os.makedirs(os.path.join(cfg["_dir"], cfg["results"]), exist_ok=True)
    env = dict(os.environ)
    env["PYTHONPATH"] = repo_root() + os.pathsep + env.get("PYTHONPATH", "")
    failed = 0
    for s in cfg["scripts"]:
        path = os.path.join(cfg["_dir"], s)
        p = subprocess.run(interpreter(s) + [os.path.basename(path)],
                           cwd=os.path.dirname(path), env=env,
                           capture_output=True, text=True)
        with open(out_path(cfg, s), "w") as fh:
            fh.write(HEADER % (s, sha(path)) + "\n")
            fh.write(p.stdout)
            if p.stderr.strip():
                fh.write("\n# stderr\n" + p.stderr)
        status = "ok" if p.returncode == 0 else "FAIL"
        failed += p.returncode != 0
        print("%-45s %s" % (s, status))
    return failed


def stored_counts(cfg, script):
    """(checks, controls) from the stored output, or None if it did not complete."""
    with open(out_path(cfg, script)) as fh:
        lines = fh.read().splitlines()
    for ln in reversed(lines):
        m = RESULT.match(ln)
        if m:
            return int(m.group(1)), int(m.group(2))
    return None


def lint(cfg, quiet=False):
    problems, ok = [], 0

    def say(good, msg):
        nonlocal ok
        if good:
            ok += 1
        else:
            problems.append(msg)
        if not quiet:
            print("  [%s] %s" % ("OK" if good else "FAIL", msg))

    for s in cfg["scripts"]:
        path = os.path.join(cfg["_dir"], s)
        src = open(path).read()
        say(len(CHECK_CALL.findall(src)) > 0, "%s: contains checks" % s)
        op = out_path(cfg, s)
        if not os.path.exists(op):
            say(False, "%s: stored output exists" % s)
            continue
        text = open(op).read()
        first = text.splitlines()[0] if text else ""
        say(first == HEADER % (s, sha(path)),
            "%s: stored output was produced by the current script" % s)
        say("[FAIL]" not in text, "%s: no [FAIL] in stored output" % s)
        say(stored_counts(cfg, s) is not None, "%s: run completed (RESULT line)" % s)

    for st in cfg["steps"]:
        for s, n in st["scripts"].items():
            c = stored_counts(cfg, s) if os.path.exists(out_path(cfg, s)) else None
            got = None if c is None else c[0] + c[1]
            say(got == n, "step %s: %s states %d, record has %s" % (st["tag"], s, n, got))

    for pin in cfg["inputs"]:
        path = os.path.join(cfg["_dir"], pin["file"])
        a, b = pin["lines"]
        try:
            span = open(path).read().splitlines()[a - 1:b]
        except OSError:
            span = []
        say(any(pin["contains"] in ln for ln in span),
            "input '%s': %s:%d-%d contains %r" % (pin["input"], pin["file"], a, b,
                                                   pin["contains"]))

    print("\nSUMMARY  OK: %d  FAIL: %d  -> %s"
          % (ok, len(problems), "CLEAN" if not problems else "PROBLEMS"))
    return len(problems)


def tex(s):
    return s.replace("_", "\\_")


def tables(cfg):
    print("% step index (generated by audit tables)")
    for st in cfg["steps"]:
        scr = ", ".join("\\texttt{%s} (%d)" % (tex(os.path.splitext(s)[0]), n)
                        for s, n in st["scripts"].items())
        print("%s & %s & %s \\\\" % (st["tag"], st["title"], scr))
    print("% inputs (generated by audit tables)")
    for pin in cfg["inputs"]:
        a, b = pin["lines"]
        where = "%d" % a if a == b else "%d--%d" % (a, b)
        print("%s & %s & \\texttt{%s}: %s & %s \\\\"
              % (pin["input"], pin.get("paper", ""), tex(pin["file"]), where,
                 pin.get("check", "")))
    return 0
