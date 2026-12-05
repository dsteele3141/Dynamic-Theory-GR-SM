# audit: re-runnable, audited derivations

A small toolkit (plain Python 3, no dependencies) for carrying out a derivation in
theoretical physics as scripts whose every result is asserted, and for keeping the
stored record, and the paper that cites it, consistent with the code.

## Pieces

| Module | Does |
|---|---|
| `audit.harness.Record` | `check(label, cond)` asserts a result; `control(label, cond)` asserts that a deliberately wrong alternative FAILS; `done()` closes the run. Prints `[PASS] ...` lines and a final `RESULT:` line. Works in SageMath and Python scripts. |
| `python3 -m audit run CFG` | runs every script listed in `CFG` (an `audit.json`), stores each output with the SHA-256 of the script that produced it, then lints. |
| `python3 -m audit lint CFG` | audits the stored record without re-running: output exists and comes from the current script; no `[FAIL]`; the run completed; every script contains checks; each step's stated count equals the checks + controls run; every **input pin** (file, lines, snippet) still matches the code. |
| `python3 -m audit tables CFG` | prints LaTeX rows for the step index and the inputs table, from the same file. |

`SAGE=/path/to/sage` selects the SageMath binary (default `sage` on the PATH).

## audit.json

```json
{
  "name": "hydrogen SO(4)",
  "results": "results",
  "scripts": ["so4_algebra.sage"],
  "steps":  [{"tag": "H1", "title": "so(4) algebra", "scripts": {"so4_algebra.sage": 14}}],
  "inputs": [{"input": "Hamiltonian", "file": "so4_algebra.sage", "lines": [33, 33],
              "contains": "- k / r * u", "paper": "$H=p^2/2m-k/r$", "check": "[H,L]=0"}]
}
```

An **input** is anything typed by hand rather than computed (a Hamiltonian, an
ansatz, a matrix representation). Results are computed and compared with forms
computed independently or with textbook formulas, so a reader who wants to know
whether the code is the paper need compare only the inputs; the pins keep the
paper's file:line references to them correct.

## Tests

    python3 -m unittest discover -s audit/tests -t .

Each test builds a tiny record and checks that `lint` passes it when sound and
catches each defect above (stale output, failed check, control that holds,
incomplete run, script without checks, wrong stated count, drifted pin).

## Example

`examples/hydrogen_so4/`: Pauli's hidden SO(4) symmetry of hydrogen and the
spectrum derived from it, a derivation independent of the main record.
