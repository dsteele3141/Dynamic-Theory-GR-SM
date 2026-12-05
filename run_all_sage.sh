#!/usr/bin/env bash
# Re-run every SageMath script, overwrite its stored output, then run the linter.
# Usage:  ./run_all_sage.sh            (uses `sage` on PATH)
#         SAGE=/path/to/sage ./run_all_sage.sh
# Exit status 0 only if every script completes and the linter reports CLEAN.
# Runtime: about 30 minutes on a desktop workstation; gr_projection_audit alone
# takes about 15.
set -u
SAGE="${SAGE:-sage}"
ROOT="$(cd "$(dirname "$0")" && pwd)"
command -v "$SAGE" >/dev/null 2>&1 || { echo "sage not found; set SAGE=/path/to/sage"; exit 2; }
fail=0; n=0
for L in Layer1 Layer2 Layer3; do
  cd "$ROOT/$L" || exit 1
  for s in Sage/*.sage; do
    [ -e "$s" ] || continue
    b=$(basename "$s" .sage); n=$((n+1))
    printf '%-55s ' "$L/$s"
    if "$SAGE" "$s" > "sage-results/$b.out.txt" 2>&1; then echo ok; else echo FAIL; fail=1; fi
  done
done
cd "$ROOT" && python3 linter.py > /dev/null
tail -n 4 linter.out.txt
grep -q "RESULT: CLEAN" linter.out.txt || fail=1
# audit toolkit: the paper's input pins, the toolkit's own tests, and the
# hydrogen SO(4) example (a second derivation; about 20 s)
echo; echo "audit: input pins";   python3 -m audit lint audit.json | tail -n 1 | grep -q CLEAN && echo "  CLEAN" || { echo "  FAIL"; fail=1; }
echo "audit: toolkit tests";      python3 -m unittest discover -s audit/tests -t . 2>&1 | tail -n 1
python3 -m unittest discover -s audit/tests -t . >/dev/null 2>&1 || fail=1
echo "audit: hydrogen SO(4) example"
SAGE="$SAGE" python3 -m audit run examples/hydrogen_so4/audit.json || fail=1
echo "$n scripts run; $([ $fail -eq 0 ] && echo ALL PASS || echo FAILURES ABOVE)"
exit $fail
