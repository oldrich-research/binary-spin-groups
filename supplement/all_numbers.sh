#!/bin/sh
# Recomputes the numbers of the paper and compares each output with the kept one: outputs/shipped without, outputs/complete with the tables of fetch_tables.py.
# usage: sh all_numbers.sh [refit]      environment variable PYTHON: the interpreter (default python3)
P="${PYTHON:-python3} -W ignore"; export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
K=outputs/shipped; [ -f input/kepler_eclipsing.tsv ] && [ -f input/other_orbits_rest.tsv ] && K=outputs/complete; echo "compared with $K"
T=$(mktemp -d) || exit 1; bad=0
if [ "$1" = refit ]; then $P 2_fits.py quick && $P 11_branches.py > "$T/branches.txt" || bad=1; cmp -s "$T/branches.txt" $K/branches.txt && echo "same     branches.txt" || { echo "DIFFERS  branches.txt"; bad=1; }; $P 20_added_checks.py refit > "$T/added_refit.txt" || bad=1; cmp -s "$T/added_refit.txt" $K/added_refit.txt && echo "same     added_refit.txt" || { echo "DIFFERS  added_refit.txt"; bad=1; }; fi
run() { out=$1; shift; if $P "$@" > "$T/$out" 2> "$T/err" && cmp -s "$T/$out" "$K/$out"; then echo "same     $out"; grep "^skipped" "$T/$out"; else echo "DIFFERS  $out ($*)"; cat "$T/err"; diff "$T/$out" "$K/$out" | head -5; bad=1; fi; }
run check_tables.txt 18_check_tables.py
run descriptive.txt 17_descriptive.py
run later_search.txt 19_later_search.py
run periods.txt 7_periods.py
run first_checks.txt 6_first_checks.py
run abrupt.txt 2_fits.py abrupt
run shares.txt 13_shares.py
run selection.txt 15_selection.py
run other.txt 3_other_samples.py
run fourth.txt 8_fourth_sample.py
run frozen_test.txt 16_frozen_test.py
run counts.txt 14_counts.py
run torque_bound.txt 12_torque_bound.py
run added_checks.txt 20_added_checks.py
run history.txt 21_history.py
$P registration/check.py | tail -1 | grep -q '^all records accounted for$' && echo "same     registration" || { echo "DIFFERS  registration"; bad=1; }
rm -r "$T"; [ $bad = 0 ] && echo "all outputs reproduced" || { echo "some outputs differ"; exit 1; }
