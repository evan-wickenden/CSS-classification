#!/usr/bin/env bash
# Run every claim check and regression test, stopping at the first failure.
set -euo pipefail

repo_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -gt 1 || ${1:-} == --help || ${1:-} == -h ]]; then
    echo "Usage: $0 [output-directory]"
    echo "Defaults to REPOSITORY/build. Override executables with PYTHON and M2."
    [[ $# -le 1 ]] && exit 0 || exit 2
fi
output_dir="${1:-$repo_dir/build}"
python_bin="${PYTHON:-python3}"
m2_bin="${M2:-M2}"
command -v "$python_bin" >/dev/null || { echo "Python executable not found: $python_bin" >&2; exit 127; }
command -v "$m2_bin" >/dev/null || { echo "Macaulay2 executable not found: $m2_bin" >&2; exit 127; }
"$python_bin" -c 'import sys; assert sys.version_info >= (3, 10), "Python 3.10 or newer is required"'
mkdir -p "$output_dir"
output_dir="$(cd -- "$output_dir" && pwd)"
export PYTHONDONTWRITEBYTECODE=1
export M2="$m2_bin"
# -O/PYTHONOPTIMIZE would disable the certificate assertions.
unset PYTHONOPTIMIZE

{
    "$python_bin" --version
    "$m2_bin" --version
} > "$output_dir/versions.txt" 2>&1
printf 'Check\tSeconds\tStatus\n' > "$output_dir/summary.tsv"

run_check() {
    local name="$1"
    shift
    local started=$SECONDS
    printf '%-30s' "$name"
    if "$@" > "$output_dir/$name.log" 2>&1; then
        local elapsed=$((SECONDS - started))
        printf 'PASS (%ss)\n' "$elapsed"
        printf '%s\t%s\tPASS\n' "$name" "$elapsed" >> "$output_dir/summary.tsv"
    else
        local status=$?
        printf 'FAIL (exit %s)\n' "$status"
        printf '%s\t%s\tFAIL\n' "$name" "$((SECONDS - started))" >> "$output_dir/summary.tsv"
        tail -n 60 "$output_dir/$name.log" >&2
        echo "Full log: $output_dir/$name.log" >&2
        exit "$status"
    fi
}

run_check python_regressions "$python_bin" -m unittest discover -s "$repo_dir/tests" -p 'test_*.py' -v
run_check constraint_regressions "$m2_bin" --script "$repo_dir/tests/test_constraints.m2"
run_check characteristic_regressions "$m2_bin" --script "$repo_dir/tests/test_characteristic_ideals.m2"
run_check weighted_qss_regressions "$m2_bin" --script "$repo_dir/tests/test_weighted_qss.m2"
run_check fcc_decompositions "$python_bin" "$repo_dir/scripts/fcc_decompositions.py" --check-products --json "$output_dir/fcc-decompositions.json"
run_check fcc_operator_algebra "$python_bin" "$repo_dir/scripts/fcc_operator_algebra.py" --check-products --json "$output_dir/fcc-operators.json"
run_check kernel_C5 "$m2_bin" --script "$repo_dir/scripts/kernel_C5.m2"
run_check fcc_C5_resolution "$m2_bin" --script "$repo_dir/scripts/fcc_C5_resolution.m2"
run_check fcc_duality "$m2_bin" --script "$repo_dir/scripts/fcc_duality.m2"
run_check weighted_qss_C5 "$m2_bin" --script "$repo_dir/scripts/weighted_qss_C5.m2"
run_check weighted_qss_C5_C8 "$m2_bin" --script "$repo_dir/scripts/weighted_qss_C5_C8.m2"
run_check weighted_qss_FCC_n4 "$m2_bin" --script "$repo_dir/scripts/weighted_qss_FCC_n4.m2"
run_check four_planar_resolutions "$m2_bin" --script "$repo_dir/scripts/four_planar_resolutions.m2"
run_check characteristic_ideals "$m2_bin" --script "$repo_dir/scripts/characteristic_ideals.m2"

printf '\nAll checks passed. Logs, versions, timings, and certificates: %s\n' "$output_dir"
