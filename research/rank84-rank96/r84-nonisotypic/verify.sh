#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
python_command=${1:-python3}
gap_command=${2:-}
bundle_path=$PWD
temporary=$(mktemp -d)
trap 'rm -rf -- "$temporary"' EXIT

"$python_command" -B baseline/screen.py baseline/core-tables.log "$temporary/baseline.json" > "$temporary/baseline.log"
cmp baseline/results.json "$temporary/baseline.json"
cmp baseline/full.log "$temporary/baseline.log"

(
  cd psl2-7
  input=tables.log
  if [[ -n $gap_command ]]; then
    "$gap_command" -A -T -q -r -x 4096 reproduce.g > "$temporary/psl2-7-tables.log"
    cmp tables.log "$temporary/psl2-7-tables.log"
    input=$temporary/psl2-7-tables.log
  fi
  "$python_command" -B verify.py "$input" "$temporary/psl2-7.json" > "$temporary/psl2-7.log"
  cmp candidates.json "$temporary/psl2-7.json"
  cmp verification.log "$temporary/psl2-7.log"
)
u3_args=()
if [[ -n $gap_command ]]; then
  u3_args=(--regenerate "$gap_command" --ct reference/inputs/ctchecks.json)
  "$gap_command" -A -T -q -r -x 4096 central-covers/check.g > "$temporary/cover-tables.log"
  cmp central-covers/check.log "$temporary/cover-tables.log"
fi
"$python_command" -B u3-3/verify_u3_mixed.py baseline "${u3_args[@]}" > "$temporary/u3-3.log"
if [[ -n $gap_command ]]; then
  cmp u3-3/verification.log "$temporary/u3-3.log"
else
  tail -n +2 u3-3/verification.log > "$temporary/u3-3-expected.log"
  cmp "$temporary/u3-3-expected.log" "$temporary/u3-3.log"
fi

if [[ -n $gap_command ]]; then
  "$gap_command" -A -T -q -r -x 4096 u3-3/supplement/identify.g > "$temporary/u3-3-id.log"
  grep -Fxq 'U3(3) identified' "$temporary/u3-3-id.log"
fi
"$python_command" -B u3-3/supplement/verify_compression.py baseline u3-3 "$temporary/u3-3-final.json" > "$temporary/u3-3-compression.log"
cmp u3-3/supplement/verification.log "$temporary/u3-3-compression.log"
cmp u3-3/final-candidates.json "$temporary/u3-3-final.json"

"$python_command" -B central-covers/verify_cover.py baseline > "$temporary/cover.log"
cmp central-covers/verify_cover.log "$temporary/cover.log"
"$python_command" -B central-covers/final_case.py "$bundle_path/reference" > "$temporary/cover-final.log"
cmp central-covers/final_case.log "$temporary/cover-final.log"

"$python_command" -B commuting-primes/commuting.py reference > "$temporary/commuting.log"
cmp commuting-primes/commuting-verification.log "$temporary/commuting.log"
"$python_command" -B commuting-primes/eleven_three.py > "$temporary/eleven-three.log"
cmp commuting-primes/eleven-three.log "$temporary/eleven-three.log"
"$python_command" -B commuting-primes/eleven_three_theta.py reference > "$temporary/eleven-three-theta.log"
cmp commuting-primes/eleven-three-theta.log "$temporary/eleven-three-theta.log"

"$python_command" -B commuting-primes/c11-c3-square/verify_c11e2.py > "$temporary/c11-c3-square.log"
cmp commuting-primes/c11-c3-square/verification.log "$temporary/c11-c3-square.log"

printf '%s\n' 'All candidate lists and verification logs reproduced.'
