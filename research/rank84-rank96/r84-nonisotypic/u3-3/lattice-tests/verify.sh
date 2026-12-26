#!/usr/bin/env bash
set -euo pipefail
earlier=$(realpath "${1:?Provide the prior rank84-nonisotypic directory}")
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
python_command=${2:-python3}
gap_command=${3:-}
work_dir=$(mktemp -d)
trap 'rm -rf -- "$work_dir"' EXIT
cp -- *.py "$work_dir/"
"$python_command" -B "$work_dir/quaternion_theta.py" "$earlier/reference" > "$work_dir/quaternion-theta.log"
"$python_command" -B "$work_dir/complete_theta.py" "$earlier/reference" > "$work_dir/positive-theta.log"
"$python_command" -B "$work_dir/cubic_theta.py" "$earlier/reference" > "$work_dir/cubic-theta.log"
"$python_command" -B "$work_dir/verify_screen.py" "$earlier" > "$work_dir/verification.log"
for file in quaternion-theta positive-theta cubic-theta; do
    cmp "$file.json" "$work_dir/$file.json"
    cmp "$file.log" "$work_dir/$file.log"
done
cmp remaining.json "$work_dir/remaining.json"
cmp verification.log "$work_dir/verification.log"
if [[ -n "$gap_command" ]]; then
    "$gap_command" -A -T -q -r -x 4096 verify_quaternion.g > "$work_dir/gap.log"
    cmp gap.log "$work_dir/gap.log"
fi
tail -3 "$work_dir/verification.log"
