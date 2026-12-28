#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 -I -S bounds/check_bounds.py
python3 -I -S mordell/mordell.py
(cd ranks && python3 -I -S check_points.py)
for name in examples combos; do
    python3 -I -S "examples/$name.py" > "$tmp/$name.txt"
    cmp "examples/$name.txt" "$tmp/$name.txt"
done
"${CXX:-c++}" -std=c++17 -O3 saturation/gamma_check.cpp -o "$tmp/gamma"
"$tmp/gamma" > "$tmp/gamma.txt"
cmp saturation/gamma.txt "$tmp/gamma.txt"
echo "Checks passed. Full finite verification and PARI descent are separate."
