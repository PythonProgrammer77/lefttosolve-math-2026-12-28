#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
geng=${GENG:-nauty-geng}
g++ -std=c++20 -O3 -march=native enumerate.cpp -o "$tmp/enumerate"
for n in {5..11}; do
    "$geng" "-D$((n-5))" "$n" | "$tmp/enumerate" "$n" > "$tmp/c$n.res"
done
python3 verify.py "$tmp"
