#!/bin/sh
set -eu
cd "$(dirname "$0")/cube"
work=$(mktemp -d "${TMPDIR:-/tmp}/anchor-replay.XXXXXXXX")
trap 'python3 -B -c "import sys,shutil;shutil.rmtree(sys.argv[1])" "$work"' EXIT
"${CXX:-c++}" -std=c++17 -Wall -Wextra -O3 anchors.cpp -o "$work/search"
"$work/search" > "$work/log"
cmp "$work/log" anchors.log
python3 -B anchor_test.py > "$work/check"
cmp "$work/check" anchor_test.log
tail -2 "$work/log"
cat "$work/check"
