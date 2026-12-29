#!/bin/sh
# Run from any directory. "full" repeats all prime and plane enumerations.
set -eu
cd "$(dirname "$0")"
root=$PWD
export PYTHONDONTWRITEBYTECODE=1
python3 -B -c 'import sys; assert __debug__ and sys.version_info >= (3,10)'
work=$(mktemp -d "${TMPDIR:-/tmp}/rotation-replay.XXXXXXXX")
trap 'python3 -B -c "import sys,shutil;shutil.rmtree(sys.argv[1])" "$work"' EXIT
match () {
 out=$1
 shift
 python3 -B "$@" > "$work/log"
 cmp "$out" "$work/log"
 echo "OK $out"
}
cd "$root/global"
match final19.log final19.py
match test_rotations.log test_rotations.py
match final23.log final23.py
match triangle.log triangle.py
cd "$root/cube"
match controls.log controls.py
match focus.log focus.py
match parity.log parity.py
match four-check.log four.py
cd "$root/last"
match last.log last.py ../cube
if test "${1:-}" = full
then
 cd "$root/cube"
 match verify.log bounded.py
 match extra.log bounded.py 1500000 1000000
 match frontier.log bounded.py 1800000 1500000
 match interval.log bounded.py 2600000 1800000
 match four.log bounded.py 4000000 2600000
 cd "$root/global"
 "${CXX:-c++}" -std=c++17 -O3 scan.cpp -o "$work/scan"
 match populations.log populations.py "$work/scan"
 cd "$root/local"
 cp local.py census.py scan61.py "$work/"
 (cd "$work" && python3 -B scan61.py > census61.log)
 cmp census61.log "$work/census61.log"
 cmp upto61.txt "$work/upto61.txt"
 "${CXX:-c++}" -std=c++17 -O3 recheck.cpp -o "$work/recheck"
 "$work/recheck" > "$work/recheck.txt"
 {
  python3 -B local.py
  python3 -B census.py
  python3 -B -c 'from pathlib import Path; import re; A=Path("upto61.txt").read_text().splitlines(); n=int(re.search(r"prefixes\D+(\d+)",Path("census61.log").read_text())[1]); print("prefixes",n,"total",len(A),"up to 53",sum(all(int(d)%61 for d in l.split())for l in A))'
  python3 -B compare.py < "$work/recheck.txt"
 } > "$work/checks.log"
 cmp checks.log "$work/checks.log"
 echo "OK local/upto61.txt and checks.log"
fi
echo "Replay OK"
