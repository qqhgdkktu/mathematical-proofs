#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONPATH PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
case "${1:-full}" in
  full) sh checks/verify.sh full
        sh prior/checks/verify.sh full
        sh growth/checks/verify.sh
        sh growth/checks/audit/verify.sh
        sh checks/frontier1107.sh;;
  core) sh checks/verify.sh core
        sh prior/checks/verify.sh core
        sh checks/frontier1107.sh;;
  *) echo 'Use full or core' >&2; exit 2;;
esac
