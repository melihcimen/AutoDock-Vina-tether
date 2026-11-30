#!/usr/bin/env bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
if ! command -v python3 >/dev/null; then
    echo 'SKIP merge verification: python3 is missing'
    exit 77
fi
exec python3 -B "$here/merge_verify.py"
