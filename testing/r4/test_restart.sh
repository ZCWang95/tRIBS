#!/usr/bin/env bash
# Big Spring wet-window restart, inclusive of the July storm.
set -euo pipefail
if (( $# < 3 )); then
    echo 'Usage: test_restart.sh SERIAL_BINARY BIG_SPRING_DIR NEW_OUTPUT_DIR [KEY=VALUE ...]' >&2
    exit 2
fi
binary=$1
bench=$2
out=$3
shift 3
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$bench/$out/restart"
input=src/in_files/big_spring.in
python3 "$here/runcase.py" "$binary" "$bench" "$input" "$out/full" "$@" \
    STARTDATE=07/01/2016/00/00 RUNTIME=720 RESTARTMODE=1 RESTARTINTRVL=360 "RESTARTDIR=$out/restart/"
python3 "$here/runcase.py" "$binary" "$bench" "$input" "$out/resumed" "$@" \
    STARTDATE=07/16/2016/00/00 RUNTIME=360 RESTARTMODE=2 "RESTARTFILE=$out/restart/tRIBS_Rstrt_00360"
python3 "$here/check_restart.py" "$bench/$out/full_Outlet.qout" "$bench/$out/resumed_Outlet.qout" \
    --duration-hours 720 --split-hours 360 --step-minutes 3.75
