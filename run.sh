#!/bin/sh
set -eu
cd "$(dirname "$0")"
for name in local global_box ring direct controls
do
    python3 -B "$name.py"
done
