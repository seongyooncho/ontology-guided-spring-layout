#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./workers.sh

compile_solver scene -DOUTPUT_ALL_NODES=1
node scene.cjs
