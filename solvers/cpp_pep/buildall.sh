#!/bin/bash
# buildall.sh PROG JOBS "S P Q" ...
cd "$(dirname "$0")"
prog=$1; J=$2; shift 2
printf '%s\n' "$@" | xargs -P $J -I{} bash -c 'set -- {}; bash build.sh $1 $2 $3 '$prog' ${4:-0} ${5:-2} ${6:-0} ${7:-1} 2>&1 | grep -E "error" | head -3; true'
