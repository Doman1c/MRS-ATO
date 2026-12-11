#!/usr/bin/env bash
set -euo pipefail
control=${1:?CONTROL path required}
output=${2:?output prefix required}
binary=${LCMODEL_BINARY:-$HOME/.lcmodel/bin/lcmodel}
expected=2f0f7ca0c28c6eea154ab2932ea0b71835f9d5aa9ca0bac39aa866af6c674436
printf '%s  %s\n' "$expected" "$binary" | sha256sum --check --status
test ! -e "$output.table"
# The native template uses UTF-8 ASCII fields; strip Windows CR if present.
tr -d '\r' < "$control" | "$binary"
test -s "$output.table"
test -s "$output.coord"
! grep -qi 'FATAL ERROR' "$output.table"
