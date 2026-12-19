#!/bin/sh
set -eu
ROOT="$(cd "$(dirname "$0")" && pwd)"
MATHLIB_CACHE="${MATHLIB_CACHE:-}"
if [ -n "$MATHLIB_CACHE" ] && [ -d "$MATHLIB_CACHE/packages" ]; then
  LEAN_PATH_VAL=""
  for libdir in "$MATHLIB_CACHE"/packages/*/.lake/build/lib/lean; do
    if [ -d "$libdir" ]; then
      LEAN_PATH_VAL="${LEAN_PATH_VAL:+$LEAN_PATH_VAL:}$libdir"
    fi
  done
  LEAN_PATH="$LEAN_PATH_VAL" lean -DwarningAsError=true "$ROOT/PC1147.lean"
else
  lake env lean -DwarningAsError=true "$ROOT/PC1147.lean"
fi
