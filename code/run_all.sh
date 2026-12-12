#!/bin/sh
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Anonymous
# Reruns every check on one thread and compares the fresh outputs with the record in ../evidence/.
# Usage (from this folder):  sh run_all.sh            # about 45 seconds, peak about 1 GB
#                            sh run_all.sh --kernel   # adds the kernel check (about 18 minutes)
# Set PYTHON to choose the interpreter (default: python3).
# Fresh outputs are written to replay-output/, which must not exist yet. Nothing is
# overwritten or deleted. The script stops with a non-zero status at the first output
# that is not byte-identical to the record.
set -eu
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
ev=../evidence
out=replay-output
if [ -e "$out" ]; then
  echo "replay-output/ already exists; move it away first"
  exit 2
fi
mkdir "$out"
for s in check_profile check_flux check_far_field check_exponents supplied_check; do
  echo "== $s"
  "$PY" "$s.py" > "$out/$s.out" 2>&1
  tail -n 1 "$out/$s.out"
  if cmp "$ev/$s.out" "$out/$s.out"; then
    echo "   identical to evidence/$s.out"
  else
    echo "   DIFFERS from evidence/$s.out (fresh copy kept in replay-output/$s.out)"
    exit 1
  fi
done
if [ "${1:-}" = "--kernel" ]; then
  echo "== check_kernel"
  "$PY" check_kernel.py > "$out/check_kernel.out" 2>&1
  tail -n 1 "$out/check_kernel.out"
  # The recorded evidence/check_kernel.out was made under the system time command, which
  # appended resource-usage lines after line 62 ("ALL KERNEL CHECKS PASSED"). The script
  # itself prints only lines 1-62, so the fresh output is compared with those lines.
  if head -n 62 "$ev/check_kernel.out" | cmp - "$out/check_kernel.out"; then
    echo "   identical to lines 1-62 of evidence/check_kernel.out"
  else
    echo "   DIFFERS from lines 1-62 of evidence/check_kernel.out (fresh copy kept in replay-output/check_kernel.out)"
    exit 1
  fi
fi
echo "ALL OUTPUTS IDENTICAL TO THE RECORD"
