#!/bin/bash
# bash run_all.sh [reference|formal|strength]  (no argument: all). Logs: ../results. Needs python with numpy.
cd "$(dirname "$0")"; mkdir -p formal ../results; PY=${PYTHON:-python3}; O=../results; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
[ -x drv ] || bash build.sh || exit 1
W="${*:-reference formal strength}"
if [[ $W == *reference* ]]; then
  ./drv props30.txt cases_static.txt; ./drv props30r.txt cases_rate.txt
  for c in $(awk '{print $1}' cases_static.txt); do $PY reference.py props30.txt cases_static.txt $c > r_$c.log 2>&1 & done
  for c in $(awk '{print $1}' cases_rate.txt); do $PY ref_rate.py props30r.txt cases_rate.txt $c 3 > r_$c.log 2>&1 & done
  wait; for c in $(awk '{print $1}' cases_static.txt cases_rate.txt); do tail -n 1 r_$c.log; done > $O/reference.log
fi
if [[ $W == *formal* ]]; then
  T="invar rot normal isoC isoS isoE conv diss elastic"
  for t in $T; do $PY formal.py $t > formal/$t.log 2>&1 & done; wait
  for t in $T; do echo "== $t"; cat formal/$t.log; done > $O/formal.log
fi
if [[ $W == *strength* ]]; then
  $PY strength.py prep
  for f in 20 28 30 38 48 58; do ./pt formal/n${f}_0.txt formal/c_str$f.txt & done; ./pt formal/n30_1.txt formal/c_rate.txt & ./pt formal/p30_0.txt formal/c_gf.txt & wait
  $PY strength.py eval > $O/strength.log 2>&1
fi
