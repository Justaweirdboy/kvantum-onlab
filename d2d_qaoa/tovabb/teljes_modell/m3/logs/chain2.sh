#!/bin/bash
cd /c/Users/Laszlo/kvantum-onlab/d2d_qaoa/tovabb/teljes_modell/m3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONIOENCODING=utf-8
PY=/c/Users/Laszlo/kvantum-onlab/.venv/Scripts/python.exe
for spec in "T2_3 c3 1 test" "T2_3 d3 1 test" "T3_3 c3 1 selection" "T3_3 d3 1 selection" "T3_3 c3 1 test" "T3_3 d3 1 test"; do
  set -- $spec
  $PY m3_noisy.py --m1 $1 $2 $3 $4 0 1
done
echo CHAIN2_DONE
