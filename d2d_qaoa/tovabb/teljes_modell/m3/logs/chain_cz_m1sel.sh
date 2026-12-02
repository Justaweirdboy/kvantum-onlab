#!/bin/bash
cd /c/Users/Laszlo/kvantum-onlab/d2d_qaoa/tovabb/teljes_modell/m3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONIOENCODING=utf-8
PY=/c/Users/Laszlo/kvantum-onlab/.venv/Scripts/python.exe
until grep -q "o3pen L4 eval kesz" logs/run_m3.log; do sleep 10; done
$PY m3_noisy.py --cz T2_3:c3,d3 T3_3:c3,d3 L4:c3,o3km,o3pen T1_3:c3,d3 T2_4:c3,d3 L5:c3 L6:c3
for spec in "T2_3 c3 1" "T2_3 d3 1" "T2_3 c3 2" "T2_3 d3 2" "T3_3 c3 1" "T3_3 d3 1" "L4 c3 1" "L4 o3km 1" "L4 o3pen 1" "L4 c3 2" "L4 o3km 2" "L4 o3pen 2"; do
  set -- $spec
  $PY m3_noisy.py --m1 $1 $2 $3 selection 0 1
done
echo CHAIN_DONE
