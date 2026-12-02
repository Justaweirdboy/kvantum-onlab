#!/bin/bash
# p = 10 es p = 12 korrelacios futasok sorban (a terhelt gep miatt szukitett kor, lasd atlagter_korrelacio.md / elteresek)
cd "$(dirname "$0")"
export PYTHONIOENCODING=utf-8
PY="C:/Users/Laszlo/kvantum-onlab/.venv/Scripts/python.exe"
until grep -q KESZ run_corr_p8.log 2>/dev/null; do sleep 15; done
$PY ak_corr.py --p 10 --keys proj12 E12 > run_corr_p10.log 2>&1
$PY ak_corr.py --p 10 --keys E12 --triples --tol 1e-7 >> run_corr_p10.log 2>&1
until grep -q "exact p=12 D=12" run_exact_p12_r12_32.log 2>/dev/null; do sleep 15; done
$PY ak_corr.py --p 12 --keys E12 proj12 --tol 1e-7 > run_corr_p12.log 2>&1
until grep -q "exact p=10 D=64" run_exact_p6_10_b.log run_exact_p6_10.log 2>/dev/null; do sleep 15; done
$PY ak_corr.py --p 10 --keys E32 E64 >> run_corr_p10.log 2>&1
echo CHAIN_KESZ >> run_corr_p10.log
