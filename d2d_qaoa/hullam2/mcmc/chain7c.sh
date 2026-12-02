#!/bin/bash
cd /c/Users/Laszlo/kvantum-onlab/d2d_qaoa/hullam2/mcmc
export PYTHONIOENCODING=utf-8 MCMC_THREADS=2
PY=/c/Users/Laszlo/kvantum-onlab/.venv/Scripts/python.exe
until grep -q "test 7 7" results/gap_run7.log; do sleep 15; done
powershell -NoProfile -Command "Get-CimInstance Win32_Process | Where-Object { \$_.CommandLine -like '*gap_run.py*' } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
sleep 3
$PY hit_run.py --ps 7 --n 8 > results/hit_run7.log 2>&1
$PY sigma_run.py 7 8 > results/sigma_run7.log 2>&1
echo chain done > results/chain7.done
