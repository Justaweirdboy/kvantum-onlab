PY=/c/Users/Laszlo/kvantum-onlab/.venv/Scripts/python.exe
cd /c/Users/Laszlo/kvantum-onlab/d2d_qaoa/hullam2/nehezseg
$PY nz_gap_run.py > gap.log 2>&1
$PY nz_sweep.py all > sweep.log 2>&1
