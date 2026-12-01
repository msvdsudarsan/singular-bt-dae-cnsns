#!/bin/sh
set -e
python run_modelM.py
python run_smib.py
python check_formulas.py
python run_circuit.py
python run_robust.py
python run_mishra.py
MODEL=ieee14 python run_mishra.py
python make_figures.py
python mk_tables.py
# optional: re-derive the IEEE 14-bus Thevenin data (needs `pip install pypower`);
# the archived result is ../results/ieee14_thevenin.txt
# python thevenin14.py
