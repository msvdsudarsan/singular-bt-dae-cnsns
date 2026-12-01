# Code for the singular Bogdanov-Takens study

Python 3 with NumPy, SciPy, SymPy, Matplotlib.

Run from this folder (a few minutes in total):

    python run_modelM.py        # Tables 2-3, ../results/modelM_*.csv
    python run_smib.py          # Tables 4-5
    python check_formulas.py    # Table 5 and the coefficients A, B, nu_k
    python run_circuit.py       # tunnel-diode circuit (circuit.py, generic.py)
    python run_robust.py        # robustness table (higher-order perturbations)
    python run_mishra.py        # published single-machine model, k = k0 extension
    MODEL=ieee14 python run_mishra.py   # network-calibrated variant
    python make_figures.py      # figures
    python mk_tables.py         # LaTeX table rows

Each check exits with status 1 on failure; with `--control` a deliberately wrong prediction is used and the check must fail.

Optional: re-derive the Thevenin reactance of the IEEE 14-bus system from PYPOWER's case14 data (archived in ../results/ieee14_thevenin.txt, so not needed for the run above):

    pip install pypower
    python thevenin14.py

Controls (each must exit with status 1 and its log ends in FAIL; the ordinary run ends in PASS): `python run_modelM.py --control`, `python run_smib.py --control`, `python check_formulas.py --control`, `python run_mishra.py --control` and `--control-ratio` (also with `MODEL=ieee14`), `python run_circuit.py --control`, `--control-ratio` and `python run_robust.py --control` must exit with status 1.
