# Code, data and results: nilpotent singular saddle-node in planar quasilinear DAEs

This repository holds the Python code, numerical data and logs that regenerate every table and figure of the paper "Nilpotent singular saddle-node in planar quasilinear differential-algebraic equations: Bogdanov–Takens unfolding and voltage-collapse oscillations" by Sri Venkata Durga Sudarsan Madhyannapu, Swetha Lanka, Venkata Subrahmanyam Sajja, Moganti Satya Suresh, Kankipati Subbarao and D. R. Krishna Thippisetti (submitted to Communications in Nonlinear Science and Numerical Simulation).

- `code/` – scripts (Python 3.13 with the packages pinned in `requirements.txt`).
- `results/` – CSV and JSON files, table fragments, step logs and the clean-run record (`clean_run.log`, `SHA256SUMS.txt`).
- `figs/` – the figures of the paper.

## Reproduce

```
pip install -r requirements.txt
cd code
bash run_all.sh                 # all steps; about one hour
bash run_all.sh --with-controls # also checks that each negative control is rejected
```

`run_all.sh` stops at the first failing step and prints `ALL STEPS PASSED` at the end. Each script has a `--control` option that feeds it a deliberately wrong input; the check must then fail.

| Script | What it produces |
|---|---|
| `check_formulas.py`, `proof_checks.py` | symbolic and quadrature checks of the coefficients A, B and of the Melnikov ratio −5/7 |
| `run_smib.py`, `run_mishra.py` (`MODEL=ieee14`), `run_circuit.py`, `run_modelM.py` | the four test models |
| `run_robust.py` | robustness over parameter cases |
| `pullback.py` | conditions (C1)–(C3) of the pullback to a physical parameter |
| `worked_example.py` | the worked example of the paper |
| `mk_tables.py`, `make_figures.py` | table fragments and figures |

The network data of the IEEE 14-bus case used for the calibrated equivalent are in `code/thevenin_ieee14.json`; `code/thevenin14.py` shows how they were derived.

## Citation

See `CITATION.cff`. The version-specific DOI will be added here after the first CNSNS release is archived in Zenodo.

## Authors

Sri Venkata Durga Sudarsan Madhyannapu (corresponding author; ORCID 0009-0001-2126-6428), Swetha Lanka, Venkata Subrahmanyam Sajja, Moganti Satya Suresh, Kankipati Subbarao, D. R. Krishna Thippisetti.

Licence: MIT.

## Pullback-check interpretation

The code evaluates the trace-based quantity `mu_tilde = tr(J_e) + B*delta`. The manuscript proves `mu_tilde = mu + O(|alpha|^2)`, so it has the same first derivative at the nilpotent point as the intrinsic unfolding coordinate `mu`. It is a first-derivative proxy, not an exact off-critical formula for `mu`. The operating-parameter derivative is estimated with one-sided secants on the chosen side of the critical point; the second-parameter derivative uses symmetric differences. Both step sizes are halved to check convergence.

For the application-model cross-check, the CSV field `nu` stores the independently evaluated coefficient `nu_model = d(f1x)/d(kappa)` at the critical point. Proposition 3 itself defines its nonzero coefficient as `mu_kappa`; the pullback script compares the finite-difference estimate of `d(mu_tilde)/d(kappa)` against `nu_model` as an additional model-level numerical check. These symbols are not interchangeable by definition.
