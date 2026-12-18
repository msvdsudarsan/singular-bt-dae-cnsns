# Code, data and results: nilpotent singular saddle-node in planar quasilinear DAEs

This repository holds the Python code, numerical data and logs that regenerate every table and figure of the paper "Nilpotent singular saddle-node in planar quasilinear differential-algebraic equations: Bogdanov–Takens-type reduction and voltage-collapse oscillations" by Sri Venkata Durga Sudarsan Madhyannapu, Swetha Lanka, Venkata Subrahmanyam Sajja, Moganti Satya Suresh, Kankipati Subbarao and D. R. Krishna Thippisetti (prepared for submission to Communications in Nonlinear Science and Numerical Simulation).

- `code/` – scripts (Python 3.13 with the packages pinned in `requirements.txt`).
- `results/` – CSV and JSON files, table fragments, step logs and the clean-run record (`clean_run.log`; `results/SHA256SUMS.txt` lists the result files only). `MANIFEST_SHA256.txt` in the repository root lists the SHA-256 hash of every file of the package except itself; check with `sha256sum -c MANIFEST_SHA256.txt`.
- `figs/` – the figures of the paper.

## Reproduce

```
pip install -r requirements.txt
cd code
bash run_all.sh                 # all steps; about one hour
bash run_all.sh --with-controls # also checks that each negative control is rejected
```

`run_all.sh` stops at the first failing step and prints `ALL STEPS PASSED` at the end. Each script has a `--control` option that feeds it a deliberately wrong input. With `--with-controls`, a control counts as rejected only if the script finishes with its own validation line `FAIL` and exit status 1; import errors or other runtime errors make the run stop. In file names and column headers `tz` stands for the trace-zero point of the equilibrium.

| Script | What it produces |
|---|---|
| `check_formulas.py`, `proof_checks.py`, `monotone_ratio_check.py` | symbolic and quadrature checks of the coefficients A, B, of the Melnikov ratio −5/7 and of the monotone ratio of Lemma 2 |
| `lyapunov_check.py` | first Lyapunov coefficient and amplitude drift at the centre of the rescaled system |
| `structure_checks.py` | the fold of the parameter plane onto the classical normal form, the equivalence of the truncated reduced equation with the quadratic family of Azamov et al. (J. Dyn. Control Syst. 32 (2026) 37), the trace characterisation of B, and the structural facts behind Corollary 1 in the application models |
| `run_smib.py`, `run_mishra.py` (`MODEL=ieee14`), `run_circuit.py`, `run_modelM.py` | the four test models |
| `run_robust.py` | robustness over parameter cases |
| `measured_kqf.py` | converts the oscillation window of the stylised generator into the dimensionless sensitivity K_qf and checks it against the range −3.1 to 6.6 measured on household appliances by Geis-Schroer et al. (IEEE Trans. Ind. Appl. 60 (2024) 9184–9194) |
| `pullback.py` | conditions (C1)–(C3) of the pullback to a physical parameter |
| `worked_example.py` | the worked example of the paper |
| `time_domain_check.py` | integrates the worked-example cycles directly in DAE time and compares the period with the desingularised value |
| `mk_tables.py`, `make_figures.py` | table fragments and figures |

The network data of the IEEE 14-bus case used for the calibrated equivalent are in `code/thevenin_ieee14.json`; `code/thevenin14.py` shows how they were derived.

## Citation

See `CITATION.cff`. Version 1.0 of this code is archived on Zenodo (https://doi.org/10.5281/zenodo.24729983); later versions are listed on that record. The version that matches the paper is 1.2, archived on Zenodo with DOI [10.5281/zenodo.25386633](https://doi.org/10.5281/zenodo.25386633).

## Authors

Sri Venkata Durga Sudarsan Madhyannapu (corresponding author; ORCID 0009-0001-2126-6428), Swetha Lanka, Venkata Subrahmanyam Sajja, Moganti Satya Suresh, Kankipati Subbarao, D. R. Krishna Thippisetti.

Licence: MIT.

## Pullback-check interpretation

The code evaluates the trace-based quantity `mu_tilde = tr(J_e) + B*delta`. The manuscript proves `mu_tilde = mu + O(|alpha|^2)`, so it has the same first derivative at the nilpotent point as the intrinsic unfolding coordinate `mu`. It is a first-derivative proxy, not an exact off-critical formula for `mu`. The operating-parameter derivative is estimated with one-sided secants on the chosen side of the critical point; the second-parameter derivative uses symmetric differences. Three step sizes with Richardson extrapolation are used to check convergence.

For the application-model cross-check, the CSV field `nu` stores the independently evaluated coefficient `nu_model = d(f1x)/d(kappa)` at the critical point. Proposition 3 itself defines its nonzero coefficient as `mu_kappa`; the pullback script compares the finite-difference estimate of `d(mu_tilde)/d(kappa)` against `nu_model` as an additional model-level numerical check. These symbols are not interchangeable by definition.
