# Nilpotent singular saddle-node in planar quasilinear DAEs: code, data and results

This repository contains the Python code, numerical data and run logs for the paper

> **Nilpotent singular saddle-node in planar quasilinear differential-algebraic equations: Bogdanov–Takens-type reduction and voltage-collapse oscillations**
> Sri Venkata Durga Sudarsan Madhyannapu, Swetha Lanka, Venkata Subrahmanyam Sajja, Moganti Satya Suresh, Kankipati Subbarao, D. R. Krishna Thippisetti
> Prepared for submission to *Communications in Nonlinear Science and Numerical Simulation*.

Every table and figure of the paper and of its supplementary material can be regenerated from this repository.

**Zenodo DOI of the version used in the paper (v1.2):** [10.5281/zenodo.25386633](https://doi.org/10.5281/zenodo.25386633)

## About the paper

Quasilinear differential-algebraic equations (DAEs) whose leading coefficient vanishes on a curve arise in voltage-collapse models of power systems and in constrained electrical circuits. The paper studies the nilpotent codimension-two singular saddle-node of type II in planar quasilinear DAEs. This degeneration lies outside the known codimension-one classification.

Main results:

- **Reduction (Theorem 1).** Near the point, the desingularised flow reduces to a Bogdanov–Takens-type family in intrinsic coordinates (δ, μ). It has two explicit coefficients A and B, which need derivatives only up to second order.
- **Bifurcation set (Theorem 2).** The trace-zero curve is μ = Bδ + O(δ²) and the singular homoclinic (loop) curve is μ = (5/7)Bδ + o(δ). The Hopf bifurcation on the trace-zero curve is non-degenerate.
- **Which cycles solve the DAE.** For δ > 0 every periodic orbit near the point avoids the singular curve, so it is a true solution of the DAE. For δ < 0 every such orbit meets the singular curve.
- **Finite period in DAE time (Proposition 1).** As the cycles approach the loop, the desingularised period diverges, but the period in DAE time stays finite.
- **Physical parameters (Propositions 2–3, Corollary 1).** For a physical parameter that satisfies the pullback conditions (C1)–(C3), the loop-to-trace-zero ratio is 6/7. A swing-type structure cannot unfold the point; a frequency-sensitive reactive load can.
- **Numerical tests.** Four application models from power systems and circuits, a polynomial model and a worked example agree with these laws. At the smallest tested distances, the slopes, ratios and loop traces differ from their predicted values by at most 0.13 % in the principal models and 0.22 % in the circuit variants.

## What each script reproduces

| Script | Paper item |
|---|---|
| `check_formulas.py`, `proof_checks.py` | Coefficients A and B (Theorem 1) and the Melnikov ratio 5/7 of the loop curve (Theorem 2) |
| `monotone_ratio_check.py` | Monotone ratio of Lemma 2 (Supplement, Section 2) |
| `lyapunov_check.py` | First Lyapunov coefficient: the Hopf bifurcation is non-degenerate (Theorem 2) |
| `structure_checks.py` | Fold onto the classical normal form; equivalence of the truncated reduced equation with the quadratic family of Azamov et al. (J. Dyn. Control Syst. 32 (2026) 37); trace characterisation of B; structural facts behind Corollary 1 |
| `run_modelM.py` | Polynomial model in intrinsic coordinates (Section 5.1; Supplement, Table 1) |
| `run_smib.py` | Stylised generator with frequency-sensitive reactive load (Section 5.2; Table 2 and Figure 1) |
| `measured_kqf.py` | Converts the generator's oscillation window into the load sensitivity K_qf and compares it with the range −3.1 to 6.6 measured on household appliances by Geis-Schroer et al. (IEEE Trans. Ind. Appl. 60 (2024) 9184–9194) (Section 5.2) |
| `run_mishra.py`, `MODEL=ieee14 run_mishra.py`, `run_circuit.py` | Three further models: the published single-machine model, the IEEE 14-bus calibrated equivalent and the tunnel-diode circuit (Section 5.3; Table 3; Supplement, Tables 2–4) |
| `run_robust.py` | Circuit variants with higher-order terms (Supplement, Table 5) |
| `pullback.py` | Pullback conditions (C1)–(C3) by finite differences (Section 5.4; Table 4) |
| `worked_example.py` | Worked example (Section 6; Supplement, Table 6) |
| `time_domain_check.py` | Integrates the worked-example cycles directly in DAE time and compares the period with the desingularised value (Proposition 1) |
| `mk_tables.py`, `make_figures.py` | Table fragments and figures |

The IEEE 14-bus network data used for the calibrated equivalent are in `code/thevenin_ieee14.json`; `code/thevenin14.py` shows how they were derived.

## Folders

- `code/` – Python scripts and model files.
- `results/` – CSV and JSON data, table fragments, logs of each step and the clean-run record `clean_run.log`.
- `figs/` – figures of the paper.

## How to reproduce

Python 3.13 with the packages pinned in `requirements.txt`:

```
pip install -r requirements.txt
cd code
bash run_all.sh                  # all steps, about one hour
bash run_all.sh --with-controls  # also runs the negative controls
```

`run_all.sh` stops at the first failing step and prints `ALL STEPS PASSED` at the end. Each script has a `--control` option that feeds it a deliberately wrong input; with `--with-controls`, each such control must be rejected for the run to pass.

To check that no file has changed, run `sha256sum -c MANIFEST_SHA256.txt` in the repository root.

## Notes on the pullback check

The code evaluates μ̃ = tr(J_e) + Bδ. The paper proves μ̃ = μ + O(|α|²), so μ̃ has the same first derivative as μ at the nilpotent point; it is used as a first-derivative proxy, not as an exact formula for μ away from the point. Derivatives in the operating parameter use one-sided differences on the chosen side of the critical point; derivatives in the second parameter use symmetric differences. Three step sizes with Richardson extrapolation confirm convergence. In file names and column headers, `tz` stands for the trace-zero point.

## How to cite

Please cite the paper and the Zenodo record [10.5281/zenodo.25386633](https://doi.org/10.5281/zenodo.25386633). Citation details are in `CITATION.cff`. Earlier versions are listed on the Zenodo record of version 1.0, [10.5281/zenodo.24729983](https://doi.org/10.5281/zenodo.24729983).

## Authors

Sri Venkata Durga Sudarsan Madhyannapu (corresponding author; ORCID [0009-0001-2126-6428](https://orcid.org/0009-0001-2126-6428)), Swetha Lanka, Venkata Subrahmanyam Sajja, Moganti Satya Suresh, Kankipati Subbarao, D. R. Krishna Thippisetti.

## Licence

MIT (see `LICENSE`).
