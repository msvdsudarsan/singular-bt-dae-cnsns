#!/usr/bin/env bash
# Reproduces every number, table and figure of the paper. Usage: bash run_all.sh [--with-controls]
# Each step must exit 0. With --with-controls the negative controls are run afterwards and each must exit non-zero.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p ../results ../figs
step() { echo "=== $1  $(date -u +%FT%TZ)"; shift; "$@" 2>&1 | tee "../results/$LOG.log"; }
LOG=check_formulas;  step "generator: first-order Hopf slope"      python check_formulas.py
LOG=proof_checks;    step "proof checks (Melnikov ratio, coefficient B)" python proof_checks.py
LOG=run_smib;        step "stylised generator"                     python run_smib.py
LOG=run_mishra;      step "Mishra model (k0=-4)"                   python run_mishra.py
LOG=run_ieee14;      step "network-calibrated equivalent"        env MODEL=ieee14 python run_mishra.py
LOG=run_modelM;      step "polynomial model (Hopf, loop, periods)" python run_modelM.py
LOG=run_circuit;     step "tunnel-diode circuit"                   python run_circuit.py
LOG=run_robust;      step "robustness cases"                       python run_robust.py
LOG=pullback;        step "pullback conditions C1-C3"              python pullback.py
LOG=worked_example;  step "worked example"                         python worked_example.py
LOG=mk_tables;       step "tables"                                 python mk_tables.py
LOG=make_figures;    step "figures"                                python make_figures.py
if [ "${1:-}" = "--with-controls" ]; then
  for c in "check_formulas.py --control" "proof_checks.py --control" "run_mishra.py --control" "run_smib.py --control" "run_modelM.py --control" "run_circuit.py --control" "run_robust.py --control" "pullback.py --control" "worked_example.py --control"; do
    if python $c >/dev/null 2>&1; then echo "CONTROL NOT REJECTED: $c"; exit 1; else echo "control rejected as required: $c"; fi
  done
fi
echo "ALL STEPS PASSED"
