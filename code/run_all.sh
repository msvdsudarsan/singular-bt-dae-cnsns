#!/usr/bin/env bash
# Reproduces every number, table and figure of the paper. Usage: bash run_all.sh [--with-controls]
# Each step must exit 0. With --with-controls the negative controls are run afterwards and each must end with a validation FAIL and exit status 1 (runtime errors do not count).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p ../results ../figs
step() { echo "=== $1  $(date -u +%FT%TZ)"; shift; "$@" 2>&1 | tee "../results/$LOG.log"; }
LOG=check_formulas;  step "generator: first-order tz slope"      python check_formulas.py
LOG=proof_checks;    step "proof checks (Melnikov ratio, coefficient B)" python proof_checks.py
LOG=monotone_ratio; step "monotone Melnikov ratio lemma"        python monotone_ratio_check.py
LOG=lyapunov_check; step "Lyapunov coefficient at the centre"      python lyapunov_check.py
LOG=structure_checks; step "normal-form fold, meaning of B, Corollary 1 structure" python structure_checks.py
LOG=run_smib;        step "stylised generator"                     python run_smib.py
LOG=measured_kqf;    step "stylised generator vs measured Kqf"  python measured_kqf.py
LOG=run_mishra;      step "Mishra model (k0=-4)"                   python run_mishra.py
LOG=run_ieee14;      step "network-calibrated equivalent"        env MODEL=ieee14 python run_mishra.py
LOG=run_modelM;      step "polynomial model (tz, loop, periods)" python run_modelM.py
LOG=run_circuit;     step "tunnel-diode circuit"                   python run_circuit.py
LOG=run_robust;      step "robustness cases"                       python run_robust.py
LOG=pullback;        step "pullback conditions C1-C3"              python pullback.py
LOG=worked_example;  step "worked example"                         python worked_example.py
LOG=time_domain_check; step "time-domain check of the DAE period"   python time_domain_check.py
LOG=mk_tables;       step "tables"                                 python mk_tables.py
LOG=make_figures;    step "figures"                                python make_figures.py
if [ "${1:-}" = "--with-controls" ]; then
  for c in "check_formulas.py --control" "proof_checks.py --control" "monotone_ratio_check.py --control" "lyapunov_check.py --control" "structure_checks.py --control" "run_mishra.py --control" "run_smib.py --control" "measured_kqf.py --control" "run_modelM.py --control" "run_circuit.py --control" "run_robust.py --control" "pullback.py --control" "worked_example.py --control" "time_domain_check.py --control"; do
    out=$(python $c 2>&1) && rc=0 || rc=$?
    last=$(printf '%s\n' "$out" | sed '/^[[:space:]]*$/d' | tail -n 1)
    if [ "$rc" -ne 1 ] || [ "$last" != "FAIL" ] || printf '%s' "$out" | grep -q "Traceback"; then
      echo "CONTROL DID NOT FAIL AS EXPECTED (exit $rc, last line '$last'): $c"; exit 1
    else echo "control rejected as required (validation FAIL, exit 1): $c"; fi
  done
fi
echo "ALL STEPS PASSED"
