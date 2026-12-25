#!/bin/sh
# Runs the whole analysis in order. Run from the repository root: sh scripts/run_all.sh
# The MCMC steps (02_fit_models.R, cross_validation.R, simulation_study.R) take days. RUN_CORES sets the number of chains run at once (default 4).
set -e
mkdir -p outputs/data outputs/fits outputs/tables outputs/manuscript outputs/figures outputs/logs

# main analysis
Rscript R/01_prepare_data.R
Rscript R/02_fit_models.R
D=outputs/data/analysis_data.rds
for r in hme_hill_t std_hill_t hme_pl_t std_pl_t hme_hill_normal std_hill_normal hme_pl_normal std_pl_normal \
         sens_age_gate_only sens_age_experts_only sens_noninformative; do
  Rscript R/03_stack_chains_bmd.R $r $D
done
Rscript R/03_stack_chains_bmd.R sens_efsa outputs/data/analysis_data_efsa.rds
Rscript R/03_stack_chains_bmd.R sens_gate_dose outputs/data/analysis_data_gate.rds
for f in models/prior_sensitivity/*.txt; do
  Rscript R/03_stack_chains_bmd.R prior_$(basename $f .txt) $D
done
Rscript R/04_summary_tables.R

# checks and sensitivity
Rscript R/checks/prior_predictive_check.R
Rscript R/checks/posterior_predictive_check.R
Rscript R/checks/convergence_checks.R
Rscript R/checks/bmd_checks.R
Rscript R/sensitivity/gate_dose_summary.R

# figures
Rscript R/figures/figure_curve_forms.R
Rscript R/figures/figure_prisma_flow.R
Rscript R/figures/figures_manuscript.R
Rscript R/figures/figures_appendix.R

# 10-fold cross-validation (refits every model on every fold)
for p in hill hillN pl plN; do
  Rscript R/model_comparison/cross_validation.R fit pair=$p
  Rscript R/model_comparison/cross_validation.R score pair=$p
done

# simulation study
SIM_STAGE=all Rscript R/simulation/simulation_study.R run
Rscript R/simulation/simulation_study.R summarise
Rscript R/simulation/simulation_table.R
