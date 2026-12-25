# Hierarchical and Robust Bayesian Meta-Models for Estimating Cadmium Dose-Response Curves

Code and data of the paper. The models describe the dose–response relationship between urinary cadmium (UCd) and
urinary β2-microglobulin (β2MG): a single curve (Standard) or two curves with an age gate (HME), a piecewise-linear (PL)
or a Hill curve, and a Student's t or a normal likelihood. The benchmark dose (BMD) is computed from the fitted models.

## Folders

| Folder | Content |
|---|---|
| `data/` | Analysis data, 197 exposure groups from 42 studies (`data/README.md`) |
| `models/main/` | JAGS models of the main analysis (Student's t): Standard-PL, Standard-Hill, HME-PL, HME-Hill |
| `models/normal/` | The same four models with the normal likelihood |
| `models/sensitivity/` | Models of the sensitivity analyses (Appendix F, Table F1) |
| `models/prior_sensitivity/` | Prior sensitivity analysis, one prior changed at a time (Appendix F, Table F3) |
| `R/` | Analysis scripts. The four numbered scripts and `functions.R` are the main analysis. |
| `R/model_comparison/` | 10-fold cross-validation leaving out whole studies |
| `R/checks/` | Prior predictive check, posterior predictive check, convergence, BMD |
| `R/sensitivity/` | Gate that depends on age and dose |
| `R/simulation/` | Simulation study |
| `R/figures/` | Figures of the paper and of the appendices |
| `scripts/run_all.sh` | Order of the whole analysis |

## Requirements

R 4.5.2, JAGS 5.0.0, and the R packages rjags 5.3, loo 2.10.1, posterior 1.7.0 and matrixStats 1.5.0.

## Running the analysis

Run the scripts from the top folder of the repository, for example `Rscript R/01_prepare_data.R`.
`scripts/run_all.sh` gives the whole order. The results are written to `outputs/`.

One fit has four chains, a burn-in of 1,400,000 iterations and 10,000 saved draws per chain (thinning 60), with fixed
random seeds. `RUN_CORES` sets the number of chains run at the same time (default 4).
`Rscript R/02_fit_models.R only=hme_hill_t` fits one model. The fits, the cross-validation and the simulation study
take several days on a desktop computer.

## Scripts and results of the paper

| Script | Result |
|---|---|
| `R/01_prepare_data.R` | Data for JAGS (Section 4), pooled standard deviations θ and σ_w |
| `R/02_fit_models.R` | Chains of all models |
| `R/03_stack_chains_bmd.R` | Stacking of the chains, posterior summaries (Tables 4, 5), PSIS-LOO and WAIC (Table 6), BMD and BMDL (Tables 7, F1, F2, F3) |
| `R/04_summary_tables.R` | Convergence (Tables 2, 3, Appendix D), Tables 4–7, D1, D2, F2, allocation of the groups |
| `R/model_comparison/cross_validation.R` | 10-fold cross-validation (Table 6) |
| `R/checks/prior_predictive_check.R` | Prior predictive check (Appendix A, Figure A1) |
| `R/checks/posterior_predictive_check.R` | Posterior predictive check (Section 5.3) |
| `R/checks/convergence_checks.R` | Table D3, effective sample size and Monte Carlo standard error of the BMD (Section 5.1) |
| `R/checks/bmd_checks.R` | Difference of the BMD5 between the age groups (Section 5.4) |
| `R/sensitivity/gate_dose_summary.R` | Gate that depends on age and dose (Appendix F) |
| `R/simulation/simulation_study.R` | Simulation study (Section 5.5, Table 8) |
| `R/simulation/simulation_table.R` | Tables H1 and H2 |
| `R/figures/figure_curve_forms.R` | Figure 1 |
| `R/figures/figure_prisma_flow.R` | Figure 2 |
| `R/figures/figures_manuscript.R` | Figures 3–7 and G1 |
| `R/figures/figures_appendix.R` | Tables B1 and B2, Figures D1, D2 and E1 |

## Names of the fits

| Name | Model |
|---|---|
| `hme_hill_t`, `hme_pl_t`, `std_hill_t`, `std_pl_t` | HME or Standard, Hill or PL, Student's t, 197 groups |
| `hme_hill_normal`, `hme_pl_normal`, `std_hill_normal`, `std_pl_normal` | The same four models with the normal likelihood |
| `sens_efsa` | HME-Hill, Student's t, EFSA (2009) data only (137 groups) |
| `sens_age_gate_only` | Age effect in the gate only |
| `sens_age_experts_only` | Age effect in the curves only |
| `sens_gate_dose` | Gate that depends on age and dose |
| `sens_noninformative` | Noninformative priors |
| `prior_*` | Prior sensitivity analysis (`models/prior_sensitivity/`) |
