# NCA dose-proportionality assessment for an antibody with saturable elimination (cetuximab model)

Simulation study in R. It asks whether non-compartmental analysis (NCA) with the power model reaches the same dose-proportionality conclusion as the true exposures for a drug with Michaelis-Menten elimination, and how the dose range and the length of the sampling window change that conclusion.

**All data are simulated.** The model is the published two-compartment, Michaelis-Menten population model of cetuximab (Dirks NL, Nolting A, Kovar A, Meibohm B. J Clin Pharmacol 2008;48:267-278, doi:10.1177/0091270007313393). It was not re-fitted.

## Design (see PROTOCOL.md)
- 1000 simulated parallel-group studies per scenario, 12 subjects at each of six IV bolus doses (50, 100, 200, 400, 700, 1000 mg).
- Last sample at 7, 14 or 21 days; lognormal assay error with CV 10% or 20%.
- NCA: linear-up/log-down trapezoids, terminal slope by highest adjusted R2, AUC0-inf = AUClast + Clast/lambda_z (the engine validated against PKNCA in the first study, https://doi.org/10.5281/zenodo.24864719).
- Power model log(AUC0-inf) on log(dose); proportionality declared if the 90% CI of the slope lies within the Smith et al. (2000) region.

## Files
- `cetuximab_nca_dose_proportionality.R`: the whole simulation. Set `run <- 2` (primary) or `run <- 1` (sensitivity) near the top; seed 2026. Needs R, rxode2 and tidyverse.
- `PROTOCOL.md`: written 6 December 2026 before the first run, with one dated amendment (below). Not registered in a public registry.
- The result tables and session information are in the repository root: cetuximab_beta_summary_run*.csv, cetuximab_by_dose_run*.csv and sessionInfo_cetuximab_run*.txt.
- `figure1_cetuximab_nca.png`: Figure 1 of the manuscript.

## Two runs
Run 1 converted the published between-subject CVs with sqrt(log(1 + CV^2)), which understates the variability of Q and V2. After reading the full paper (Table II footnote: %CV = sqrt(omega^2) x 100), run 2 uses a standard deviation equal to the CV. Run 2 is the primary analysis; run 1 gave very similar results.

## Limitations
IV bolus instead of infusion; published estimates, not re-fitted; no covariates; Michaelis-Menten elimination only (the paper's data came from the approved dose, and phase I data suggest a parallel linear pathway at high doses); one seed per run.

## Citation
See `CITATION.cff`. Licence: MIT.
