# Protocol: NCA dose-proportionality assessment for a drug with saturable elimination

Written 6 December 2026, before the simulation was run. Not registered or time-stamped in a public registry.

## Question
For a drug with target-mediated (saturable) elimination, how often does standard non-compartmental analysis (NCA) with the power model conclude "dose-proportional", and how do the dose range and the length of the sampling window change that conclusion and the NCA estimates of clearance and half-life?

## True model
Two-compartment model with Michaelis-Menten elimination only, using the population estimates of Dirks et al. 2008 (J Clin Pharmacol 48:267-278) for cetuximab: V1 2.83 L, V2 2.43 L, Q 0.103 L/h, Vmax 4.38 mg/h, Km 74 mg/L. Between-subject variability (exponential model): V1 18.6%, V2 56.4%, Q 97.2%, Vmax 15.4%; none on Km. Table II of the paper defines the %CV as sqrt(omega^2), so omega equals the CV. The abstract reports no linear clearance term, so none is used. The paper's residual error is proportional, 14.6% (study A) and 21.2% (study B); assay error is set by design (below) at 10% and 20%, which bracket these. Route: IV bolus, so that the NCA engine validated in the first study applies unchanged (cetuximab is in practice infused; see limitations).

## Design
- Doses (mg): 50, 100, 200, 400, 700, 1000. Dose sets analysed: wide (all six), low (50, 100, 200), clinical-range (400, 700, 1000).
- 12 subjects per dose, parallel groups; 1000 simulated studies per scenario.
- Sampling times (h): 0, 0.5, 1, 2, 4, 8, 24, 48, 72, 96, 168, 240, 336, 504. Windows (last sample used): 168 h, 336 h, 504 h.
- Lognormal assay error, CV 10% and 20%. The same noisy data are analysed for all three windows.
- Seed 2026. Script: cetuximab_nca_dose_proportionality.R.

## True values
True AUC0-inf of each subject is the model AUC integrated to 20000 h plus the drug remaining at that time divided by the linear clearance Vmax/Km (concentrations are then far below Km); with the published between-subject variability some subjects have a terminal half-life of several hundred hours. True clearance is dose / true AUC0-inf. No true half-life is defined (it changes with concentration), so half-life is described, not scored.

## NCA
The NCA engine of the first study: linear-up/log-down trapezoids, terminal slope by highest adjusted R² (at least 3 points, ties within 1e-4 to the most points), AUC0-inf = AUClast + Clast/lambda_z. It was checked against PKNCA in the first study.

## Dose-proportionality analysis
Power model log(AUC0-inf) = a + beta log(dose), ordinary least squares, 90% CI for beta. Proportional if the CI lies within [1 + ln(0.8)/ln(r), 1 + ln(1.25)/ln(r)], r = highest/lowest dose (Smith et al. 2000, Pharm Res 17:1278-1283 [reference to be checked before submission]).

## Outcomes
Primary: percentage of simulated studies concluding dose-proportionality from NCA AUC0-inf (Monte Carlo SE reported), by dose set, window and error. Compared with the same analysis on the true AUC0-inf.
Secondary: bias of beta (NCA minus true); by dose: bias and RMSE of AUC0-inf, median apparent clearance against true clearance, median half-life, median % extrapolated, % profiles with no estimate.

## Limits stated in advance
IV bolus not infusion; one model (published estimates, not re-fitted); no covariates; no below-quantification values; one run and seed; NCA failures are excluded from each study's power-model fit, with failure rates reported.

## Amendment, 6 December 2026 (after the first run, after reading the full paper)
- Run 1 converted the published CVs with sqrt(log(1 + CV^2)), which understates the variability of Q (log-scale SD 0.82 instead of 0.97) and V2. Table II of the paper shows omega = CV. Run 2 uses omega = CV and is the primary analysis; run 1 is reported as a sensitivity analysis. The design is otherwise unchanged.
- The paper reports that adding a parallel linear pathway did not improve the fit, but its data came only from the approved dose (400 mg/m2 then 250 mg/m2 weekly), and phase I data show clearance levelling off at 200 mg/m2 and above. The MM-only model may therefore overstate nonlinearity at the highest doses; this is stated as a limitation.
