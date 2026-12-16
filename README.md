Online Resource 3 (ESM_3.zip) - MATLAB code
Article: Human diffusion and climate forcing in a dengue metapopulation model: threshold dynamics and the early border season in Thailand
Journal: Zeitschrift fuer angewandte Mathematik und Physik (ZAMP)
Authors: Adamu Yusha'u [add co-authors]
Corresponding author: Adamu Yusha'u, Department of Mathematics, Faculty of Science, King Mongkut's University of Technology Thonburi (KMUTT), Bangkok 10140, Thailand. Email: adamu.yusha@kmutt.ac.th

Patch model v3 - seasonal-profile fits (MATLAB)

RUN:  reproduce_results.m   (put all files in one folder and run from there)

It loads the six-patch data, the Laos and Cambodia series and the best-fit
parameters, then prints for each model the negative log-likelihood, AIC and
peak month by patch, saves reproduced_fits.mat, draws
fig_seasonal_profiles_matlab.png and computes R0 for the climate-only fit.

Expected output (checked by running the same code in Octave):
  negLL  H0 -22.23 | H2 -26.20 | Placebo (Cambodia->South) -27.75
  Isolated-patch R0 about 3.8-6.3; system R0 6.33; periodic R0 6.66
One simulation takes ~1 s in MATLAB (4 s in Octave); the R0 step a few minutes.
Set doRefit = true to re-optimise each model from the saved best parameters.

Files
  reproduce_results.m   main script
  profile_nll.m         likelihood of the 2003-2022 average seasonal profile
  fast_sim.m            fast semi-implicit simulator used for fitting
  neighbour_J.m         daily Laos / Cambodia incidence on the model clock
  load_patch_data.m     six-patch data and climate (5 burn-in years)
  entomology.m          temperature/rain-driven mosquito rates (v2)
  default_params.m      fixed parameters
  R0_autonomous.m, R0_periodic.m, gravity_mobility.m, lead_lag.m
  dengue_patch_rhs.m, simulate_model.m   ODE version (for control scenarios)
  best_params.csv       best parameters (log scale) for H0, H2, placebo
  se_log.csv            bootstrap SE of the log observed profile (6 x 12)
  patch_*.csv, laos_monthly_2002_2022.csv, cambodia_monthly_2003_2022.csv

DECISION ANALYSIS (added)
  run_scenarios.m     same budget, different allocation/timing, 3 movement levels
  scenario_core.m     scenario engine (checked in Octave against the Python runs)
  fig_control_scenarios.png, fig_early_warning.png   figures
  early_warning_observed.json   border vs rest timing and predictive value (observed data)
  concentration_test.json, coupling_sensitivity.json, scenarios_*.json   Python results
  sensitivity/        H0 refits with waning fixed at 1 or 2 years and a lower reporting floor

REVISION ANALYSES (added after the first review)
  climate_counterfactuals.m  peak month of each patch when temperature, rainfall
                             or the habitat parameter kbar is changed or exchanged
                             between Central and NE-Laos (Online Resource 1, Table S2).
                             Writes climate_counterfactuals.csv. Under a minute.
                             Checked in Octave: reproduces Table S2 exactly, e.g.
                               fitted        7.21 8.63 7.31 6.83 7.49 7.26
                               swap climate  7.21 8.86 7.31 6.35 7.49 7.26
                               swap kbar     7.21 6.35 7.31 8.86 7.49 7.26
  R0_periodic_vs_Dh.m        autonomous and periodic R0 of the H0 fit for
                             D_h = 0 ... 10 per day (squares in Fig. 2).
                             Writes R0_vs_Dh.csv and fig_R0_vs_Dh_matlab.png.
                             A few minutes per value. Expected:
                               autonomous 6.33 | 6.27 (D_h 0.01) | 5.64 (D_h 1)
                               periodic   6.65 | 6.60 (D_h 0.01) | 5.91 (D_h 1) | 5.70 (D_h 10)
  fig_S1_climatology.m       redraws Fig. S1 of Online Resource 1 (monthly
                             temperature, rainfall and habitat fraction by patch)
                             from the data and the stored r_1/2 of the H0 fit;
                             no refitting. Writes FigS1.eps/.pdf/.png and
                             climatology_S1.csv. Uses climatology_S1.m.
                             Check: r_1/2 = 0.145 mm/day; habitat 0.58-0.99.

FIGURE FILES
  Every script that draws a figure now saves it through save_fig.m:
  a vector PDF (for LaTeX/pdflatex) plus a 600-dpi PNG; fig_S1_climatology.m
  also writes EPS. save_fig uses exportgraphics (MATLAB R2020a+) and falls
  back to print(-dpdf) on older versions.
    reproduce_results.m   -> fig_seasonal_profiles_matlab.pdf/.png
    run_scenarios.m       -> fig_control_scenarios_matlab.pdf/.png
    R0_periodic_vs_Dh.m   -> fig_R0_vs_Dh_matlab.pdf/.png
    fig_S1_climatology.m  -> FigS1.pdf/.eps/.png
