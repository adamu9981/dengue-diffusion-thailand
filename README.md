# dengue-diffusion-thailand

MATLAB and Python code and data for the article

> **Human diffusion and climate forcing in a dengue metapopulation model: threshold dynamics and the early border season in Thailand**
> Adamu Yusha'u, Usa Wannasingha Humphries and Angkool Wangwongchai
> Submitted to *Zeitschrift für angewandte Mathematik und Physik (ZAMP)*

Corresponding authors: Adamu Yusha'u (adamu.yusha@kmutt.ac.th) and Usa Wannasingha Humphries (usa.wan@kmutt.ac.th), Department of Mathematics, Faculty of Science, King Mongkut's University of Technology Thonburi (KMUTT), Bangkok 10140, Thailand.

This repository is also provided as Online Resource 3 (ESM_3.zip) of the article.

---

## What the code does

The model is a climate-driven dengue metapopulation model for six regions (patches) of Thailand. Humans move between patches through a graph-Laplacian diffusion operator with gravity weights; mosquitoes have an aquatic stage and temperature- and rainfall-dependent rates; immunity wanes; and infection can be imported from Laos and Cambodia. The code:

- fits the model to the 2003–2022 average seasonal profile of reported cases in each patch;
- compares the local-transmission model (H0) with human diffusion (H1), cross-border importation (H2) and placebo importation;
- computes the autonomous and periodic basic reproduction numbers and how they depend on human diffusion;
- runs the climate counterfactuals that identify what sets the timing of each patch's season;
- compares vector-control strategies under a fixed budget, with trigger thresholds and burden weights taken from 2003–2012 and evaluated out of sample on 2013–2022.

## Requirements

- MATLAB R2020a or later (base MATLAB only; no toolboxes needed).
- Older MATLAB versions work, but figures are then saved with `print` instead of `exportgraphics`.
- Optional, for the Python scripts: Python 3 with numpy, pandas, scipy and numba.

## Quick start

1. Download the repository (or unzip ESM_3.zip).
2. Open MATLAB in the folder that holds the code and data (`ESM_3/Patch_model_v3_revise` in the repository); keep its files together.
3. Run:

```matlab
reproduce_results
```

No refitting is needed: every script starts from the stored best-fit parameters in `best_params.csv`. Set `doRefit = true` in `reproduce_results.m` to re-optimise each model.

## Scripts and expected output

| Script | What it produces | Run time | Expected result |
|---|---|---|---|
| `reproduce_results.m` | Model fits, AIC, peak months, R0; `reproduced_fits.mat`; seasonal-profile figure | ~1 s per simulation; R0 step a few minutes | −log L: H0 ≈ −22.2, H2 −26.20, placebo (Cambodia→South) −27.75; system R0 6.33; periodic R0 6.66 |
| `run_scenarios.m` | Vector-control scenarios under a fixed budget at three movement levels (Fig. 4); `control_scenarios.csv` | a few minutes | % reported cases averted in 2013–2022 at D_h = 0 / 0.001 / 0.01: burden-weighted 12.99 / 14.27 / 22.70; border trigger 9.55 / 8.85 / 11.42 |
| `climate_counterfactuals.m` | Peak month of each patch when temperature, rainfall or the habitat parameter k̄ is changed or exchanged (Table S2); `climate_counterfactuals.csv` | under a minute | fitted 7.21 8.63 7.31 6.83 7.49 7.26; climate exchanged 7.21 8.86 7.31 6.35 7.49 7.26; k̄ exchanged 7.21 6.35 7.31 8.86 7.49 7.26 |
| `R0_periodic_vs_Dh.m` | Autonomous and periodic R0 for D_h = 0 … 10 per day (Fig. 2); `R0_vs_Dh.csv` | a few minutes per value | autonomous 6.33 / 6.27 / 5.64 and periodic 6.65 / 6.60 / 5.91 at D_h = 0 / 0.01 / 1 |
| `fig_S1_climatology.m` | Monthly temperature, rainfall and habitat fraction by patch (Fig. S1); `climatology_S1.csv` | seconds | r₁/₂ = 0.145 mm/day; habitat fraction 0.58–0.99 |

## Figures

Every script that draws a figure saves it through `save_fig.m` as a vector PDF (ready for LaTeX) and a 600-dpi PNG; the scripts for Fig. 2, Fig. 4 and Fig. S1 also write EPS.

| Script | Figure files |
|---|---|
| `reproduce_results.m` | `fig_seasonal_profiles_matlab.pdf` / `.png` |
| `run_scenarios.m` | `Fig4.pdf` / `.eps` / `.png` (Fig. 4 of the article) |
| `R0_periodic_vs_Dh.m` | `Fig2.pdf` / `.eps` / `.png` (Fig. 2 of the article) |
| `fig_S1_climatology.m` | `FigS1.pdf` / `.eps` / `.png` |

To save any other figure: `save_fig(gcf, 'MyFigure')` (PDF and PNG) or `save_fig(gcf, 'MyFigure', {'pdf'})` (PDF only).

## Files

### Main functions

| File | Purpose |
|---|---|
| `profile_nll.m` | Likelihood of the 2003–2022 average seasonal profile |
| `fast_sim.m` | Fast semi-implicit simulator used for fitting and scenarios |
| `entomology.m` | Temperature- and rainfall-driven mosquito rates |
| `default_params.m` | Fixed parameters |
| `load_patch_data.m` | Six-patch data and climate (5 burn-in years) |
| `neighbour_J.m` | Daily Laos and Cambodia incidence on the model clock |
| `gravity_mobility.m` | Gravity-weighted movement matrix |
| `R0_autonomous.m`, `R0_periodic.m` | Basic reproduction numbers (mean climate and periodic) |
| `scenario_core.m` | Engine for the control scenarios |
| `climatology_S1.m` | Monthly climatology used in Fig. S1 |
| `save_fig.m` | Saves figures as PDF / PNG / EPS |
| `dengue_patch_rhs.m`, `simulate_model.m` | Full ODE version of the model |
| `lead_lag.m` | Border-versus-rest timing analysis |

### Python scripts

Run from any folder, e.g. `python earlywarn.py`; each script finds `model_core.py` and the data in its own folder.

| File | Purpose |
|---|---|
| `model_core.py` | Python version of the model and the fast simulator (numba), shared by the scripts below |
| `earlywarn.py` | Season timing of the border patch against the rest of Thailand (Fig. 3); `early_warning_observed.json` |
| `scenarios2.py` | Control scenarios (same rules as `scenario_core.m`); `python scenarios2.py "" H0 0.05 120 0.001` for D_h = 0.001 |
| `concentrate.py`, `coupling_sens.py` | Concentration and coupling checks of the control results |
| `sensitivity/sens.py` | Refits with fixed immunity waning (`w1`, `w2`, `w3`) or a 0.1% reporting floor (`r0.001`); optional warm starts, e.g. `python sensitivity/sens.py w2 sensitivity/sens_w3_theta.npy` |

### Data and stored results

| File | Content |
|---|---|
| `patch_monthly_2003_2022.csv` | Monthly reported cases, temperature (°C) and rainfall (mm/day) for the six patches |
| `patch_info.csv`, `patch_distance_km.csv` | Patch names, health regions, populations and distances |
| `laos_monthly_2002_2022.csv`, `cambodia_monthly_2003_2022.csv` | National monthly dengue series from OpenDengue |
| `patch_monthly_cases_1982_2018_garcia.csv` | Monthly reported cases for the six patches, 1982–2018, used in the timing analysis |
| `best_params.csv` | Best-fit parameters (log scale) for H0, H2 and the placebo model |
| `se_log.csv` | Bootstrap standard errors of the log observed profile (6 × 12) |
| `*.json`, `sensitivity/` | Stored results of the scenario, early-warning and sensitivity analyses |

## Patches

| Patch | Health regions |
|---|---|
| North | 1, 2 |
| Central | 3, 4, 5, 13 |
| NE interior | 7, 9 |
| NE–Laos border | 8, 10 |
| East–Cambodia border | 6 |
| South | 11, 12 |

## Data sources

- Monthly dengue cases in Thailand, 2003–2022: Suttirat et al. (2026), *PLoS Negl. Trop. Dis.* 20(7): e0014590, aggregated to health regions.
- Monthly dengue cases in Thailand, 1982–2018: García-Carreras et al. (2022), *PLoS Biol.* 20: e3001160.
- Laos and Cambodia: OpenDengue, Clarke et al. (2024), *Sci. Data* 11: 296.
- Temperature and rainfall: TerraClimate, Abatzoglou et al. (2018), *Sci. Data* 5: 170191.

## Citation

If you use this code, please cite the article (details to be added on publication) and this repository:

```
Yusha'u, A., Humphries, U. W. and Wangwongchai, A. (2026). dengue-diffusion-thailand: MATLAB and Python
code for "Human diffusion and climate forcing in a dengue metapopulation model".
https://github.com/adamu9981/dengue-diffusion-thailand
```


