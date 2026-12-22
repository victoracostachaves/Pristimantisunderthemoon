Code and data for: Acosta-Chaves VJ, Araya-Yannarella F, Spínola-Parallada RM, Bolaños F, Chaves G. Lunar illumination and habitat structure shape detectability and occupancy in a Neotropical cloud forest frog community (submitted to Evolutionary Ecology).

Single-season occupancy models (unmarked) for Pristimantis cruentus, P. caryophyllaceus, Diasporus diastema and Isthmohyla zeteki at Río Macho Biological Station, Costa Rica (14 quadrats, 11 monthly sessions, Jan 2012–Jan 2013), with lunar illuminance predicted using moonlit (Śmielak 2023).

Structure
project/
├── 01_calculate_lunar_variables.R
├── 02_occupancy_analysis.R
├── data/
│   ├── sites_dates.csv            # input for script 01 (one row per quadrat x survey)
│   └── especies_modelos_RM.xlsx   # input for script 02
└── output/
    ├── lunar_variables/           # written by script 01
    └── occupancy_analysis/        # written by script 02

Run both scripts from the project root (the folder that contains data/), in order:

r
source("01_calculate_lunar_variables.R")
source("02_occupancy_analysis.R")

or Rscript 01_calculate_lunar_variables.R && Rscript 02_occupancy_analysis.R.

Input files

data/sites_dates.csv — columns site, survey, date, start_time, lat, lon (date = YYYY-MM-DD; start_time = HH:MM local time, default 20:00; decimal degrees, longitude negative). site must match the site column of especies_modelos_RM.xlsx; survey is the same index as oc1..ocN. Sessions that were not carried out are left out.

data/especies_modelos_RM.xlsx — one row per species × quadrat: especie, site, detection history oc1..oc11, site covariates dap/dbh, tree_rich, tree_abu, brom_abu, and temp1.., hum1.. (absolute humidity is computed in script 02). If lux1../phase1.. are not in the file, script 02 merges them from output/lunar_variables/lunar_wide.csv.

Outputs
output/lunar_variables/: lunar_long.csv, lunar_wide.csv, lunar_correlation.csv, lunar_illuminance.png.
output/occupancy_analysis/figures/: Figure2_occupancy, Figure3_detection, Figure4_relative_importance (PNG/SVG/PDF).
output/occupancy_analysis/tables/: occupancy_results.xlsx (all sheets), Table1_Top_Models.csv, Relative_Importance.csv, Curve_Data.csv.
Notes
Illuminance is predicted at survey start (20:00), not measured; it ignores cloud cover and canopy. moonlit has no elevation argument: elevation enters only through the extinction coefficient (e = 0.16).
Goodness-of-fit uses a parametric bootstrap (500 simulations, Pearson chi-square). Results are cached in gof_cache.rds; delete it to re-run (p-values vary slightly between runs). A bootstrap p of 0 is reported as < 0.002.
Relative importance (Figure 4) = sum of Akaike weights over all candidate models containing a covariate, scaled to the maximum within each species. The cumulative weight of the ΔAIC ≤ 2 set (CumW in Table 1) is not an importance measure.
uninformative_flag (sheet GOF_All_Top_Models) marks top models that are within ΔAIC ≤ 2 only because they add a parameter to a better model.
Software

R ≥ 4.5; packages unmarked (1.5.1), moonlit, dplyr, tidyr, readr, readxl, ggplot2, patchwork, openxlsx, svglite, stringr. See sheet Session_Info for the exact versions of a run.
