# Scripts added during the revision (Earth Systems and Environment)

These scripts complement the notebooks in the root folder (`Diagnostics_plumes_India.ipynb`, `Validate_CAMS_and_baseline.ipynb`).
Paths at the top of each script (`BASE`) point to the local data folders and must be adapted.

| Script | Purpose |
|---|---|
| `00_regrid_viirs_cams_grid.py` | Re-grids the VIIRS 375 m vegetation-fire detections to the 0.75° CAMS grid (nearest cell, detections outside the domain discarded). Replaces the gridded fire file of the first version, which accumulated out-of-domain fires in the border cells |
| `01_viirs_preprocess.py` | Pre-processes the VIIRS S-NPP 375 m active-fire archive (NASA FIRMS); vegetation fires only (type 0) |
| `02_source_regions.py` | Lagged anomaly correlation between gridded fires and city concentrations (exploratory) |
| `03_plume_sources.py` | Plume arrivals at each city, plume origin, distance and bearing, and VIIRS fires under the plume footprint by state/country |
| `04_fig_viirs_study_area.py` | Fig. 1: study area and VIIRS detections |
| `05_fig_source_regions.py` | Fig. 9 / Fig. S29: source regions of the plumes reaching Delhi and Kolkata |
| `06_fig_method_flowchart.py` | Fig. 2: block diagram of the methodology |
| `07_graphical_abstract.py` | Data-based graphical abstract |
| `08_station_pm25_summary.py` | Table S2: PM2.5 statistics at every CPCB station |
| `09_table_S3_plume_stats.py` | Table S3: plume statistics and source regions |
| `14_plume_day_increase.py` | Increase of pollution on fire-plume days relative to plume-free days of the same month and year, with bootstrap 95% intervals (method of Casallas et al., 2026) |
| `15_fig_plume_day_increase.py` | Fig. 11 / Fig. S31: increase on fire-plume days |
| `16_cams_eval_all_years.py` | Table S5: evaluation of CAMS against the station city means, 2017–2023 and 2023 |
| `17_correlation_summary.py` | Table S6: regional summary of the grid-point fire–pollution correlations |
| `19_leadlag_composites.py` | Fig. 10 / Figs. S25–S26: lead–lag composites of the plume-mean concentration around the arrival (24-h running mean, bootstrap 95% interval over plumes, n per composite; method of Casallas et al., 2026) and pooled test of the timing of the maximum |
| `20_plume_directions.py` | Fig. 8 / Figs. S20–S24: starting sector and origin distance of the same plumes as in script 19 |
| `21_maps_restyled.py` | Figs. 5–7 and SI maps (annual, monthly, seasonal, correlations) redrawn in one style: state borders, smooth filled contours, YlOrRd log scale for fires |
| `18_notebook_fire_figures_regridded.py` | Fire-dependent figures of `Diagnostics_plumes_India.ipynb` (Figs. 4, 6, 7, S7, S13, S16, S17) re-made with the re-gridded fire file |

Typical order: `00` → `01` → `03` → `14` (run for `pm2p5` and `co`; optional second argument = minimum number of fire detections, default 10) → figures and tables.
