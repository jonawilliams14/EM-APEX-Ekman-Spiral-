# EMAPEX Workflow

Python baseline for full-record plots and candidate wind-event analysis of every float in the local archive. The processing and bootstrap modules began with the user's earlier `emapex_python` workflow. `run.py` reuses its `process()` function for the same QC and reference calculations.

The workflow reads 13 processed EM-APEX NetCDF files, averages paired `u1/u2` and `v1/v2`, applies the existing 0.15 m/s paired half-difference screen, and plots QC velocity through the upper 200 m. The plotted period is the first through last reported profile for each float. Profiles within each UTC hour are averaged for the plotted time-depth velocity grid; empty hours stay missing. The gridded values and profiles-per-hour counts are saved as NetCDF in `output/hourly_velocity/`. Native profile times remain the basis of the event analysis. The workflow also plots six apparent launch-pair tracks. `cohorts.py` records the six pairs inferred from initial times and positions; `xr_7782b` is analyzed individually because it has no clear companion in the archive. Verify launch grouping against deployment metadata before physical pair comparisons.

The default wind input is the existing `matlab/output/emapex_era5_wind_matched.csv`. Its `windU` and `windV` are **nearest hourly ERA5 values sampled at profile times and monthly median float positions**. The resulting line is not a continuous hourly wind record. To plot a complete hourly series later, supply a CSV with `floatId,timeUTC,windU10m,windV10m` and one row per hour using `--wind-csv`. Keep the source coordinates and wind product documented with that file. This workflow does not transmit float coordinates.

Install the dependencies in a Python environment, then run:

```text
python EMAPEX_Workflow/run.py --raw-dir "C:\path\to\processed\NetCDF" --wind-csv matlab/output/emapex_era5_wind_matched.csv --output-dir EMAPEX_Workflow/output
```

Run the inherited first-pass event analysis and temporal-cluster bootstrap on all 13 floats before plotting to generate the exploratory summary panels at the bottom of each figure:

```text
python EMAPEX_Workflow/bootstrap_selected.py --raw-dir "C:\path\to\processed\NetCDF" --wind-match matlab/output/emapex_era5_wind_matched.csv --output-dir EMAPEX_Workflow/output/bootstrap
```

To create one depth-resolved wind-relative diagnostic image for every candidate event, run:

```text
python EMAPEX_Workflow/plot_candidate_events.py
```

The numbered PNGs and `index.csv` are saved in `output/Candidate Events/`. Each image shows along-stress and right-of-stress velocity differences relative to 100 m for every selected profile, event-median profiles, a depth-colored hodograph, and valid-depth coverage. The fixed ±0.5 m/s color range makes the event panels comparable; check the individual-profile curves for values outside that range.

To add a second PNG per event showing exploratory 10–100 m wind-relative transport per unit width, run:

```text
python EMAPEX_Workflow/plot_candidate_transport.py
```

The `*_transport.png` files and `transport_index.csv` are saved beside the first event images. The script integrates the event-mean along-stress and right-of-stress velocity differences relative to 100 m. It requires two valid profiles at every depth bin in the interval and does not fill gaps. The result is a partial-depth volume transport in m²/s, not the full Ekman transport; see `Candidate Events/TRANSPORT_README.md` for interpretation.

For a four-panel figure per event with mean velocity, both pair tracks and the circled event location, the median hodograph, and the integrated mean vector, run:

```text
python EMAPEX_Workflow/plot_candidate_consolidated.py
```

These numbered figures and their location/transport `index.csv` go to `output/Candidate Events2/`. The unpaired `xr_7782b` shows its own track only.

A transport of 1–10 m²/s means 1–10 cubic meters of water per second crossing each meter of horizontal width over the stated depth interval.

Create a textbook reference figure with the same approximate 10 m wind magnitude as the candidate-event median:

```text
python EMAPEX_Workflow/plot_idealized_ekman.py
```

This writes `output/Candidate Events2/000_idealized_ekman_spiral.png` and `IDEALIZED_README.md`. It shows both the true ideal spiral and the effect of using the workflow's 100 m velocity reference and 10–100 m transport integral.

The event command writes `output/bootstrap/all_candidate_events.csv` and `event_inventory.csv`, plus bootstrap profiles for each float and each pair. Within each pair, overlapping float events form one temporal cluster; this avoids counting the same storm twice as independent evidence. The plot command writes one full-record wind/velocity figure per float, six paired-track maps, an all-event timeline, and `track_summary.csv`. Its bottom panels show event-cluster mean along-wind and right-of-wind velocity differences relative to 100 m, with pointwise 95% cluster-bootstrap intervals. Pair-level profiles are in `output/bootstrap/pairs/<pair>/results/`. This is an exploratory estimate of a possible wind-driven contribution, **not an isolated Ekman current**: geostrophic shear, near-inertial waves, tides, and wave effects remain in the velocity differences. The 700–900 m reference is calculated by the inherited `process()` function but deliberately not applied to the plotted velocity because many profiles lack valid observations there.

The current run matched 6,399 profiles and identified 121 first-pass float events. Across the 13 hourly velocity files, 6,249 UTC hours contain at least one observed profile and 35,353 hours are blank. These are sampling counts, not independent-event counts. The pair event and cluster counts are recorded in `event_inventory.csv` and summarized in `Ekman_Spiral_Theoretical_Background_and_Hypothesis.md`.

The inherited `bootstrap_events.py` resamples overlapping-time event clusters, not individual profiles. The first-pass event definition uses 24-hour stress at least 0.1 N/m², valid 10 and 50 m velocity differences relative to 100 m, distance from the actual float profile to the **requested monthly wind coordinate** no more than 100 km, at least three profiles, and no gap over 36 hours. These thresholds are provisional. The field `windPointDistanceKm` measures this request-coordinate distance, not distance to the ERA5 cell center; the original match did not save the cell coordinates returned by Open-Meteo. The figures are descriptive until the wind match, near-inertial separation, geostrophic shear estimate, and event definition are revised. `match_wind.py` is included for code continuity but has **not** been run here; it sends float-derived coordinates and date ranges to Open-Meteo. The local `output/wind_location_monthly_audit.csv` and `output/candidate_event_wind_location_audit.csv` list the requested coordinates and observed separations.
