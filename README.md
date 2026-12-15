# EM-APEX Ekman Spiral Exploration

This repository documents an exploratory test of whether wind-relative, depth-resolved velocity profiles from EM-APEX floats contain Ekman-like structure in the Kuroshio–Oyashio region. It includes the Python workflow, 13 full-record wind and velocity figures, 121 four-panel candidate-event figures, one idealized Ekman reference figure, and compact event and bootstrap tables.

**The candidate figures are screening tools, not detections of isolated Ekman flow.** Geostrophic shear, near-inertial motion, waves, and wind-location uncertainty remain in the current analysis.

## Start here

- [Python workflow and run instructions](EMAPEX_Workflow/README.md)
- [Full-record wind and velocity figures](output/wind_velocity_full_records/)
- [Consolidated candidate-event gallery](output/Candidate%20Events2/) — numbered 001–121, with 000 as the idealized reference
- [Candidate-event index and transport values](output/Candidate%20Events2/index.csv)
- [Appendix-ready tables for the 39 positive-along, positive-right vectors](Ekman_Candidate_Appendix_Tables.md)
- [Theory and working hypothesis](Ekman_Spiral_Theoretical_Background_and_Hypothesis.md)

The workflow uses 13 float files arranged into six apparent launch pairs and one unpaired float. It identifies 121 first-pass wind events. Each consolidated event figure shows the event-mean wind-relative velocity profile, the float-pair tracks with the event location circled, the event-median hodograph, and a 10–100 m integrated mean transport vector. The transport is in m² s⁻¹, meaning volume flow per unit horizontal width, and is referenced to velocity at 100 m.

## Run the Python code

Install Python 3.10+ and the [requirements](EMAPEX_Workflow/requirements.txt), then follow the [workflow instructions](EMAPEX_Workflow/README.md). The processed xr_*.nc source files are needed to regenerate the analysis; they are not stored in this repository. The included matched-wind table supports reproduction of the current wind comparison, but its float-month location matching should be treated as provisional.

## Appendix B: Data, code, and figures

The following statement can be used in Appendix B of the term paper:

> The Python analysis code, matched-wind and audit tables, full-record figures, and candidate-event figures are available in the [EM-APEX Ekman Spiral Exploration repository](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-). The [analysis data tables](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-/tree/main/data) include the ERA5 wind values matched to float profiles and wind-location audits. The [13 full-record wind and velocity figures](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-/tree/main/output/wind_velocity_full_records) and [121 consolidated event figures](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-/tree/main/output/Candidate%20Events2) are available in the output folders. The processed EM-APEX NetCDF input files are provided by the [University of Washington source archive](https://digital.lib.washington.edu/researchworks/items/ea7e33f3-bbfd-47bf-968c-15c2598dbebe) and are not duplicated in this repository.

For navigation:

| Material | Link |
|---|---|
| Python source and methods | [EMAPEX_Workflow](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-/tree/main/EMAPEX_Workflow) |
| Included analysis data tables | [data](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-/tree/main/data) |
| Full-record wind and velocity figures | [wind_velocity_full_records](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-/tree/main/output/wind_velocity_full_records) |
| Consolidated candidate events and ideal reference | [Candidate Events2](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-/tree/main/output/Candidate%20Events2) |
| Float and pair bootstrap summaries | [bootstrap](https://github.com/jonawilliams14/EM-APEX-Ekman-Spiral-/tree/main/output/bootstrap) |
| Original processed EM-APEX inputs | [University of Washington archive](https://digital.lib.washington.edu/researchworks/items/ea7e33f3-bbfd-47bf-968c-15c2598dbebe) |

## Provenance and limits

The float velocities come from the processed University of Washington EM-APEX archive. The wind values are ERA5 10 m reanalysis estimates retrieved through the [Open-Meteo Historical Weather API](https://open-meteo.com/en/docs/historical-weather-api), not measurements made at the floats. The first-pass matching requests wind near each float's monthly median position; the returned model-cell coordinates were not saved. See the [data notes](data/README.md) and [workflow README](EMAPEX_Workflow/README.md) for the QC, event, bootstrap, and transport definitions. Cite the original float archive and wind data sources when using these products.
