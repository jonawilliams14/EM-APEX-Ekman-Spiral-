# Included data tables

- `emapex_era5_wind_matched.csv`: nearest-hour ERA5 10 m wind and trailing stress estimates for 6,399 EM-APEX profiles, retrieved through Open-Meteo by the earlier workflow.
- `track_summary.csv`: first and last profile times, profile counts, and geographic ranges for 13 floats.
- `wind_location_monthly_audit.csv`: the 74 float-month coordinates requested from Open-Meteo and profile-to-requested-point separations.
- `candidate_event_wind_location_audit.csv`: requested coordinates and profile-to-requested-point separations for 121 candidate events.

Open-Meteo supplies gridded reanalysis estimates, not wind measurements at the floats. The original API response grid-cell centers were not saved. `windLatitude` and `windLongitude` in the wind table are **requested monthly median coordinates**, so they should not be interpreted as exact ERA5 grid-cell centers. The source matching code is `EMAPEX_Workflow/match_wind.py`; rerunning it transmits float-derived coordinates and dates to Open-Meteo.

The processed EM-APEX NetCDF source files are not included. Obtain them from the [University of Washington dataset record](https://digital.lib.washington.edu/researchworks/items/ea7e33f3-bbfd-47bf-968c-15c2598dbebe) and review that archive's access and citation terms.
