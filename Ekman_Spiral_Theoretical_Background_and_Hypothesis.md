# Ekman spiral: theoretical background and EM-APEX hypothesis

## The physical idea

Wind stress pushes the ocean surface. In a rotating ocean, the Coriolis force turns the resulting flow while vertical turbulence carries wind momentum downward. The classic steady, constant-viscosity Ekman solution predicts that the **wind-driven part** of horizontal velocity weakens and turns with depth. In the Northern Hemisphere, the surface current is directed to the right of the wind, and the depth-integrated Ekman transport is 90° to its right: **M = (τᵧ, −τₓ)/(ρf)**, where τ is wind stress, ρ is seawater density, and f is the local Coriolis parameter. Real mixed layers need not trace a textbook spiral: stratification, changing turbulence, time-varying wind, and surface waves alter the vertical structure. Observational studies have found that removing geostrophic shear and averaging in wind-relative coordinates can reveal Ekman-like flow even when individual profiles are ambiguous [1–3].

Let **u(z,t)** be eastward velocity and **v(z,t)** northward velocity. Each measured component is a sum of motions: background geostrophic current and shear, wind-driven Ekman flow, near-inertial oscillations and internal waves, tides, and other ageostrophic or measurement effects. An apparent turn in an *(u,v)* hodograph is therefore a clue, not an identification. Near-inertial motion is especially troublesome because wind events generate it and its rotating velocity vector can resemble a spiral when sampled at successive depths or times. In the Kuroshio–Oyashio region, strong fronts and eddies add spatially changing geostrophic shear.

### Inertial circles and near-inertial waves

An **inertial circle** describes the horizontal motion of an ideal water parcel after a brief push when the Coriolis force acts without further wind forcing or friction. Its **velocity direction rotates through time**: clockwise in the Northern Hemisphere and counterclockwise in the Southern Hemisphere. The rotation rate is the local inertial frequency, **f = 2Ω sin(latitude)**, and the time for one rotation is **T = 2π/|f|**. At 40°N, that period is about **18.6 hours**. The ideal path closes into a circle, but a real float and the surrounding water also drift with background currents, so the observed track need not be a neat circle.

Strong or changing winds can set the upper ocean rotating near this frequency. In a stratified ocean, part of that motion can propagate away from the surface as a **near-inertial internal wave**. Its oscillating eastward and northward velocities can be substantial after a storm and may vary with depth as the wave propagates. This is directly relevant to the [Kuroshio–Oyashio EM-APEX storm study](https://journals.ametsoc.org/view/journals/phoc/aop/JPO-D-21-0278.1/JPO-D-21-0278.1.xml).

The distinction for this project is **turning through time versus turning through depth**. At a fixed depth, an inertial current rotates over roughly one inertial period; the ideal steady Ekman spiral turns systematically from shallow to deep water under sustained wind. A single EM-APEX profile can contain both. Repeated profiles, rotary spectra near *f*, and comparisons before, during, and after wind events can help estimate the oscillating contribution before testing whether a persistent wind-relative depth pattern remains. Neither a circular trajectory nor one spiral-shaped hodograph alone proves an Ekman current.

## What the present workflow contributes

The local `matlab/run_pipeline.m` workflow imports processed 2016–18 EM-APEX NetCDF files. Unlike conventional Argo displacement velocities, these files contain **profile-resolved u and v**. It averages paired velocity estimates (`u1/u2`, `v1/v2`) and retains their half-difference as an internal consistency measure. It flags bins where either paired half-difference exceeds **0.15 m s⁻¹**, then subtracts each profile's mean velocity at **700–900 m** as a provisional depth-uniform reference. It calculates speed, vertical shear, shear squared, local f, and a temperature-threshold mixed-layer-depth proxy, and saves the float structures in `matlab/output/emapex_preprocessed.mat` with a quicklook image. Temperature, salinity, density, buoyancy frequency, and microstructure fields are also imported where available. The separate 2026 conventional Argo data have been removed from this pipeline.

This is a useful **pre-decomposition** product. A deep reference removes a profile-uniform offset, but it does not remove depth-varying geostrophic shear, establish an absolute velocity reference, or isolate wind-driven flow. The existing pipeline intentionally stops there. Its temperature-only mixed-layer proxy also needs a density-based sensitivity check before interpreting momentum penetration.

### Full-record wind and velocity workflow

The newer Python `EMAPEX_Workflow` starts from the existing bootstrap pipeline's `process()`, `wind_analysis()`, and temporal-cluster bootstrap. It analyzes the **13 locally available float files** as six apparent launch pairs and one unpaired float. Pair membership is based on the archive's initial profile times and positions and should be checked against deployment metadata before interpreting a pair as two instruments observing the same water mass. Each float's figure spans its first to last reported profile, with QC eastward and northward velocities shown against time and depth through 200 m. Multiple observed profiles within one UTC hour are averaged into an **hourly velocity bin**; hours with no profile remain missing. The native profile times remain available for the event analysis. The upper panel plots eastward and northward **ERA5 10 m wind components** matched to profiles. These winds come from an hourly reanalysis product, but the present CSV contains values only at **profile times**, so the line is not a continuous hourly wind record. The hourly velocity grid is a descriptive aggregation, not a new measurement at every hour.

The bottom panels show the event-cluster mean of velocity differences relative to **100 m**, rotated parallel to and right of the 24-hour wind-stress vector, with pointwise 95% cluster-bootstrap intervals. The candidate event rule is provisional: 24-hour stress at least **0.1 N m⁻²**, valid 10 and 50 m differences, float-profile distance from the **requested monthly wind coordinate** at most **100 km**, at least three qualifying profiles, and no gap over **36 hours** within an event. For a pair summary, overlapping float events are assigned to one temporal cluster so that one storm observed by both floats is not counted twice as independent evidence. The event inventory and pair profiles are exploratory diagnostics, not estimates of a uniquely isolated Ekman current. The 100 m subtraction removes a depth-uniform velocity offset within each profile but retains geostrophic shear and wave signals. The requested locations are monthly median float positions, which adds spatial mismatch uncertainty. The response grid-cell centers were not retained, so the true float-to-model-cell distances are unknown.

The completed first pass matched **6,399 profiles** and identified **121 candidate float events** across all 13 files. They are float-specific event intervals, so the total should not be interpreted as 121 independent storms or Ekman detections. The six pair analyses contain the following counts; temporal clusters combine intervals that overlap in time within a pair. The unpaired `xr_7782b` contributes four events and four temporal clusters to its individual analysis.

| Apparent float pair | Candidate float events | Pair temporal clusters |
|---|---:|---:|
| `xr_7779a` / `xr_7781a` | 12 | 7 |
| `xr_7783a` / `xr_7786a` | 12 | 10 |
| `xr_7787a` / `xr_7788a` | 11 | 7 |
| `xr_7780b` / `xr_7784b` | 23 | 17 |
| `xr_7700b` / `xr_7701b` | 25 | 17 |
| `xr_7785b` / `xr_7786b` | 34 | 21 |

The next data step is to obtain **continuous hourly ERA5 wind** across each float's complete reporting period and document the coordinates used for extraction. The wind series can be shown at every model hour, while stress averages and the matched forcing at observed profile times should be calculated from that same record. Observed *u* and *v* should remain at their actual profile times for inference; the saved hourly velocity grid is a clearly labeled visualization summary with empty hours left missing. This design would allow lagged wind-response tests and phase comparisons with the roughly 19-hour local inertial cycle without implying that the floats sampled uniformly every hour. Near-inertial separation, geostrophic-shear correction, wave effects, and sensitivity to event and reference-depth choices remain necessary before testing the physical Ekman hypothesis.

For the event figures, integrating mean velocity over 10–100 m gives **volume transport per unit horizontal width** in m² s⁻¹. A value of **1–10 m² s⁻¹** means **1–10 cubic meters of water per second crossing each meter of horizontal width** over that depth interval. This partial-depth, 100 m-referenced diagnostic excludes the unmeasured surface contribution and is not a complete Ekman transport estimate.

### First page questions about quality control and the velocity offset

The **0.15 m s⁻¹ threshold is a configurable screening choice**, not a published instrument accuracy or a statistically calibrated cutoff in this project. Since the stored diagnostic is half the absolute difference, a bin crosses the threshold when `u1` and `u2`, or `v1` and `v2`, differ by more than **0.30 m s⁻¹**. Such disagreement suggests the paired estimates are internally inconsistent; it does not prove which estimate is wrong. The threshold should be tested against the distribution of paired differences and repeated at several settings. In float `xr_7700b.nc`, **none of the depth bins within 0–1000 m crossed this paired-difference threshold**. About half the grid was excluded because the file extends to about 1975 m while the configured analysis stops at 1000 m. Missing measurements require their own accounting.

Without the deep-reference subtraction, a velocity plot would show the **QC-passed raw mean** of the paired estimates. With subtraction, every depth in one profile is shifted by the same eastward and northward offsets; vertical shear and the within-profile turning pattern are unchanged, but absolute velocity, speed, direction, and any transport integral change. The reference is unavailable when a profile lacks valid data at 700–900 m. For `xr_7700b.nc`, the median magnitude of the available profilewise offsets is **0.157 m s⁻¹**. The following medians across its 482 profiles, omitting missing values in each column, illustrate the effect (m s⁻¹); differences between column medians need not equal the median offset.

| Approximate depth | Raw u | Raw v | Deep-referenced u | Deep-referenced v |
|---|---:|---:|---:|---:|
| 10 m | +0.036 | −0.057 | +0.224 | −0.309 |
| 50 m | +0.032 | −0.075 | +0.194 | −0.329 |
| 100 m | +0.052 | −0.063 | +0.221 | −0.332 |

These are **observed total velocities, not Ekman estimates**. Their large shift shows why both versions should be retained and why a deep mean of zero should not be treated as a physical truth in a strong current. The next analysis should overlay raw and referenced profiles and repeat the wind-relative test using both, ideally with an independent absolute-velocity reference.

### Other EM-APEX data to examine

Interpreting “Carccio” as the **Kuroshio region**, there are additional public data leads. The [University of Washington archive for the Kuroshio–Oyashio storm deployment](https://hdl.handle.net/1773/48128) is the source cited by the 2016–17 study and should be checked first for whether the current local `xr_*.nc` files already exhaust that archive. A [Tokara Strait Kuroshio–seamount study](https://hdl.handle.net/1773/49468) reports downloadable EM-APEX and moored ADCP data. A [Green Island wake EM-APEX dataset](https://datadryad.org/dataset/doi:10.5061/dryad.v6wwpzhcp) contains processed figure data with zonal and meridional velocity; its figure-oriented `.mat` structures may require a different importer and may not preserve every original profile. These are candidate **Kuroshio** comparisons, not yet verified as directly mergeable with this pipeline. Their geography and forcing differ, so each should be analyzed as a separate case before pooling results.

## Working hypothesis and test

**Hypothesis.** After independently estimating background geostrophic shear and tides, accounting for wave-related motion, and separating near-inertial variability, EM-APEX profiles grouped by comparable wind forcing will show a coherent upper-ocean velocity residual that weakens and turns clockwise with increasing depth in this Northern Hemisphere study region. Its integrated cross-wind transport should have the sign and approximate magnitude predicted by the local wind stress and f. The exact turning angle and decay scale may differ from the constant-viscosity idealization.

The first practical test is an event study with several well-sampled wind episodes. Match wind-stress, satellite sea-surface-height/geostrophic-current, tidal, and wave/Stokes products to each profile's time and position. Estimate the geostrophic **vertical shear**, rather than subtracting only a surface current. Analyze complex velocity **u + iv** through time at fixed depths: rotary spectra or complex demodulation around the local inertial frequency can identify clockwise near-inertial energy. Because wind-driven and inertial responses overlap, compare reasonable filter windows and retain uncertainty rather than treating one filtered field as uniquely Ekman. Rotate each residual profile into coordinates parallel and perpendicular to its wind stress, then average comparable events and plot depth profiles and hodographs. Compare the depth integral with **(τᵧ, −τₓ)/(ρf)**; record the measured depth range, since a float that misses the surface cannot directly measure the complete transport. Repeat with alternative deep references, geostrophic estimates, wave corrections, and mixed-layer definitions.

**Evidence for the hypothesis** would be a repeatable wind-relative near-surface signal, clockwise turning and decay across depth, and cross-wind transport consistent with forcing within propagated uncertainty. **Evidence against or an inconclusive result** would include unstable turning across events, a signal confined to the inertial band, strong dependence on the deep reference or geostrophic correction, or insufficient near-surface sampling. A single visually appealing spiral is not enough.

## Illustrative depth test case

Consider a steady eastward wind over a Northern Hemisphere ocean. For a simple constant-viscosity Ekman spiral, assume a surface wind-driven current of **5.0 cm s⁻¹** directed 45° right of the wind and an **e-folding depth of 50 m**. At depth *d* below the surface, its speed is **5 exp(−d/50) cm s⁻¹**, and its direction turns another **d/50 radians clockwise** from its surface direction. These are chosen teaching values, not a prediction fitted to the EM-APEX archive. The component signs below use eastward *u* and northward *v*; angles are measured counterclockwise from east.

**E-folding** means that an exponentially decaying quantity falls to **1/e**, about **37%**, of its starting value after one characteristic distance. Here *e* is the mathematical constant about 2.718. An **e-folding depth of 50 m** means the illustrative wind-driven speed is 5.0 cm s⁻¹ at the surface, about 1.84 cm s⁻¹ at 50 m, and about 0.68 cm s⁻¹ at 100 m (two e-folding depths). It does **not** mean the flow stops at 50 m or that every observed Ekman layer has this depth. In the ideal constant-viscosity spiral, the same scale also gives one radian, about 57°, of additional turning per 50 m.

| Depth | Expected speed | Direction from east | Eastward u | Northward v | What to look for |
|---|---:|---:|---:|---:|---|
| Surface | 5.00 cm s⁻¹ | −45° | +3.54 cm s⁻¹ | −3.54 cm s⁻¹ | Largest wind-driven signal; 45° right of eastward wind |
| 50 m | 1.84 cm s⁻¹ | −102° | −0.39 cm s⁻¹ | −1.80 cm s⁻¹ | Weaker current, rotated about 57° farther clockwise |
| 100 m | 0.68 cm s⁻¹ | −160° | −0.64 cm s⁻¹ | −0.24 cm s⁻¹ | Small signal; vulnerable to background and wave contamination |

This example shows why the separate *u* and *v* profiles matter: the eastward component changes sign with depth even though the Ekman speed decays smoothly. A real float may miss the surface, and a 50 m e-folding scale may be inappropriate for a particular wind event or stratification. The test should therefore estimate the depth scale from forcing and observed shear, examine alternative scales, and compare the **vector residual and its uncertainty** with this predicted shape rather than requiring these numerical values.

## Wind measurement height and stress

The project's first wind match uses **ERA5 10 m wind** obtained through the **Open-Meteo Historical Weather API** at each float's **monthly median position**. ERA5 is the ECMWF atmospheric reanalysis that supplies the hourly wind field (Hersbach et al., 2020); Open-Meteo is the service through which this workflow retrieved it (Zippenfenig, 2023). The local matched table retains the nearest hourly value for **each observed profile**, not all hours of the model series. **Open-Meteo does not itself measure the wind at the floats.** Thus “10 m” is the model wind's reference height **above the sea surface**, not the float's measurement depth or a ship deck height. The script converts wind speed and direction into eastward and northward components and estimates stress with **τ = ρ_air C_D |U₁₀| U₁₀**, using fixed air density **1.225 kg m⁻³** and drag coefficient **0.0013**. This is an exploratory bulk estimate; the script does not use a measured ship anemometer, stability correction, or a wind record at each changing float position. The [ERA5 documentation](https://confluence.ecmwf.int/pages/viewpage.action?pageId=185081924) defines its standard 10 m wind components.

**Measurements at other heights do exist.** Some NOAA buoy anemometers are at 10 m above the waterline; others have different elevations. Ship anemometers are often higher than 10 m, and their height depends on the vessel and sensor mount. [NOAA's wind-adjustment guidance](https://www.ndbc.noaa.gov/faq/adjust_wind.shtml) describes 10 m buoy winds and adjustment toward a representative 20 m ship height. A ship's reported wind also needs correction for ship motion and, when comparing stress estimates, a consistent reference height and atmospheric stability treatment. A 5 m buoy or ship observation could be useful if its actual sensor height and metadata are known. For this deployment, we have **not yet identified a collocated ship or buoy wind record**. The next check is the cruise's meteorological archive and nearby station records; if found, compare them with ERA5 after height adjustment.

### Comparing textbook equation 6.20 with the workflow

The supplied textbook page gives **τ = 0.002 W²**, where *W* is wind speed in **m s⁻¹** and the resulting stress *τ* is in **N m⁻²**. Its example says a **10 m s⁻¹** wind gives approximately **0.2 N m⁻²**. Equation 6.20 specifies the speed and stress units on this page but does **not** state the wind measurement height. We therefore should not use a ship's deck-height speed as *W* without checking the textbook's convention or adjusting it to the chosen reference height.

The workflow uses **τ = ρ_air C_D |U₁₀|²** for stress magnitude and the direction of the 10 m wind vector for its components. With its fixed values, **ρ_air C_D = 1.225 × 0.0013 = 0.0015925**, so a 10 m s⁻¹ wind gives **0.159 N m⁻²**. The textbook shortcut gives **0.200 N m⁻²**, about **26% larger** under the same 10 m s⁻¹ input. This difference comes from the chosen coefficient, not from an observed change in wind. The two formulas can be used as a **stress sensitivity test** after the wind speeds have been placed at a consistent height. This is important because predicted Ekman transport scales directly with stress. The source of equation 6.20 is the textbook page supplied for this project; its title and edition remain to be confirmed.

## Questions to guide the next phase

1. Which EM-APEX float and wind events have enough profile cadence, shallow coverage, and pre/post-event duration to distinguish a persistent response from the local inertial period?
2. Can hydrography plus altimetry constrain the **depth-dependent** geostrophic flow in this frontal region, and what independent velocity reference is available?
3. How sensitive is the result to near-inertial filtering, moving-float sampling, Stokes drift/wave effects, and a density-based mixed-layer depth?
4. Does the observed *partial-depth* transport support the wind-stress prediction once unsampled surface and deeper contributions are bounded?

### References

[1] Lenn & Chereskin, “Observations of Seasonal Variation in the Ekman Layer,” *Journal of Physical Oceanography* (1998). https://journals.ametsoc.org/view/journals/phoc/28/6/1520-0485_1998_028_1187_oosvit_2.0.co_2.xml  
[2] “Observations of Ekman Currents in the Southern Ocean,” *Journal of Physical Oceanography* (2009). https://journals.ametsoc.org/view/journals/phoc/39/3/2008jpo3943.1.xml  
[3] “Detecting and Characterizing Ekman Currents in the Southern Ocean,” *Journal of Physical Oceanography* (2015). https://journals.ametsoc.org/view/journals/phoc/45/5/jpo-d-14-0115.1.xml

### Wind data references in APA style

Hersbach, H., Bell, B., Berrisford, P., Hirahara, S., Horányi, A., Muñoz-Sabater, J., Nicolas, J., Peubey, C., Radu, R., Schepers, D., Simmons, A., Soci, C., Abdalla, S., Abellan, X., Balsamo, G., Bechtold, P., Biavati, G., Bidlot, J., Bonavita, M., ... Thépaut, J.-N. (2020). The ERA5 global reanalysis. *Quarterly Journal of the Royal Meteorological Society, 146*(730), 1999–2049. https://doi.org/10.1002/qj.3803

Zippenfenig, P. (2023). *Open-Meteo.com Weather API* [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.7970649

Open-Meteo. (n.d.). *Historical Weather API*. https://open-meteo.com/en/docs/historical-weather-api
