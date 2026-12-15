"""Create four-panel event figures with float tracks and partial-depth transport."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from cohorts import PAIRS
from plot_candidate_events import DEFAULT_INPUT, event_arrays, finite_median
from plot_candidate_transport import integrate_event, mean_finite

ROOT = Path(__file__).resolve().parent
DEFAULT_OUTPUT = ROOT / "output" / "Candidate Events2"
PAIR_BY_FLOAT = {float_id: pair for pair in PAIRS for float_id in pair}


def track_data(dataset):
    return {
        "time": pd.to_datetime(dataset.time.values, utc=True),
        "lat": np.asarray(dataset.lat.values, dtype=float),
        "lon": np.asarray(dataset.lon.values, dtype=float),
    }


def draw_tracks(ax, float_id, rows, tracks):
    pair = PAIR_BY_FLOAT.get(float_id, (float_id,))
    colors = ("#17688d", "#c67624")
    for j, fid in enumerate(pair):
        track = tracks[fid]
        good = np.isfinite(track["lon"]) & np.isfinite(track["lat"])
        ax.plot(track["lon"][good], track["lat"][good], color=colors[j], lw=1,
                alpha=.8, label=fid)
        if good.any():
            first = np.flatnonzero(good)[0]
            ax.plot(track["lon"][first], track["lat"][first], marker="o",
                    ms=4, color=colors[j])

    active = tracks[float_id]
    indices = rows.profileIndex.to_numpy(dtype=int)-1
    lon = active["lon"][indices]
    lat = active["lat"][indices]
    valid = np.isfinite(lon) & np.isfinite(lat)
    if not valid.any():
        raise ValueError(f"{float_id}: event has no valid float position")
    ax.plot(lon[valid], lat[valid], color="crimson", lw=2.5, zorder=4)
    ax.scatter(lon[valid], lat[valid], color="crimson", s=20, zorder=5,
               label="Event profiles")
    center_lon, center_lat = float(np.mean(lon[valid])), float(np.mean(lat[valid]))
    ax.scatter([center_lon], [center_lat], s=310, facecolors="none",
               edgecolors="crimson", linewidths=2.2, zorder=6, label="Event location")

    mate = pair[1] if len(pair) == 2 and pair[0] == float_id else (pair[0] if len(pair) == 2 else None)
    mate_lon = mate_lat = np.nan
    if mate:
        other = tracks[mate]
        middle = pd.to_datetime(rows.timeUTC, utc=True).iloc[len(rows)//2]
        delta = np.abs(other["time"] - middle)
        nearest = int(np.argmin(delta))
        if delta[nearest] <= pd.Timedelta(hours=48) and np.isfinite(other["lon"][nearest]) and np.isfinite(other["lat"][nearest]):
            mate_lon, mate_lat = float(other["lon"][nearest]), float(other["lat"][nearest])
            ax.scatter([mate_lon], [mate_lat], marker="s", s=90,
                       facecolors="none", edgecolors="black", linewidths=1.5,
                       zorder=6, label="Pair float near event time")
    ax.set(xlabel="Longitude (°E)", ylabel="Latitude (°N)",
           title="Float tracks and event location")
    ax.grid(alpha=.2)
    ax.legend(fontsize=7, loc="best")
    mid_lat = np.nanmean([center_lat, mate_lat]) if np.isfinite(mate_lat) else center_lat
    ax.set_aspect(1/np.cos(np.deg2rad(mid_lat)), adjustable="datalim")
    return center_lat, center_lon, mate_lat, mate_lon


def draw_figure(number, event, rows, dataset, tracks, output):
    depth, along, right, coverage = event_arrays(dataset, rows)
    mean_along, _ = mean_finite(along)
    mean_right, _ = mean_finite(right)
    median_along = finite_median(along)
    median_right = finite_median(right)
    z, _, _, count, cumulative, individual, reason = integrate_event(depth, along, right, coverage)
    fig, axes = plt.subplots(2, 2, figsize=(13, 10), constrained_layout=True)
    profile_ax, track_ax = axes[0]
    hodograph_ax, vector_ax = axes[1]

    profile_ax.plot(mean_along, depth, color="#17688d", lw=2, label="Along stress")
    profile_ax.plot(mean_right, depth, color="#c67624", lw=2, label="Right of stress")
    profile_ax.axvline(0, color=".5", lw=.8)
    profile_ax.axhspan(10, 100, facecolor="#dcebdc", alpha=.25,
                       label="10–100 m integration")
    profile_ax.set(xlabel="Event-mean velocity relative to 100 m (m s$^{-1}$)",
                   ylabel="Depth (m)", title="Event-mean wind-relative velocity")
    profile_ax.set_ylim(200, 0)
    profile_ax.grid(alpha=.2)
    profile_ax.legend(fontsize=8)

    event_lat, event_lon, mate_lat, mate_lon = draw_tracks(track_ax, event.floatId, rows, tracks)

    hodograph_ax.plot(median_along, median_right, color=".55", lw=1)
    points = hodograph_ax.scatter(median_along, median_right, c=depth, cmap="viridis_r", s=15)
    for target in (10, 50, 100):
        i = int(np.argmin(abs(depth-target)))
        if np.isfinite(median_along[i]) and np.isfinite(median_right[i]):
            hodograph_ax.annotate(f"{target} m", (median_along[i], median_right[i]),
                                  xytext=(5, 4), textcoords="offset points", fontsize=8)
    hodograph_ax.axhline(0, color=".6", lw=.8)
    hodograph_ax.axvline(0, color=".6", lw=.8)
    hodograph_ax.set(xlabel="Along-stress velocity (m s$^{-1}$)",
                      ylabel="Right-of-stress velocity (m s$^{-1}$)",
                      title="Event-median profile hodograph")
    hodograph_ax.grid(alpha=.2)
    fig.colorbar(points, ax=hodograph_ax, label="Depth (m)")

    if reason is None:
        ta, tr = float(cumulative[0][-1]), float(cumulative[1][-1])
        magnitude = float(np.hypot(ta, tr))
        angle = float(np.degrees(np.arctan2(tr, ta)))
        if len(individual):
            vector_ax.scatter(individual[:, 0], individual[:, 1], color=".7", s=18,
                              label=f"Complete profiles (n={len(individual)})")
        vector_ax.quiver(0, 0, ta, tr, angles="xy", scale_units="xy", scale=1,
                         color="#b33c33", width=.012, label="Integrated event mean")
        span = max(abs(ta), abs(tr), .05)*1.25
        vector_ax.set_xlim(-span, span)
        vector_ax.set_ylim(-span, span)
        vector_ax.set_aspect("equal", adjustable="box")
        vector_ax.axhline(0, color=".6", lw=.8)
        vector_ax.axvline(0, color=".6", lw=.8)
        vector_ax.set(xlabel="Along-stress transport (m² s$^{-1}$)",
                      ylabel="Right-of-stress transport (m² s$^{-1}$)",
                      title=f"10–100 m mean vector: {magnitude:.2f} m² s$^{{-1}}$, {angle:+.0f}°")
        vector_ax.grid(alpha=.2)
        vector_ax.legend(fontsize=8)
    else:
        vector_ax.axis("off")
        vector_ax.text(.5, .5, f"Transport withheld:\n{reason}", ha="center", va="center",
                       transform=vector_ax.transAxes, fontsize=12)
        ta = tr = magnitude = angle = np.nan

    start = pd.Timestamp(event.startUTC)
    end = pd.Timestamp(event.endUTC)
    fig.suptitle(
        f"Candidate {number:03d} | {event.floatId} | {start:%Y-%m-%d %H:%M} to {end:%Y-%m-%d %H:%M} UTC\n"
        f"{len(rows)} profiles | wind-relative, 100 m reference | partial 10–100 m transport per unit width",
        fontsize=13)
    filename = f"{number:03d}_{start:%Y%m%dT%H%M}_{event.floatId}_consolidated.png"
    fig.savefig(output/filename, dpi=145)
    plt.close(fig)
    return dict(eventNumber=number, floatId=event.floatId, startUTC=event.startUTC,
                endUTC=event.endUTC, selectedProfiles=len(rows), eventLatitude=event_lat,
                eventLongitude=event_lon, mateLatitude=mate_lat, mateLongitude=mate_lon,
                minimumDepthCoverage=int(count.min()), transportAlongM2S=ta,
                transportRightM2S=tr, transportMagnitudeM2S=magnitude,
                angleRightOfStressDeg=angle, status="estimated" if reason is None else reason,
                file=filename)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    events = pd.read_csv(args.input_dir/"emapex_wind_events_first_pass.csv")
    events = events.sort_values(["startUTC", "floatId"]).reset_index(drop=True)
    profiles = pd.read_csv(args.input_dir/"emapex_wind_relative_first_pass.csv")
    profiles["when"] = pd.to_datetime(profiles.timeUTC, utc=True)
    profiles["strongWind"] = profiles.strongWind.astype(str).str.lower().eq("true")
    tracks = {}
    for float_id in set(PAIR_BY_FLOAT) | {"xr_7782b"}:
        with xr.open_dataset(args.input_dir/f"{float_id}_processed.nc") as source:
            tracks[float_id] = track_data(source)
    results = []
    for float_id, subset in events.groupby("floatId", sort=False):
        with xr.open_dataset(args.input_dir/f"{float_id}_processed.nc") as source:
            dataset = source[["uQC", "vQC"]].load()
        candidate = profiles[(profiles.floatId == float_id) & profiles.strongWind]
        for index, event in subset.iterrows():
            start, end = pd.Timestamp(event.startUTC), pd.Timestamp(event.endUTC)
            rows = candidate[(candidate.when >= start) & (candidate.when <= end)].sort_values("when")
            if len(rows) != event.profiles:
                raise ValueError(f"{float_id} {start}: profile count mismatch")
            result = draw_figure(index+1, event, rows, dataset, tracks, args.output_dir)
            results.append(result)
            print(f"{index+1:03d}/{len(events)} {result['file']}", flush=True)
    pd.DataFrame(results).sort_values("eventNumber").to_csv(args.output_dir/"index.csv", index=False)
    (args.output_dir/"README.md").write_text(
        "# Consolidated candidate event figures\n\n"
        "Each numbered PNG has four panels: event-mean along- and right-of-stress velocity "
        "relative to 100 m, the full paired float tracks with the active event circled, "
        "the event-median velocity hodograph, and the 10–100 m integrated event-mean vector. "
        "A square marks the pair float's nearest reported location within 48 hours of the "
        "event midpoint, when available. For `xr_7782b`, only its own track is shown. "
        "The transport is volume transport per unit width (m²/s), derived by trapezoidal "
        "integration of the depthwise mean velocity; each bin needs at least two profiles. "
        "A transport of 1–10 m²/s means 1–10 cubic meters of water per second crossing "
        "each meter of horizontal width over the stated depth interval. "
        "It excludes the 0–10 m surface layer and retains geostrophic shear, near-inertial "
        "motion, and wave effects. It is a quality-review diagnostic, not isolated Ekman "
        "transport. Pair assignments are inferred from initial float positions and times. "
        "See `index.csv` for event locations and numerical vectors.\n",
        encoding="utf-8")
    print(f"Wrote {len(results)} consolidated figures to {args.output_dir}")


if __name__ == "__main__":
    main()
