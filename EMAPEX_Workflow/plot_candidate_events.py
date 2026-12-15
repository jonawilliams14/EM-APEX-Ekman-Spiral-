"""One diagnostic PNG for every first-pass candidate wind event."""
from __future__ import annotations

import argparse
from pathlib import Path
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

ROOT = Path(__file__).resolve().parent
DEFAULT_INPUT = ROOT / "output" / "bootstrap" / "analysis_input"
DEFAULT_OUTPUT = ROOT / "output" / "Candidate Events"


def finite_median(field):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(field, axis=0)


def event_arrays(dataset, rows, reference=100.0, max_depth=200.0):
    z = np.asarray(dataset.depth.values, dtype=float)
    shallow = (z >= 0) & (z <= max_depth)
    ref = int(np.argmin(np.abs(z - reference)))
    if abs(z[ref] - reference) > 2:
        raise ValueError("No velocity bin near the 100 m reference")
    indices = rows.profileIndex.to_numpy(dtype=int) - 1
    if (indices < 0).any() or (indices >= dataset.sizes["profile"]).any():
        raise ValueError("Event profile index outside processed dataset")
    u = dataset.uQC.values[indices]
    v = dataset.vQC.values[indices]
    du = u[:, shallow] - u[:, ref, None]
    dv = v[:, shallow] - v[:, ref, None]
    east = rows.tauEast24h.to_numpy(dtype=float)
    north = rows.tauNorth24h.to_numpy(dtype=float)
    norm = np.hypot(east, north)
    x = np.divide(east, norm, out=np.full_like(east, np.nan), where=norm > 0)[:, None]
    y = np.divide(north, norm, out=np.full_like(north, np.nan), where=norm > 0)[:, None]
    along = du*x + dv*y
    right = du*y - dv*x
    paired = np.isfinite(along) & np.isfinite(right)
    along[~paired] = np.nan
    right[~paired] = np.nan
    return z[shallow], along, right, paired.sum(axis=0)


def plot_event(number, event, rows, dataset, output):
    depth, along, right, coverage = event_arrays(dataset, rows)
    n = len(rows)
    fig = plt.figure(figsize=(14, 12), constrained_layout=True)
    grid = fig.add_gridspec(3, 2, height_ratios=[1.1, 1.0, 1.0])
    top = [fig.add_subplot(grid[0, i]) for i in range(2)]
    middle = [fig.add_subplot(grid[1, i]) for i in range(2)]
    hodograph = fig.add_subplot(grid[2, 0])
    count_ax = fig.add_subplot(grid[2, 1])
    median_along = finite_median(along)
    median_right = finite_median(right)

    for ax, field, title in zip(top, (along, right),
                                ("Along-stress velocity difference", "Right-of-stress velocity difference")):
        mesh = ax.pcolormesh(np.arange(n), depth, np.ma.masked_invalid(field.T),
                             shading="nearest", cmap="RdBu_r", vmin=-0.5, vmax=0.5)
        ax.set_ylim(200, 0)
        ax.set_ylabel("Depth (m)")
        ax.set_title(title)
        ticks = np.unique(np.linspace(0, n-1, min(n, 6), dtype=int))
        labels = pd.to_datetime(rows.timeUTC, utc=True).dt.strftime("%m-%d\n%H:%M")
        ax.set_xticks(ticks, labels.iloc[ticks], fontsize=8)
        ax.set_xlabel("Observed profile time (UTC)")
    fig.colorbar(mesh, ax=top, label="Velocity relative to 100 m (m s$^{-1}$)", shrink=.75)

    for ax, field, median, color, title in zip(
        middle, (along, right), (median_along, median_right),
        ("#17688d", "#c67624"), ("Along-stress profiles", "Right-of-stress profiles")
    ):
        for profile in field:
            ax.plot(profile, depth, color=".55", alpha=.22, lw=.7)
        ax.plot(median, depth, color=color, lw=2, label="Event median")
        ax.axvline(0, color=".4", lw=.8)
        ax.set_ylim(200, 0)
        ax.set_xlim(-.55, .55)
        ax.set_ylabel("Depth (m)")
        ax.set_xlabel("Velocity relative to 100 m (m s$^{-1}$)")
        ax.set_title(title)
        ax.grid(alpha=.2)
        ax.legend(loc="lower right", fontsize=8)

    hodograph.plot(median_along, median_right, color=".55", lw=1, zorder=1)
    sc = hodograph.scatter(median_along, median_right, c=depth, cmap="viridis_r", s=14, zorder=2)
    for target in (10, 50, 100):
        i = int(np.argmin(abs(depth-target)))
        if np.isfinite(median_along[i]) and np.isfinite(median_right[i]):
            hodograph.annotate(f"{target} m", (median_along[i], median_right[i]),
                               xytext=(5, 4), textcoords="offset points", fontsize=8)
    hodograph.axhline(0, color=".6", lw=.7)
    hodograph.axvline(0, color=".6", lw=.7)
    hodograph.set(xlabel="Along-stress (m s$^{-1}$)",
                  ylabel="Right-of-stress (m s$^{-1}$)", title="Median profile hodograph")
    hodograph.grid(alpha=.2)
    fig.colorbar(sc, ax=hodograph, label="Depth (m)")

    count_ax.plot(coverage, depth, color="#347d68", lw=1.8)
    count_ax.set(xlabel="Profiles with both components", ylabel="Depth (m)",
                 title="Valid depth coverage")
    count_ax.set_xlim(0, max(n, 3))
    count_ax.set_ylim(200, 0)
    count_ax.grid(alpha=.2)

    start = pd.Timestamp(event.startUTC)
    end = pd.Timestamp(event.endUTC)
    fig.suptitle(
        f"Candidate {number:03d} | {event.floatId} | {start:%Y-%m-%d %H:%M} to {end:%Y-%m-%d %H:%M} UTC\n"
        f"{n} selected profiles; median 24 h stress {event.medianStress24h:.3f} N m$^{{-2}}$; "
        f"clockwise 10–50 m fraction {event.clockwiseFraction:.2f} | exploratory diagnostic", fontsize=13
    )
    filename = f"{number:03d}_{start:%Y%m%dT%H%M}_{event.floatId}.png"
    fig.savefig(output/filename, dpi=140)
    plt.close(fig)
    return filename, int((coverage > 0).sum()), int(np.isfinite(along).sum())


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
    inventory = []
    for float_id, subset in events.groupby("floatId", sort=False):
        with xr.open_dataset(args.input_dir/f"{float_id}_processed.nc") as source:
            dataset = source[["uQC", "vQC"]].load()
        candidate_rows = profiles[(profiles.floatId == float_id) & profiles.strongWind]
        for index, event in subset.iterrows():
            start = pd.Timestamp(event.startUTC)
            end = pd.Timestamp(event.endUTC)
            rows = candidate_rows[(candidate_rows.when >= start) & (candidate_rows.when <= end)].sort_values("when")
            if len(rows) != event.profiles:
                raise ValueError(f"{float_id} {start}: expected {event.profiles} profiles, found {len(rows)}")
            filename, depths, cells = plot_event(index+1, event, rows, dataset, args.output_dir)
            inventory.append(dict(eventNumber=index+1, floatId=float_id, startUTC=event.startUTC,
                                  endUTC=event.endUTC, selectedProfiles=len(rows),
                                  validDepthBins=depths, validProfileDepthCells=cells,
                                  medianStress24h=event.medianStress24h,
                                  clockwiseFraction=event.clockwiseFraction, file=filename))
            print(f"{index+1:03d}/{len(events)} {filename}", flush=True)
    pd.DataFrame(inventory).sort_values("eventNumber").to_csv(args.output_dir/"index.csv", index=False)
    (args.output_dir/"README.md").write_text(
        "# Candidate event figure gallery\n\n"
        "Open the numbered PNG files in sequence to review all first-pass wind events. "
        "`index.csv` lists their float, UTC interval, profile count, and coverage. "
        "The components are each profile's QC velocity minus its 100 m vector, rotated "
        "parallel to and right of that profile's 24-hour wind-stress vector. "
        "Gray curves show individual profiles; colored curves and the hodograph show event medians. "
        "Top panels use a fixed ±0.5 m/s color range; white means missing velocity. "
        "Wind was matched at profile times using monthly median float positions. "
        "These are candidate diagnostics, not isolated Ekman currents.\n",
        encoding="utf-8")
    print(f"Wrote {len(inventory)} event PNGs to {args.output_dir}")


if __name__ == "__main__":
    main()
