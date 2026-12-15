"""Full-record EM-APEX wind and velocity plots for all archived floats."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from run_pipeline import process
from cohorts import FLOATS, PAIRS


def read_float(path: Path, max_pair_half_difference: float = 0.15):
    ds = process(path, threshold=max_pair_half_difference)
    time = pd.to_datetime(ds["time"].values, utc=True)
    depth = np.asarray(ds["depth"].values, dtype=float)
    u = np.asarray(ds["uQC"].values, dtype=float)
    v = np.asarray(ds["vQC"].values, dtype=float)
    latitude = np.asarray(ds["lat"].values, dtype=float).reshape(-1)
    longitude = np.asarray(ds["lon"].values, dtype=float).reshape(-1)
    order = np.argsort(time)
    return {"time": time[order], "depth": depth, "u": u[order],
            "v": v[order], "lat": latitude[order], "lon": longitude[order]}


def read_wind(path: Path):
    wind = pd.read_csv(path)
    needed = {"floatId", "timeUTC"}
    if not needed.issubset(wind.columns):
        raise ValueError(f"Wind CSV needs {sorted(needed)}")
    if {"windU10m", "windV10m"}.issubset(wind.columns):
        u_col, v_col, label = "windU10m", "windV10m", "hourly 10 m wind"
    elif {"windU", "windV"}.issubset(wind.columns):
        u_col, v_col, label = "windU", "windV", "ERA5 sampled at profile times"
    else:
        raise ValueError("Wind CSV needs windU10m/windV10m or windU/windV")
    wind["timeUTC"] = pd.to_datetime(wind["timeUTC"], utc=True)
    return wind, u_col, v_col, label


def hourly_velocity(float_id, data, out_dir):
    """Average observed profiles within each UTC hour; preserve empty hours as missing."""
    depth_mask = (data["depth"] >= 0) & (data["depth"] <= 200)
    hours_for_profiles = data["time"].floor("h")
    hours = pd.date_range(hours_for_profiles.min(), hours_for_profiles.max(), freq="h")
    fields = {}
    for key in ("u", "v"):
        frame = pd.DataFrame(data[key][:, depth_mask], index=hours_for_profiles)
        fields[key] = frame.groupby(level=0).mean().reindex(hours).to_numpy(dtype=float)
    counts = pd.Series(1, index=hours_for_profiles).groupby(level=0).sum().reindex(hours, fill_value=0)
    hourly_dir = out_dir / "hourly_velocity"
    hourly_dir.mkdir(parents=True, exist_ok=True)
    hourly_times = hours.tz_convert("UTC").tz_localize(None)
    dataset = xr.Dataset(
        {"uQC": (("hour", "depth"), fields["u"]),
         "vQC": (("hour", "depth"), fields["v"]),
         "profilesPerHour": ("hour", counts.to_numpy(dtype=int))},
        coords={"hour": hourly_times.to_numpy(), "depth": data["depth"][depth_mask]},
        attrs={"floatId": float_id, "timeZone": "UTC",
               "note": "Means of observed profiles in each hour; empty hours are missing, not interpolated."},
    )
    dataset.to_netcdf(hourly_dir / f"{float_id}_hourly_velocity.nc")
    return {"time": hours, "depth": data["depth"][depth_mask],
            "u": fields["u"], "v": fields["v"]}


def plot_record(float_id, data, wind, u_col, v_col, wind_label, out_dir):
    w = wind[wind["floatId"] == float_id].sort_values("timeUTC")
    t0, t1 = data["time"].min(), data["time"].max()
    w = w[(w["timeUTC"] >= t0) & (w["timeUTC"] <= t1)]
    hourly = hourly_velocity(float_id, data, out_dir)
    fig = plt.figure(figsize=(15, 12), constrained_layout=True)
    grid = fig.add_gridspec(4, 2, height_ratios=[1, 1.25, 1.25, 1.3])
    axes = [fig.add_subplot(grid[0, :]), fig.add_subplot(grid[1, :]),
            fig.add_subplot(grid[2, :])]
    axes[1].sharex(axes[0]); axes[2].sharex(axes[0])
    axes[0].plot(w["timeUTC"], w[u_col], lw=.9, label="eastward 10 m wind")
    axes[0].plot(w["timeUTC"], w[v_col], lw=.9, label="northward 10 m wind")
    axes[0].set_ylabel("Wind (m s$^{-1}$)")
    axes[0].legend(loc="upper right", ncol=2, fontsize=8)
    axes[0].grid(alpha=.25)
    for ax, key, title in zip(axes[1:], ("u", "v"),
                              ("Hourly observed-mean QC eastward velocity", "Hourly observed-mean QC northward velocity")):
        field = np.ma.masked_invalid(hourly[key].T)
        mesh = ax.pcolormesh(hourly["time"], hourly["depth"],
                             field, shading="auto", cmap="RdBu_r", vmin=-1, vmax=1)
        ax.invert_yaxis()
        ax.set_ylabel("Depth (m)")
        ax.set_title(title, fontsize=10)
        fig.colorbar(mesh, ax=ax, label="m s$^{-1}$", pad=.01)
    axes[-1].set_xlim(t0, t1)
    axes[-1].set_xlabel("UTC date")
    summary_path = out_dir / "bootstrap" / "floats" / float_id / "results" / "bootstrap_depth_summary.csv"
    if summary_path.exists():
        summary = pd.read_csv(summary_path)
        summary = summary[(summary.depth_m >= 0) & (summary.depth_m <= 200)]
        for j, (name, color) in enumerate((("along", "#166a8f"), ("right", "#d37b30"))):
            ax = fig.add_subplot(grid[3, j])
            mean = summary[f"mean_{name}"].to_numpy(dtype=float)
            lo = summary[f"{name}_lo"].to_numpy(dtype=float)
            hi = summary[f"{name}_hi"].to_numpy(dtype=float)
            depth = summary.depth_m.to_numpy(dtype=float)
            ax.fill_betweenx(depth, lo, hi, color=color, alpha=.25,
                             label="95% pointwise cluster-bootstrap interval")
            ax.plot(mean, depth, color=color, lw=1.6, label="event-cluster mean")
            ax.axvline(0, color=".5", lw=.7)
            ax.set_ylim(200, 0)
            ax.set_xlabel(f"{name.capitalize()}-wind velocity difference (m s$^{{-1}}$)")
            ax.set_ylabel("Depth (m)")
            ax.set_title("Exploratory wind-relative profile, 100 m reference", fontsize=10)
            ax.grid(alpha=.2)
            if j == 0: ax.legend(fontsize=7, loc="lower right")
    else:
        ax = fig.add_subplot(grid[3, :]); ax.axis("off")
        ax.text(.5,.5,"Bootstrap profile unavailable",ha="center",va="center")
    fig.suptitle(f"{float_id}: {t0:%Y-%m-%d} to {t1:%Y-%m-%d} | {wind_label}")
    fig.savefig(out_dir / f"{float_id}_wind_velocity_full_record.png", dpi=180)
    plt.close(fig)


def plot_pair(pair, data_by_id, out_dir):
    fig, ax = plt.subplots(figsize=(8, 6), constrained_layout=True)
    for float_id in pair:
        d = data_by_id[float_id]
        ax.plot(d["lon"], d["lat"], lw=1, label=float_id)
        ax.scatter(d["lon"][0], d["lat"][0], s=35, marker="o")
        ax.scatter(d["lon"][-1], d["lat"][-1], s=35, marker="x")
    ax.set(xlabel="Longitude (°E)", ylabel="Latitude (°N)",
           title=f"Float tracks: {pair[0]} and {pair[1]}")
    ax.legend()
    ax.grid(alpha=.25)
    fig.savefig(out_dir / f"{pair[0]}_{pair[1]}_tracks.png", dpi=180)
    plt.close(fig)


def plot_event_timeline(events_path, out_dir):
    if not events_path.is_file():
        return
    events = pd.read_csv(events_path)
    if events.empty:
        return
    events["start"] = pd.to_datetime(events.startUTC, utc=True)
    events["end"] = pd.to_datetime(events.endUTC, utc=True)
    fig, axes = plt.subplots(1, 2, figsize=(15, 5),
                             constrained_layout=True, width_ratios=[1, 1.3])
    for ax, deployment, ids, start, end in zip(
        axes, ("2016", "2017"), (FLOATS[:6], FLOATS[6:]),
        ("2016-08-01", "2017-08-01"),
        ("2017-02-15", "2018-05-01"),
    ):
        for i, float_id in enumerate(ids):
            subset = events[events.floatId == float_id]
            for row in subset.itertuples():
                ax.plot([row.start, row.end], [i, i], lw=3, solid_capstyle="round",
                        color=f"C{i % 10}")
                ax.plot(row.start, i, ".", ms=5, color=f"C{i % 10}")
        ax.set_xlim(pd.Timestamp(start, tz="UTC"), pd.Timestamp(end, tz="UTC"))
        ax.set_title(f"{deployment} deployment")
        ax.set_yticks(range(len(ids)), ids)
        ax.set_ylim(len(ids)-.5, -.5)
        ax.grid(axis="x", alpha=.25)
        ax.tick_params(axis="x", labelrotation=35)
    fig.suptitle("First-pass candidate wind events across all floats (not Ekman detections)")
    fig.savefig(out_dir / "all_candidate_events_timeline.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument("--wind-csv", type=Path,
                        default=Path("matlab/output/emapex_era5_wind_matched.csv"))
    parser.add_argument("--output-dir", type=Path,
                        default=Path("EMAPEX_Workflow/output"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    wind, u_col, v_col, label = read_wind(args.wind_csv)
    data_by_id = {}
    summary = []
    for float_id in FLOATS:
        data = read_float(args.raw_dir / f"{float_id}.nc")
        data_by_id[float_id] = data
        plot_record(float_id, data, wind, u_col, v_col, label, args.output_dir)
        summary.append({"floatId": float_id, "firstUTC": data["time"].min(),
                        "lastUTC": data["time"].max(),
                        "profiles": len(data["time"]),
                        "minLatitude": np.nanmin(data["lat"]),
                        "maxLatitude": np.nanmax(data["lat"]),
                        "minLongitude": np.nanmin(data["lon"]),
                        "maxLongitude": np.nanmax(data["lon"]),
                        "group": next(("_".join(pair) for pair in PAIRS if float_id in pair), "singleton")})
    for pair in PAIRS:
        plot_pair(pair, data_by_id, args.output_dir)
    plot_event_timeline(args.output_dir / "bootstrap" / "all_candidate_events.csv", args.output_dir)
    pd.DataFrame(summary).to_csv(args.output_dir / "track_summary.csv", index=False)
    print(f"Wrote full-record figures and track summary to {args.output_dir}")


if __name__ == "__main__":
    main()
