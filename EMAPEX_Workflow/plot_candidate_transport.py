"""Estimate partial-depth, wind-relative transport for every candidate event."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from plot_candidate_events import DEFAULT_INPUT, DEFAULT_OUTPUT, event_arrays

TOP, BOTTOM = 10.0, 100.0


def mean_finite(values):
    good = np.isfinite(values)
    count = good.sum(axis=0)
    mean = np.divide(np.where(good, values, 0).sum(axis=0), count,
                     out=np.full(values.shape[1], np.nan), where=count > 0)
    return mean, count


def integrate_event(depth, along, right, coverage):
    i0 = int(np.argmin(abs(depth - TOP)))
    i1 = int(np.argmin(abs(depth - BOTTOM)))
    z = depth[i0:i1+1]
    a = along[:, i0:i1+1]
    r = right[:, i0:i1+1]
    count = coverage[i0:i1+1]
    ma, _ = mean_finite(a)
    mr, _ = mean_finite(r)
    reason = None
    if abs(z[0] - TOP) > 1.01 or abs(z[-1] - BOTTOM) > 1.01:
        reason = "10 m or 100 m endpoint is absent"
    elif np.max(np.diff(z)) > 3.01:
        reason = "depth grid has a gap larger than 3 m"
    elif (count < 2).any():
        reason = "fewer than two valid profiles at some depths"
    elif not (np.isfinite(ma).all() and np.isfinite(mr).all()):
        reason = "mean component missing at some depths"
    if reason:
        return z, ma, mr, count, None, None, reason
    dz = np.diff(z)
    cumulative_a = np.r_[0., np.cumsum((ma[:-1]+ma[1:])*dz/2)]
    cumulative_r = np.r_[0., np.cumsum((mr[:-1]+mr[1:])*dz/2)]
    individual = []
    for aa, rr in zip(a, r):
        if np.isfinite(aa).all() and np.isfinite(rr).all():
            individual.append((np.sum((aa[:-1]+aa[1:])*dz/2),
                               np.sum((rr[:-1]+rr[1:])*dz/2)))
    return z, ma, mr, count, (cumulative_a, cumulative_r), np.asarray(individual).reshape(-1, 2), None


def make_figure(number, event, rows, dataset, output):
    depth, along, right, coverage = event_arrays(dataset, rows)
    z, ma, mr, count, cumulative, individual, reason = integrate_event(depth, along, right, coverage)
    fig, axes = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    profile_ax, coverage_ax = axes[0]
    cumulative_ax, vector_ax = axes[1]

    profile_ax.plot(ma, z, lw=2, color="#17688d", label="Along stress")
    profile_ax.plot(mr, z, lw=2, color="#c67624", label="Right of stress")
    profile_ax.axvline(0, color=".5", lw=.8)
    profile_ax.set(xlabel="Event-mean velocity relative to 100 m (m s$^{-1}$)",
                   ylabel="Depth (m)", title="Mean velocity contributions")
    profile_ax.set_ylim(BOTTOM, TOP)
    profile_ax.grid(alpha=.2)
    profile_ax.legend(fontsize=8)

    coverage_ax.plot(count, z, color="#347d68", lw=2)
    coverage_ax.axvline(2, color=".5", ls="--", lw=.8, label="Minimum for integration")
    coverage_ax.set(xlabel="Profiles with both components", ylabel="Depth (m)",
                    title="Coverage across integration interval")
    coverage_ax.set_xlim(0, max(len(rows)+.5, 3.5))
    coverage_ax.set_ylim(BOTTOM, TOP)
    coverage_ax.grid(alpha=.2)
    coverage_ax.legend(fontsize=8)

    start = pd.Timestamp(event.startUTC)
    filename = f"{number:03d}_{start:%Y%m%dT%H%M}_{event.floatId}_transport.png"
    if reason is None:
        ca, cr = cumulative
        ta, tr = float(ca[-1]), float(cr[-1])
        magnitude = float(np.hypot(ta, tr))
        angle = float(np.degrees(np.arctan2(tr, ta)))
        cumulative_ax.plot(ca, z, color="#17688d", lw=2, label="Along stress")
        cumulative_ax.plot(cr, z, color="#c67624", lw=2, label="Right of stress")
        cumulative_ax.axvline(0, color=".5", lw=.8)
        cumulative_ax.set(xlabel="Cumulative transport per unit width (m² s$^{-1}$)",
                          ylabel="Depth (m)", title="Integrated mean velocity from 10 m")
        cumulative_ax.set_ylim(BOTTOM, TOP)
        cumulative_ax.grid(alpha=.2)
        cumulative_ax.legend(fontsize=8)

        if len(individual):
            vector_ax.scatter(individual[:, 0], individual[:, 1], color=".65", s=20,
                              alpha=.7, label=f"Complete individual profiles (n={len(individual)})")
        vector_ax.quiver(0, 0, ta, tr, angles="xy", scale_units="xy", scale=1,
                         color="#b33c33", width=.012, label="Integrated event-mean vector")
        span = max(abs(ta), abs(tr), .05) * 1.25
        vector_ax.set_xlim(-span, span)
        vector_ax.set_ylim(-span, span)
        vector_ax.set_aspect("equal", adjustable="box")
        vector_ax.axhline(0, color=".6", lw=.8)
        vector_ax.axvline(0, color=".6", lw=.8)
        vector_ax.set(xlabel="Along-stress transport (m² s$^{-1}$)",
                      ylabel="Right-of-stress transport (m² s$^{-1}$)",
                      title=f"10–100 m vector: {magnitude:.2f} m² s$^{{-1}}$, {angle:+.0f}° from stress")
        vector_ax.grid(alpha=.2)
        vector_ax.legend(fontsize=8, loc="best")
    else:
        for ax in (cumulative_ax, vector_ax):
            ax.axis("off")
            ax.text(.5, .5, f"Transport withheld:\n{reason}", ha="center", va="center",
                    transform=ax.transAxes, fontsize=12)
        ta = tr = magnitude = angle = np.nan

    fig.suptitle(
        f"Candidate {number:03d} | {event.floatId} | {start:%Y-%m-%d %H:%M} UTC\n"
        "Exploratory 10–100 m wind-relative volume transport per unit width; 100 m velocity reference",
        fontsize=13)
    fig.savefig(output/filename, dpi=145)
    plt.close(fig)
    return dict(eventNumber=number, floatId=event.floatId, startUTC=event.startUTC,
                endUTC=event.endUTC, selectedProfiles=len(rows), integrationTopM=TOP,
                integrationBottomM=BOTTOM, minimumDepthCoverage=int(count.min()),
                completeIndividualProfiles=0 if individual is None else len(individual),
                transportAlongM2S=ta, transportRightM2S=tr, transportMagnitudeM2S=magnitude,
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
    inventory = []
    for float_id, subset in events.groupby("floatId", sort=False):
        with xr.open_dataset(args.input_dir/f"{float_id}_processed.nc") as source:
            dataset = source[["uQC", "vQC"]].load()
        candidate = profiles[(profiles.floatId == float_id) & profiles.strongWind]
        for index, event in subset.iterrows():
            start, end = pd.Timestamp(event.startUTC), pd.Timestamp(event.endUTC)
            rows = candidate[(candidate.when >= start) & (candidate.when <= end)].sort_values("when")
            if len(rows) != event.profiles:
                raise ValueError(f"{float_id} {start}: profile count mismatch")
            result = make_figure(index+1, event, rows, dataset, args.output_dir)
            inventory.append(result)
            print(f"{index+1:03d}/{len(events)} {result['status']}", flush=True)
    table = pd.DataFrame(inventory).sort_values("eventNumber")
    table.to_csv(args.output_dir/"transport_index.csv", index=False)
    (args.output_dir/"TRANSPORT_README.md").write_text(
        "# Event transport figures\n\n"
        "Each `*_transport.png` integrates the event-mean QC velocity difference relative to "
        "100 m, rotated into each profile's 24-hour stress direction. The fixed interval is "
        "10–100 m. Trapezoidal integration produces **volume transport per unit horizontal "
        "width** in m²/s. Along-stress is the plot's horizontal vector component; positive "
        "right-of-stress is its vertical component. The angle is positive toward the right "
        "of the stress vector. Each depth needs both velocity components from at least two "
        "profiles, with no depth-grid gap over 3 m. A PNG is still written if the estimate "
        "is withheld; `transport_index.csv` gives the reason. Gray points show individual "
        "profile transports only when a profile is complete over the whole interval. "
        "The event-mean integral can combine different contributing profiles by depth. "
        "No surface 0–10 m contribution, uncertainty interval, geostrophic-shear correction, "
        "near-inertial separation, or wave correction is included. This is a partial-depth "
        "diagnostic, not full Ekman transport or a detection of an Ekman spiral.\n",
        encoding="utf-8")
    print(f"Wrote {len(table)} transport PNGs; estimated {(table.status == 'estimated').sum()} vectors.")


if __name__ == "__main__":
    main()
