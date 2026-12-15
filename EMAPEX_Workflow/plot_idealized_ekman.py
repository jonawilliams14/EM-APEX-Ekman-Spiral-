"""Create a textbook Ekman-spiral reference figure alongside event figures."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "output" / "Candidate Events2"


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    wind_10m = 10.0  # m/s; candidate-event strong-wind median is about 10.14 m/s
    rho_air, drag, rho_water = 1.225, 0.0013, 1025.0
    latitude_deg, decay_m = 40.0, 50.0
    coriolis = 2 * 7.2921159e-5 * np.sin(np.deg2rad(latitude_deg))
    stress = rho_air * drag * wind_10m**2
    viscosity = coriolis * decay_m**2 / 2
    surface_speed = np.sqrt(2) * stress / (rho_water * coriolis * decay_m)

    depth = np.arange(0., 201., 1.)
    theta = np.pi/4 + depth/decay_m
    speed = surface_speed * np.exp(-depth/decay_m)
    along_true = speed * np.cos(theta)
    right_true = speed * np.sin(theta)
    ref = int(np.argmin(abs(depth-100)))
    along_rel = along_true - along_true[ref]
    right_rel = right_true - right_true[ref]
    interval = (depth >= 10) & (depth <= 100)
    z = depth[interval]
    dz = np.diff(z)
    ta = float(np.sum((along_rel[interval][:-1]+along_rel[interval][1:])*dz/2))
    tr = float(np.sum((right_rel[interval][:-1]+right_rel[interval][1:])*dz/2))
    full = stress/(rho_water*coriolis)

    fig, axes = plt.subplots(2, 2, figsize=(13, 10), constrained_layout=True)
    profile_ax, forcing_ax = axes[0]
    hodograph_ax, vector_ax = axes[1]

    profile_ax.axhspan(10, 100, color="#dcebdc", alpha=.35,
                       label="10–100 m integration")
    profile_ax.plot(along_rel, depth, color="#17688d", lw=2,
                    label="Along wind, relative to 100 m")
    profile_ax.plot(right_rel, depth, color="#c67624", lw=2,
                    label="Right of wind, relative to 100 m")
    profile_ax.plot(along_true, depth, color="#17688d", ls="--", alpha=.45,
                    label="True ideal along-wind flow")
    profile_ax.plot(right_true, depth, color="#c67624", ls="--", alpha=.45,
                    label="True ideal right-wind flow")
    profile_ax.axvline(0, color=".5", lw=.8)
    profile_ax.set(xlabel="Wind-relative velocity (m s$^{-1}$)", ylabel="Depth (m)",
                   title="Ideal velocity components; 100 m reference")
    profile_ax.set_ylim(200, 0)
    profile_ax.grid(alpha=.2)
    profile_ax.legend(fontsize=7)

    forcing_ax.set_xlim(-.15, 1.15)
    forcing_ax.set_ylim(-.15, 1.15)
    forcing_ax.annotate("", xy=(.95, 0), xytext=(0, 0),
                        arrowprops=dict(arrowstyle="-|>", lw=3, color="#17688d"))
    forcing_ax.text(.95, .06, "10 m wind: 10 m s⁻¹", color="#17688d", ha="right")
    forcing_ax.annotate("", xy=(.55, .55), xytext=(0, 0),
                        arrowprops=dict(arrowstyle="-|>", lw=3, color="#c67624"))
    forcing_ax.text(.57, .59, "Surface current: 45° right", color="#c67624")
    forcing_ax.annotate("", xy=(0, 1), xytext=(0, 0),
                        arrowprops=dict(arrowstyle="-|>", lw=3, color="#347d68"))
    forcing_ax.text(.05, 1.0, "Full-depth transport: 90° right", color="#347d68", va="top")
    forcing_ax.set(xlabel="Along wind", ylabel="Right of wind",
                   title="Idealized steady forcing (schematic; no float track)")
    forcing_ax.set_aspect("equal", adjustable="box")
    forcing_ax.grid(alpha=.2)

    hodograph_ax.plot(along_true, right_true, color=".5", ls="--", lw=1.2,
                      label="True ideal spiral")
    hodograph_ax.plot(along_rel, right_rel, color=".65", lw=1,
                      label="100 m-referenced spiral")
    points = hodograph_ax.scatter(along_rel, right_rel, c=depth,
                                  cmap="viridis_r", s=16, zorder=3)
    for target in (0, 10, 50, 100, 200):
        i = int(target)
        hodograph_ax.annotate(f"{target} m", (along_rel[i], right_rel[i]),
                              xytext=(5, 3), textcoords="offset points", fontsize=8)
    hodograph_ax.axhline(0, color=".6", lw=.8)
    hodograph_ax.axvline(0, color=".6", lw=.8)
    hodograph_ax.set(xlabel="Along-wind velocity (m s$^{-1}$)",
                      ylabel="Right-of-wind velocity (m s$^{-1}$)",
                      title="Perfect spiral viewed through 100 m reference")
    hodograph_ax.grid(alpha=.2)
    hodograph_ax.legend(fontsize=8)
    fig.colorbar(points, ax=hodograph_ax, label="Depth (m)")

    vector_ax.quiver(0, 0, ta, tr, angles="xy", scale_units="xy", scale=1,
                     color="#b33c33", width=.012,
                     label=f"Analysis-style 10–100 m vector ({np.hypot(ta,tr):.2f} m² s$^{{-1}}$)")
    vector_ax.quiver(0, 0, 0, full, angles="xy", scale_units="xy", scale=1,
                     color="#347d68", width=.009,
                     label=f"True 0–∞ Ekman transport ({full:.2f} m² s$^{{-1}}$)")
    span = max(abs(ta), abs(tr), full)*1.25
    vector_ax.set_xlim(-span, span)
    vector_ax.set_ylim(-span, span)
    vector_ax.set_aspect("equal", adjustable="box")
    vector_ax.axhline(0, color=".6", lw=.8)
    vector_ax.axvline(0, color=".6", lw=.8)
    vector_ax.set(xlabel="Along-wind transport (m² s$^{-1}$)",
                  ylabel="Right-of-wind transport (m² s$^{-1}$)",
                  title="Depth-integrated volume transport per unit width")
    vector_ax.grid(alpha=.2)
    vector_ax.legend(fontsize=8, loc="best")

    fig.suptitle(
        "Idealized Northern Hemisphere Ekman spiral | steady eastward 10 m wind = 10 m s$^{-1}$\n"
        f"40°N; stress = {stress:.3f} N m$^{{-2}}$; e-folding depth = {decay_m:.0f} m; "
        f"surface speed = {100*surface_speed:.1f} cm s$^{{-1}}$; constant eddy viscosity = {viscosity:.3f} m² s$^{{-1}}$",
        fontsize=13)
    image_path = OUTPUT / "000_idealized_ekman_spiral.png"
    fig.savefig(image_path, dpi=150)
    plt.close(fig)

    note = (
        "# Idealized Ekman reference figure\n\n"
        "`000_idealized_ekman_spiral.png` is a textbook steady, constant-viscosity "
        "Northern Hemisphere solution for a 10 m/s eastward wind at 40°N. "
        "The event-candidate strong-wind median in the local match is 10.14 m/s, so 10 m/s "
        "is a representative rounded forcing. Stress uses the workflow's fixed "
        "air density 1.225 kg/m³ and drag coefficient 0.0013. Water density is 1025 kg/m³, "
        "and the chosen e-folding depth is 50 m. The true surface current is 45° right of "
        "the wind, and the full-depth transport is 90° right. Solid velocity curves and the "
        "colored hodograph show the ideal current after subtracting its 100 m velocity, "
        "as done for event figures; dashed curves show the true ideal current. The red "
        "vector integrates this 100 m-referenced current only over 10–100 m. The green "
        "vector is the analytical full-depth Ekman transport. The difference illustrates "
        "the effect of a reference depth and a partial integration range. The forcing panel "
        "is schematic and does not represent a float track.\n\n"
        "Ideal profile: speed(z) = U₀ exp(-z/D), direction = 45° + z/D to the right; "
        "U₀ = √2 τ/(ρ f D), D = 50 m, and full transport = τ/(ρ f).\n\n"
        "Background: https://talleylab.ucsd.edu/ltalley/sio210/DPO/TALLEY_DPO_ch_s7.pdf\n"
    )
    (OUTPUT / "IDEALIZED_README.md").write_text(note, encoding="utf-8")
    print(image_path)
    print(f"partial reference-based vector=({ta:.3f}, {tr:.3f}) m²/s; full ideal rightward transport={full:.3f} m²/s")


if __name__ == "__main__":
    main()
