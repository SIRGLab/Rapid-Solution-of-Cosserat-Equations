"""Figures from the C++ simulation output.

    python scripts/plot_results.py [results_dir]
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RES = Path(sys.argv[1] if len(sys.argv) > 1 else "results")
FIG = RES / "figures"
FIG.mkdir(parents=True, exist_ok=True)

INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
METHODS = [("observer", "Observer", "#257de0"), ("levenberg_marquardt", "Levenberg–Marquardt", "#00b894"),
           ("quasi_newton", "Quasi-Newton (BFGS)", "#f47230"), ("nelder_mead", "Nelder–Mead", "#6a4ce2")]
plt.rcParams.update({
    "font.size": 13, "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold",
    "axes.titlesize": 15, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 160,
    "legend.frameon": False,
})

tr = np.genfromtxt(RES / "trajectory.csv", delimiter=",", names=True)
sh = np.genfromtxt(RES / "shapes.csv", delimiter=",", names=True)
metrics = json.loads((RES / "metrics.json").read_text())
t = tr["t"]
t_conv = metrics["main"]["observer_convergence_s"]


def style3d(ax):
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor("#f6f6f6")
        axis.pane.set_edgecolor(GRID)
        axis._axinfo["grid"]["color"] = GRID
    ax.set_xlabel("x [mm]", labelpad=8)
    ax.set_ylabel("y [mm]", labelpad=8)
    ax.set_zlabel("z [mm]", labelpad=8)


def panel_rod(ax):
    times = np.unique(sh["t"])
    for k, ts in enumerate(times):
        m = sh["t"] == ts
        a = 0.25 + 0.75 * k / (len(times) - 1)
        ax.plot(1e3 * sh["x"][m], 1e3 * sh["y"][m], 1e3 * sh["z"][m], color=INK, lw=3.2, alpha=a,
                solid_capstyle="round", label="rod (every 1 s)" if k == len(times) - 1 else None)
    ax.plot(1e3 * tr["ref_x"], 1e3 * tr["ref_y"], 1e3 * tr["ref_z"], color="#f2a600", lw=7, alpha=0.55,
            label="tip, exact BVP solution")
    k0 = int(np.searchsorted(t, t_conv))  # the transient is shown in the error plot
    ax.plot(1e3 * tr["observer_x"][k0:], 1e3 * tr["observer_y"][k0:], 1e3 * tr["observer_z"][k0:], color="#257de0",
            lw=2.2, label="tip, observer")
    style3d(ax)
    ax.view_init(elev=24, azim=-50)


def panel_tip_error(ax, zoom=True):
    e = 1e3 * tr["observer_tip_err"]
    ax.semilogy(t, np.maximum(e, 1e-4), color="#257de0", lw=2.4)
    ax.axvline(t_conv, color=INK2, ls="--", lw=1.6)
    ax.text(t_conv + 0.15, 30, f"converged\nin {t_conv:.2f} s", color=INK, fontsize=12)
    ax.set_xlabel("time [s]")
    ax.set_ylabel("tip error [mm]")
    ax.set_title("Observer vs. exact solution")
    ax.grid(color=GRID, which="major")
    ax.set_ylim(1e-3, 300)


def panel_time(ax):
    data = [1e6 * tr[f"{k}_time"] for k, _, _ in METHODS]
    bp = ax.boxplot(data, orientation="horizontal", widths=0.6, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=2.2), whiskerprops=dict(color=INK2, lw=1.6),
                    capprops=dict(color=INK2, lw=1.6))
    for patch, (_, _, c) in zip(bp["boxes"], METHODS):
        patch.set_facecolor(c)
        patch.set_edgecolor(c)
    ax.set_xscale("log")
    ax.set_yticks(range(1, len(METHODS) + 1), [n for _, n, _ in METHODS])
    ax.invert_yaxis()
    ax.set_xlabel("time per sample [µs]")
    ax.set_title("Computation time")
    ax.grid(axis="x", color=GRID, which="both")
    ax.set_axisbelow(True)
    t_obs = metrics["main"]["observer"]["time_mean_s"]
    for i, (k, _, _) in enumerate(METHODS[1:], start=2):
        ratio = metrics["main"][k]["time_mean_s"] / t_obs
        ax.text(1.6 * 1e6 * np.percentile(tr[f"{k}_time"], 95), i, f"{ratio:.0f}× slower", va="center",
                fontsize=12, color=INK)
    ax.set_xlim(None, 1e6 * np.percentile(tr["nelder_mead_time"], 99) * 8)


# ---------------- hero ----------------
fig = plt.figure(figsize=(17, 6.2))
gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.0], hspace=0.65, wspace=0.0, left=0.0, right=0.98,
                      top=0.9, bottom=0.1)
ax = fig.add_subplot(gs[:, 0], projection="3d")
panel_rod(ax)
ax.set_title("Pre-curved rod pushed, rotated and loaded at the tip")
ax.legend(loc="upper left", fontsize=12, bbox_to_anchor=(0.0, 0.98))
inner = gs[0, 1].subgridspec(1, 2, width_ratios=[0.12, 1])
panel_tip_error(fig.add_subplot(inner[0, 1]))
inner = gs[1, 1].subgridspec(1, 2, width_ratios=[0.12, 1])
panel_time(fig.add_subplot(inner[0, 1]))
fig.savefig(FIG / "hero.png")
plt.close(fig)

# ---------------- Fig. 3: trajectory and tip error ----------------
fig = plt.figure(figsize=(15, 6))
ax = fig.add_subplot(1, 2, 1, projection="3d")
panel_rod(ax)
ax.legend(loc="upper left", fontsize=12)
ax.set_title("Rod shape and tip trajectory")
ax = fig.add_subplot(1, 2, 2)
for k, n, c in METHODS[1:]:
    ax.plot(t, 1e3 * tr[f"{k}_tip_err"], color=c, lw=1.8, label=n)
ax.plot(t, 1e3 * tr["observer_tip_err"], color="#257de0", lw=2.6, label="Observer")
ax.set_ylim(0, 1.2)
ax.set_xlabel("time [s]")
ax.set_ylabel("tip error vs. exact solution [mm]")
ax.set_title("Tip position error")
ax.grid(color=GRID)
ax.legend(loc="upper right")
fig.tight_layout()
fig.savefig(FIG / "trajectory.png")
plt.close(fig)

# ---------------- Fig. 4: boundary-condition error and computation time ----------------
fig, axs = plt.subplots(1, 2, figsize=(15, 5.2))
ax = axs[0]
for k, n, c in METHODS[1:]:
    ax.plot(np.arange(len(t)), tr[f"{k}_eps"], color=c, lw=1.6, label=n)
ax.plot(np.arange(len(t)), tr["observer_eps"], color="#257de0", lw=2.4, label="Observer")
ax.set_ylim(0, 0.12)
ax.set_xlabel("sample")
ax.set_ylabel(r"$\|u(\ell+\beta) - u^*\|$  [m$^{-1}$]")
ax.set_title("Boundary-condition error (2c)")
ax.grid(color=GRID)
ax.legend(loc="upper right", fontsize=12)
panel_time(axs[1])
fig.tight_layout()
fig.savefig(FIG / "accuracy_time.png")
plt.close(fig)

# ---------------- Table II: 20 runs ----------------
t2 = np.genfromtxt(RES / "table2.csv", delimiter=",", names=True)
fig, axs = plt.subplots(1, 2, figsize=(15, 4.8))
x = np.arange(len(t2))
w = 0.2
for i, (k, n, c) in enumerate(METHODS):
    axs[0].bar(x + (i - 1.5) * w, 1e6 * t2[f"{k}_time_mean"], w * 0.95, color=c, label=n)
axs[0].set_yscale("log")
axs[0].set_xlabel("simulation run")
axs[0].set_ylabel("mean time per sample [µs]")
axs[0].set_title("Computation time, 20 rods and motions")
axs[0].set_xticks(x[::2], [str(v + 1) for v in x[::2]])
axs[0].grid(axis="y", color=GRID, which="both")
axs[0].set_axisbelow(True)
axs[0].legend(ncol=2, fontsize=11, loc="upper left", bbox_to_anchor=(0, 1.02))
axs[0].set_ylim(1, 2e4)
axs[1].bar(x, 1e3 * t2["observer_tip_err_mean"], 0.7, color="#257de0")
axs[1].set_xlabel("simulation run")
axs[1].set_ylabel("observer tip error [mm]")
axs[1].set_title("Observer accuracy, 20 rods and motions")
axs[1].set_xticks(x[::2], [str(v + 1) for v in x[::2]])
axs[1].grid(axis="y", color=GRID)
axs[1].set_axisbelow(True)
fig.tight_layout()
fig.savefig(FIG / "table2.png")
plt.close(fig)
print("figures written to", FIG)
