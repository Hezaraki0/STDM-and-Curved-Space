"""Generate story-first APS Physical Review Letters vector figures (zero audit clutter)
directly from verified Stage-I and Stage-II JSON datasets.
"""
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_cache")

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent

BLUE = "#1B4F72"
TEAL = "#0E6655"
ORANGE = "#BA4A00"
RED = "#922B21"
GRAY = "#566573"

STYLE = {
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif", "Times New Roman"],
    "mathtext.fontset": "stix",
    "font.size": 8.5,
    "axes.labelsize": 8.8,
    "axes.titlesize": 8.8,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.2,
    "axes.linewidth": 0.65,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.8,
    "ytick.major.size": 2.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "axes.spines.top": True,
    "axes.spines.right": True,
    "legend.frameon": False,
    "savefig.facecolor": "white",
}


def fnum(val):
    if isinstance(val, dict):
        return complex(float(val["re"]), float(val["im"]))
    return float(val)


def build_fig1():
    d1 = json.loads((ROOT / "data/stdm_curved_2dcft/results.json").read_text())
    pd = d1["plot_data"]

    fig = Figure(figsize=(7.0, 3.45))
    gs = fig.add_gridspec(
        2, 2, left=0.082, right=0.908, bottom=0.125, top=0.955,
        wspace=0.28, hspace=0.42
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # (a) Curved causal diamond D_1 in dynamical metric III-b
    diam = np.asarray(pd["diamonds"]["IIIb"], dtype=float)
    t_arr, x_m, x_p = diam[:, 0], diam[:, 1], diam[:, 2]
    apex_x, apex_t = 0.5 * (x_m[-1] + x_p[-1]), t_arr[-1]
    ax_a.fill_betweenx(t_arr, x_m, x_p, color=TEAL, alpha=0.13, lw=0)
    ax_a.plot(apex_x - (apex_t - t_arr), t_arr, ls="--", lw=0.95, color=GRAY, label=r"Flat rays ($\pm 1$)")
    ax_a.plot(apex_x + (apex_t - t_arr), t_arr, ls="--", lw=0.95, color=GRAY)
    ax_a.plot(x_m, t_arr, lw=1.5, color=TEAL, label=r"Curved rays $\gamma_\pm$")
    ax_a.plot(x_p, t_arr, lw=1.5, color=TEAL)
    ax_a.plot([x_m[0], x_p[0]], [t_arr[0], t_arr[0]], lw=1.2, color=BLUE)
    ax_a.plot([x_m[0], x_p[0], apex_x], [t_arr[0], t_arr[0], apex_t], "o", ms=3.8, color=BLUE)
    ax_a.text(apex_x, 0.36 * apex_t, r"$\mathcal{D}_1$", color=TEAL, ha="center", fontsize=10.5)
    ax_a.text(apex_x + 0.08, apex_t - 0.05, r"$p_1$", color=BLUE, fontsize=8.5)
    ax_a.text(x_m[0] - 0.03, 0.11, r"$q_-$", color=BLUE, fontsize=8.0, ha="right")
    ax_a.text(x_p[0] + 0.03, 0.11, r"$q_+$", color=BLUE, fontsize=8.0, ha="left")
    ax_a.set_xlim(-1.32, 1.74)
    ax_a.set_ylim(-0.08, 1.32)
    ax_a.set_xlabel(r"Spatial coordinate $x$")
    ax_a.set_ylabel(r"Time $t$")
    ax_a.legend(loc="upper right", fontsize=6.9, handlelength=1.45)
    ax_a.text(0.035, 0.86, "(a)", transform=ax_a.transAxes, fontweight="bold")

    # (b) & (c) Light-cone crossing of Re S and Im S at beta = 0.05
    cone = np.asarray(pd["cone"], dtype=float)
    cone = cone[np.argsort(cone[:, 0])]
    xs, re_s, im_s = cone[:, 0], cone[:, 1], cone[:, 2]
    xl, xr = map(float, pd["bounds"])

    for ax in (ax_b, ax_c):
        ax.axvspan(xl, xr, color=TEAL, alpha=0.09, lw=0)
        ax.axvline(xl, color=TEAL, ls=":", lw=0.95)
        ax.axvline(xr, color=TEAL, ls=":", lw=0.95)
        ax.set_xlim(xs.min(), xs.max())

    ax_b.plot(xs, re_s, color=BLUE, lw=1.45)
    ax_b.set_xlabel(r"Later-slice endpoint $x_1$")
    ax_b.set_ylabel(r"$\mathrm{Re}\,S_{\mathrm{ST}}^{\mathrm{cov}}$")
    ax_b.text(0.5 * (xl + xr), 35.8, "Future timelike", color=TEAL, ha="center", fontsize=7.6)
    ax_b.text(0.035, 0.86, "(b)", transform=ax_b.transAxes, fontweight="bold")

    ax_c.plot(xs, im_s, color=ORANGE, lw=1.5)
    ax_c.set_xlabel(r"Later-slice endpoint $x_1$")
    ax_c.set_ylabel(r"$\mathrm{Im}\,S_{\mathrm{ST}}^{\mathrm{cov}}$")
    ax_c.set_yticks([-np.pi / 6, -np.pi / 12, 0.0])
    ax_c.set_yticklabels([r"$-\pi/6$", r"$-\pi/12$", r"$0$"])
    ax_c.set_ylim(-0.63, 0.14)
    ax_c.text(0.5 * (xl + xr), -0.14, "Causal cone", color=TEAL, ha="center", fontsize=7.5)
    ax_c.text(0.035, 0.85, "(c)", transform=ax_c.transAxes, fontweight="bold")

    # (d) Thermal growth vs exact temperature-invariant curvature plateau (right outer margin twinx)
    temp_rows = np.asarray(pd["temperature"], dtype=float)
    temp_rows = temp_rows[np.argsort(1.0 / temp_rows[:, 0])]
    T_vals = 1.0 / temp_rows[:, 0]
    S_raw = temp_rows[:, 1]
    rec1, rec2 = 1e3 * temp_rows[:, 2], 1e3 * temp_rows[:, 3]
    bulk1, bulk2 = 1e3 * temp_rows[:, 4], 1e3 * temp_rows[:, 5]

    ax_d_r = ax_d.twinx()
    l1, = ax_d.plot(T_vals, S_raw, "-o", color=BLUE, lw=1.35, ms=3.9, label=r"$\mathrm{Re}\,S_{\mathrm{ST}}^{\mathrm{cov}}$")
    ax_d_r.axhline(bulk1[0], color=TEAL, ls="--", lw=1.0)
    ax_d_r.axhline(bulk2[0], color=ORANGE, ls="--", lw=1.0)
    l2, = ax_d_r.plot(T_vals, rec1, "s", color=TEAL, mfc="white", mew=1.2, ms=4.2, label=r"$\Delta S^{\mathrm{rec,(1)}}$")
    l3, = ax_d_r.plot(T_vals, rec2, "^", color=ORANGE, mfc="white", mew=1.2, ms=4.5, label=r"$\Delta S^{\mathrm{rec,(2)}}$")

    ax_d.set_xlabel(r"Temperature $T = \beta^{-1}$")
    ax_d.set_ylabel(r"$\mathrm{Re}\,S_{\mathrm{ST}}^{\mathrm{cov}}$", color=BLUE)
    ax_d_r.set_ylabel(r"$10^{3}\,\Delta S^{\mathrm{rec}}$", color=TEAL)
    ax_d.tick_params(axis="y", colors=BLUE)
    ax_d_r.tick_params(axis="y", colors=TEAL)
    ax_d.set_xlim(0, 21.2)
    ax_d.set_ylim(0, 26.0)
    ax_d_r.set_ylim(4.0, 7.8)
    ax_d.legend([l1, l2, l3], [l1.get_label(), l2.get_label(), l3.get_label()],
                loc="upper left", bbox_to_anchor=(0.13, 0.99), fontsize=6.8, handlelength=1.3)
    ax_d.text(0.035, 0.86, "(d)", transform=ax_d.transAxes, fontweight="bold")

    fig.savefig(OUT / "fig1_thermal_curvature_distillation.pdf", format="pdf")


def build_fig2():
    d2 = json.loads((ROOT / "data/stdm_circle_4pt/results.json").read_text())

    fig = Figure(figsize=(7.0, 3.5))
    gs = fig.add_gridspec(
        2, 2, left=0.084, right=0.975, bottom=0.125, top=0.955,
        wspace=0.29, hspace=0.42
    )
    ax_a = fig.add_subplot(gs[0, 0])
    gs_b = gs[0, 1].subgridspec(2, 1, height_ratios=[1.45, 1.0], hspace=0.09)
    ax_b1 = fig.add_subplot(gs_b[0])
    ax_b2 = fig.add_subplot(gs_b[1], sharex=ax_b1)
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # (a) Circle BTZ saddle switch inside curved causal diamond
    main_btz = next(s for s in d2["A"]["samples"] if "trace" in s)
    diam = np.asarray([[float(r[0]), float(r[1]), float(r[2])] for r in main_btz["diamond"]])
    seam = np.asarray([[float(r[0]), float(r[1])] for r in main_btz["trace"]])
    t_d, xm_d, xp_d = diam[:, 0], diam[:, 1], diam[:, 2]
    t_s, x_s = seam[:, 0], seam[:, 1]

    x_seam_interp = np.interp(t_d, t_s, x_s, right=xp_d[-1])
    cut_mask = t_d <= t_s[-1]
    ax_a.fill_betweenx(t_d[cut_mask], xm_d[cut_mask], x_seam_interp[cut_mask], color=BLUE, alpha=0.13, lw=0)
    ax_a.fill_betweenx(t_d[~cut_mask], xm_d[~cut_mask], xp_d[~cut_mask], color=BLUE, alpha=0.13, lw=0)
    ax_a.fill_betweenx(t_d[cut_mask], x_seam_interp[cut_mask], xp_d[cut_mask], color=ORANGE, alpha=0.16, lw=0)

    ax_a.plot(xm_d, t_d, color=BLUE, lw=1.35)
    ax_a.plot(xp_d, t_d, color=BLUE, lw=1.35)
    ax_a.plot([xm_d[0], xp_d[0]], [0, 0], color=BLUE, lw=1.2)
    ax_a.plot(x_s, t_s, color=RED, lw=1.7, label=r"Seam $\gamma_{\mathrm{PT}}$")
    ax_a.plot([x_s[0], x_s[-1]], [t_s[0], t_s[-1]], "o", color=RED, ms=3.8)
    ax_a.text(3.876, 0.022, "Direct", color=BLUE, fontsize=7.8, ha="center")
    ax_a.text(3.922, 0.020, "Horizon\nwrap", color=ORANGE, fontsize=7.3, ha="center")
    ax_a.text(x_s[0] - 0.011, 0.006, r"$P_{\mathrm{in}}$", color=RED, fontsize=7.6)
    ax_a.text(x_s[-1] - 0.018, t_s[-1] - 0.004, r"$P_{\mathrm{out}}$", color=RED, fontsize=7.6)
    ax_a.set_xlim(3.842, 3.953)
    ax_a.set_ylim(-0.006, 0.114)
    ax_a.set_xlabel(r"Circle coordinate $x$ ($L=4$)")
    ax_a.set_ylabel(r"Time $t$")
    ax_a.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax_a.legend(loc="upper right", fontsize=7.1, handlelength=1.4)
    ax_a.text(0.035, 0.86, "(a)", transform=ax_a.transAxes, fontweight="bold")

    # (b) High-temperature four-point holographic saddle exchange & phase jump (zoomed cleanly around t_*)
    scan14 = next(s for s in d2["B"]["scans"] if s["model"] == "14")
    t_star = float(scan14["t_star"])
    rows_b = [r for r in sorted(scan14["samples"], key=lambda r: float(r["t"]))
              if 1.5672 <= float(r["t"]) <= 1.5810]
    ts = np.array([float(r["t"]) for r in rows_b])
    s_re = np.array([fnum(r["s"]).real for r in rows_b])
    t_re = np.array([fnum(r["cross"]).real for r in rows_b])
    sel_re = np.array([fnum(r["selected"]).real for r in rows_b])
    sel_im = np.array([fnum(r["selected"]).imag / np.pi for r in rows_b])

    ax_b1.plot(ts, s_re, "--", color=BLUE, lw=1.05, label=r"$s$ ($12|34$)")
    ax_b1.plot(ts, t_re, "--", color=ORANGE, lw=1.05, label=r"$t$ ($14|23$)")
    ax_b1.plot(ts, sel_re, "-", color="#17202A", lw=1.6, label="Dominant")
    ax_b1.axvline(t_star, color=GRAY, ls=":", lw=0.95)
    ax_b1.set_xlim(1.5672, 1.5810)
    ax_b1.set_ylim(49.82, 51.02)
    ax_b1.set_ylabel(r"$\mathrm{Re}\,S_4/c$")
    ax_b1.legend(loc="lower right", fontsize=6.7, ncol=3, columnspacing=0.65, handlelength=1.2)
    ax_b1.text(0.035, 0.77, "(b)", transform=ax_b1.transAxes, fontweight="bold")
    ax_b1.tick_params(labelbottom=False)

    ax_b2.step(ts, sel_im, where="post", color=RED, lw=1.5, label=r"$S_4$")
    ax_b2.axhline(0.0, color=TEAL, ls="--", lw=1.1, label=r"$S_4+I$")
    ax_b2.axvline(t_star, color=GRAY, ls=":", lw=0.95)
    ax_b2.set_ylabel(r"$\mathrm{Im}\,S/(\pi c)$")
    ax_b2.set_xlabel(r"Later-slice time $t_1$")
    ax_b2.set_yticks([-1.0 / 3.0, 0.0])
    ax_b2.set_yticklabels([r"$-1/3$", r"$0$"])
    ax_b2.set_ylim(-0.44, 0.13)
    ax_b2.set_xticks([1.568, 1.572, 1.576, 1.580])
    ax_b2.legend(loc="lower right", fontsize=6.8, ncol=2, handlelength=1.3)

    # (c) Compact boson vs Dirac fermion two-interval Lorentzian cross-ratio source
    bos_05 = [b for b in d2["boson"] if abs(float(b["beta"]) - 0.5) < 1e-9]
    for causal, color, lbl in [("spacelike", BLUE, "Boson (spacelike)"),
                               ("timelike", ORANGE, "Boson (timelike)")]:
        sub = sorted([b for b in bos_05 if b["causal"] == causal], key=lambda x: float(x["lut"]))
        luts = [float(b["lut"]) for b in sub]
        vals_rho0 = [1e6 * abs(fnum(b["rows"][0]["delta"])) for b in sub]
        vals_rho25 = [1e6 * abs(fnum(b["rows"][2]["delta"])) for b in sub]
        ax_c.plot(luts, vals_rho0, "-o", color=color, lw=1.3, ms=4.5, mfc="white", mew=1.2, label=lbl)
        ax_c.plot(luts, vals_rho25, "+", color=color, ms=4.8, mew=1.1)

    ax_c.axhline(0.0, color=TEAL, ls="--", lw=1.25, label="Dirac fermion")
    ax_c.axvline(1.0, color=GRAY, ls=":", lw=0.85)
    ax_c.text(1.05, 19.0, r"Self-dual $\eta_{\mathrm{Lut}}=1$", color=GRAY, fontsize=7.2)
    ax_c.set_xlabel(r"Compactification parameter $\eta_{\mathrm{Lut}}$")
    ax_c.set_ylabel(r"$10^{6}\,|\Delta_{\times}^{(2)}|$")
    ax_c.set_xlim(0.35, 2.65)
    ax_c.set_ylim(-4.0, 61.0)
    ax_c.legend(loc="upper right", fontsize=6.8, handlelength=1.4)
    ax_c.text(0.035, 0.86, "(c)", transform=ax_c.transAxes, fontweight="bold")

    # (d) Universal mutual-information curvature recovery across all three CFT families
    holo_pts = [(abs(float(r["bulk"])), abs(fnum(r["compensated"]))) for r in d2["B"]["samples"]]
    dirac_pts = [(abs(float(r["curvature"])), abs(fnum(r["compens_rec"]))) for r in d2["Dirac"]["extrapolated"]]
    boson_pts = [(abs(float(q["curvature"])), abs(fnum(q["compensated"])))
                 for b in d2["boson"] for q in b["rows"] if float(q["rho"]) > 0]

    grid_line = np.logspace(-6.3, -0.7, 50)
    ax_d.plot(grid_line, grid_line, "--", color=GRAY, lw=1.05, label=r"Exact curvature")
    hx, hy = zip(*holo_pts)
    dx, dy = zip(*dirac_pts)
    bx, by = zip(*boson_pts)
    ax_d.scatter(bx, by, s=16, marker="o", facecolors="none", edgecolors=TEAL, linewidths=1.0, label="Compact boson")
    ax_d.scatter(dx, dy, s=16, marker="D", facecolors="none", edgecolors=BLUE, linewidths=1.0, label="Dirac fermion")
    ax_d.scatter(hx, hy, s=18, marker="s", facecolors="none", edgecolors=ORANGE, linewidths=1.0, label="Holographic")

    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlim(5e-7, 2e-1)
    ax_d.set_ylim(5e-7, 2e-1)
    ax_d.set_xticks([1e-6, 1e-4, 1e-2])
    ax_d.set_yticks([1e-6, 1e-4, 1e-2])
    ax_d.set_xlabel(r"$\left|(K_n/4)\int_{\mathcal{D}} R\,dA_g\right|$")
    ax_d.set_ylabel(r"$\left|\Delta^{\mathrm{rec}}(S_n^{\mathrm{4pt}} + I_n)\right|$")
    ax_d.legend(loc="upper left", fontsize=6.7, handlelength=1.3, scatterpoints=1)
    ax_d.text(0.88, 0.10, "(d)", transform=ax_d.transAxes, fontweight="bold")

    fig.savefig(OUT / "fig2_creases_and_cft_dichotomy.pdf", format="pdf")


if __name__ == "__main__":
    with mpl.rc_context(STYLE):
        build_fig1()
        build_fig2()
    print("Regenerated both polished PRL figures successfully.")
