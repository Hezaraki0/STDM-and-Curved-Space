"""Vector figures from verify_quench_stdm.py. All physics data are inputs."""
import os
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_cache")

from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, NullLocator

INK, GRAY, PALE = "#182F42", "#526776", "#D7E1E6"
BLUE, TEAL, ORANGE = "#22558E", "#00776D", "#B54A1C"
PROTOCOLS = [("Istar", "I*", "Flat control", BLUE),
             ("II", "II", "Static velocities", ORANGE),
             ("IIIb", "III-b", "Dynamic metric", TEAL)]

STYLE = {
    "pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans",
    "font.size": 8.5, "axes.labelsize": 9.0, "mathtext.fontset": "dejavusans",
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GRAY,
    "xtick.color": GRAY, "ytick.color": GRAY, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .65,
    "axes.axisbelow": True, "grid.color": PALE, "grid.linewidth": .50,
    "legend.fontsize": 7.7, "legend.frameon": False, "legend.borderaxespad": .15,
    "legend.handlelength": 1.8, "legend.handletextpad": .45,
    "legend.columnspacing": 1.2, "lines.solid_capstyle": "round",
    "savefig.facecolor": "white", "axes.formatter.useoffset": False,
}


def _cols(rows):
    a = np.asarray(rows, dtype=float)
    if a.ndim != 2 or not np.isfinite(a).all():
        raise ValueError("Non-finite or incomplete plot data")
    return a[np.argsort(a[:, 0])].T


def _header(fig, title, caption):
    fig.text(.028, .965, title, fontsize=12.4, weight="bold", va="top")
    fig.text(.029, .904, caption, color=GRAY, va="top", fontsize=8.4)
    fig.add_artist(Line2D([.028, .976], [.855, .855], transform=fig.transFigure,
                          lw=.8, color=PALE))


def _panel(ax, label, title):
    ax.set_title(f"({label})  {title}", fontsize=9.0, fontweight="bold",
                 loc="left", pad=7, color=INK)
    ax.grid(axis="y")


def _thermal(data):
    fig = Figure(figsize=(7.85, 5.2))
    raw, cone, rec, phase = fig.subplots(2, 2).flat
    fig.subplots_adjust(left=.095, right=.972, bottom=.112, top=.765,
                        hspace=.58, wspace=.30)
    context = ["III-b", "$c=n=1$"]
    if "points" in data:
        t0, x0, t1, x1 = map(float, data["points"])
        context.extend([rf"$p_0=({t0:g},{x0:g})$",
                        rf"$t_1={t1:g}$", rf"$x_1={x1:g}$ in (a,c)"])
    if "cutoffs" in data:
        a0, a1 = map(float, data["cutoffs"])
        context.append(rf"$a_0=a_1={a0:g}$" if a0 == a1
                       else rf"$(a_0,a_1)=({a0:g},{a1:g})$")
    _header(fig, "Thermal growth and curvature recovery", "    |    ".join(context))

    beta, entropy, s1, s2, b1, b2 = _cols(data["temperature"])
    temp = 1 / beta
    _panel(raw, "a", "Two-time entropy")
    raw.plot(temp, entropy, "-", color=BLUE, lw=1.5, marker="o",
             ms=5.9, mec="white", mew=.8)
    raw.yaxis.set_major_locator(MaxNLocator(nbins=5))
    raw.set_ylabel(r"$\mathrm{Re}\,S_{\mathrm{ST}}^{\mathrm{cov}}$")
    raw.set_ylim(bottom=min(0., raw.get_ylim()[0]))
    _panel(rec, "c", "Reconstruction residual")
    for ax in (raw, rec):
        ax.set_xlim(0, temp.max()*1.04)
        ax.set_xticks([0, 5, 10, 15, 20])
    rec.set_xlabel(r"Temperature  $\beta^{-1}$")
    # Lines are the independently integrated bulk terms. Each Cauchy
    # reconstruction uses the original regulated boundary integrals.
    plateau = np.r_[s1, s2, b1, b2]
    scale = 1000
    for term, bulk, marker, name, color in [(s1, b1, "o", "Single", TEAL),
                                            (s2, b2, "s", "Double", ORANGE)]:
        rec.plot(temp, scale*bulk, ls="--", lw=1.25, c=GRAY)
        rec.plot(temp, scale*term, ls="none", marker=marker, ms=5.0,
                 mfc="white", mec=color, mew=1.3, label=name)
    rec.plot([], [], ls="--", c=GRAY, lw=1.25, label=r"$\int R\,dA\,/\,24$")
    rec.legend(loc="upper center", ncols=3, bbox_to_anchor=(.5, 1.04))
    rec.set_ylabel(r"$10^3\,\mathrm{Re}\,\Delta S^{\mathrm{rec}}$")
    low, high = scale*min(plateau), scale*max(plateau)
    pad = max(high-low, .3*max(abs(low), abs(high)))
    rec.set_ylim(low-.28*pad, high+.70*pad)
    rec.yaxis.set_major_locator(MaxNLocator(nbins=5))

    x, real, imag = _cols(data["cone"])
    xl, xr = map(float, data["bounds"])
    _panel(cone, "b", r"Light-cone crossing at $\beta=0.05$")
    _panel(phase, "d", "Anti-time-ordered phase")
    for ax in (cone, phase):
        ax.set_xlim(x.min(), x.max())
        ax.axvspan(xl, xr, color=TEAL, lw=0., alpha=.075)
        for u in (xl, xr):
            ax.axvline(u, color=TEAL, lw=.85, ls=(0, (3, 3)))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    cone.plot(x, real, color=BLUE, lw=1.45)
    cone.text((xl+xr)/2, .89, "Timelike", transform=cone.get_xaxis_transform(),
              ha="center", va="center", color=TEAL, fontsize=8)
    cone.set_ylabel(r"$\mathrm{Re}\,S_{\mathrm{ST}}^{\mathrm{cov}}$")
    cone.yaxis.set_major_locator(MaxNLocator(nbins=5))
    phase.plot(x, imag, color=ORANGE, lw=1.5)
    phase.set_xlabel(r"Later endpoint  $x_1$")
    phase.set_ylabel(r"$\mathrm{Im}\,S_{\mathrm{ST}}^{\mathrm{cov}}$")
    phase.set_yticks([-np.pi/6, -np.pi/12, 0],
                     [r"$-\pi/6$", r"$-\pi/12$", "0"])
    phase.set_ylim(-.61, .08)
    if "cone_eps" in data:
        p = float(data["cone_eps"])
        mant, exp = f"{p:.4e}".split("e")
        eps_text = rf"10^{{{int(exp)}}}" if float(mant) == 1 else f"{p:g}"
        phase.text((xl+xr)/2, .75, rf"$\epsilon_{{01}}={eps_text}$",
                   transform=phase.get_xaxis_transform(), ha="center", color=GRAY)
    return fig


def _log_axes(ax, x, xlabel):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(xlabel)
    ax.margins(x=.08, y=.13)


def _domains(data):
    fig = Figure(figsize=(9.25, 5.5))
    grid = fig.subplots(2, 3)
    fig.subplots_adjust(left=.084, right=.978, top=.766, bottom=.183,
                        wspace=.39, hspace=.67)
    _header(fig, "Null boundaries and convergence of the curvature probe",
            r"$c=n=1$    |    Shading marks the integration domain. "
            r"Dashed rays have $dx/dt=\pm 1$.    |    I* uses $v=1.25$, $\bar v=0.9$.")
    paths = [_cols(data["diamonds"][p]) for p, *_ in PROTOCOLS]
    xlo = min(min(min(m), m[-1]-(t[-1]-t[0])) for t, m, p in paths)
    xhi = max(max(max(p), p[-1]+(t[-1]-t[0])) for t, m, p in paths)
    tmax = max(max(t) for t, m, p in paths)
    for j, ((key, label, title, color), (t, m, p)) in enumerate(zip(PROTOCOLS, paths)):
        ax = grid[0, j]
        _panel(ax, "abc"[j], f"{label}   {title}")
        apex = .5*(m[-1] + p[-1])
        ax.fill_betweenx(t, m, p, color=color, alpha=.12, lw=0)
        for sign, path in [(-1, m), (1, p)]:
            ax.plot(apex + sign*(t[-1]-t), t, color=GRAY, lw=1., ls=(0, (3, 2)))
            ax.plot(path, t, color=color, lw=1.55)
        ax.plot([m[0], p[0]], [t[0], t[0]], color=color, lw=1.1)
        ax.plot([m[0], p[0], apex], [t[0], t[0], t[-1]], marker="o",
                color=color, ls="none", ms=4.8, mec="white", mew=.7)
        ax.text(apex, t[-1]*.32, r"$\mathcal{D}$", c=color, ha="center", fontsize=12)
        ax.set(xlim=(xlo-.1, xhi+.1), ylim=(-.055*tmax, 1.10*tmax), xlabel=r"$x$")
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        if not j:
            ax.set_ylabel(r"$t$", rotation=0, labelpad=8)

    phase, closure, local = grid[1]
    _panel(phase, "d", r"Timelike phase at $\beta=2$")
    _panel(closure, "e", r"Single domain at $\beta=2$")
    _panel(local, "f", "III-b   Local curvature")
    err = np.stack([_cols(data["phase"][p]) for p, *_ in PROTOCOLS])
    eps = err[0, 0]
    for ax in (phase, closure):
        _log_axes(ax, eps, r"Regulator  $\epsilon_{01}$")
    # Resolve the O(epsilon) corrections for nearly coincident phase curves.
    phase.set_yscale("linear")
    phase.yaxis.set_major_locator(MaxNLocator(nbins=5))
    for (_, label, _, color), (_, s, h, _, _) in zip(PROTOCOLS, err):
        phase.plot(eps, s/eps, color=color, lw=1.1, marker="o", ms=5., mew=1.,
                   mfc="white", label=label)
        phase.plot(eps, h/eps, color=color, lw=0, marker=".", ms=3.1)
    phase.set_ylabel(r"$|\mathrm{Im}\,S+\pi/6|/\epsilon_{01}$")
    phase.legend(loc="upper center", ncols=3, bbox_to_anchor=(.5, -.37),
                 handlelength=1, columnspacing=.9)
    phase.text(.5, -.62, "Open   STDM     •     Dot   Cauchy",
               transform=phase.transAxes, ha="center", color=GRAY, fontsize=7.6)
    # Keep linear tick marks even for errors spanning less than one decade.
    closure.set_yscale("linear")
    closure.yaxis.set_major_locator(MaxNLocator(nbins=5))
    power = int(np.floor(np.log10(np.max(err[:, 3:5, :]))))
    for ind, marker, color, label in [
            (3, "o", BLUE, r"$|\mathrm{Re}\,\Delta S^{\mathrm{rec}} - \int R\,dA/24|$"),
            (4, "s", ORANGE, r"$|\mathrm{Im}\,\Delta S^{\mathrm{rec}}|$")]:
        values = np.max(err[:, ind, :], axis=0)
        closure.plot(eps, values / (10.**power),
                     color=color, marker=marker, ms=4.5, lw=1.15,
                     label=label, mfc="white", mew=1.2)
    closure.set_ylabel(rf"Max. error  ($10^{{{power}}}$ units)")
    closure.legend(loc="upper center", bbox_to_anchor=(.5, -.37), labelspacing=.24)
    dt, recovered, base, center = _cols(data["small"])
    _log_axes(local, dt, r"Height  $\delta t$")
    local.set_xticklabels([f"{d:g}" for d in dt], fontsize=7.5)
    for ref, color, label, marker in [(base, TEAL, r"$q=p_0$", "o"),
                                      (center, ORANGE, r"$q=$ area centroid", "s")]:
        dif = abs(recovered-ref)
        # Observed order from the two finest domains, not a prescribed slope.
        order = np.log(dif[1]/dif[0])/np.log(dt[1]/dt[0])
        local.plot(dt, dif, color=color, marker=marker, lw=1.3, ms=4.4,
                   label=label+rf",  $p_{{\rm fine}}={order:.2f}$", mfc="white", mew=1.2)
    local.set_ylabel(r"$|\Delta S^{\mathrm{rec}}/A - R(q)/24|$")
    local.legend(loc="upper center", bbox_to_anchor=(.5, -.37), labelspacing=.24)
    return fig


def make_plots(data, outdir):
    """Write both figures using only the supplied numerical samples."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(STYLE):
        for render, stem in [(_thermal, "highT_thermal_filtering"),
                             (_domains, "curved_diamond_protocols")]:
            fig = render(data)
            fig.savefig(outdir / f"{stem}.pdf", format="pdf",
                        metadata={"Title": fig.texts[0].get_text(), "CreationDate": None})
