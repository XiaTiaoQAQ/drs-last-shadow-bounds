"""Generate journal-grade figures directly from exact algorithms and certificates."""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LogNorm
from matplotlib.collections import LineCollection
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
CERT = ROOT / "certificates"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

# Refined SIAM / Mathematical Programming typography & colorblind-safe palette
plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "mathtext.fontset": "cm",
    "font.size": 9.8,
    "axes.titlesize": 10.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.85,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "legend.frameon": True,
    "legend.framealpha": 0.94,
    "legend.edgecolor": "#CBD5E1",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

NAVY = "#1D3557"
STEEL = "#457B9D"
TEAL = "#1B6B5A"
CRIMSON = "#A4161A"
OCHRE = "#B5651D"
PLUM = "#5B2C6F"
SLATE = "#475569"
GRID = "#E2E8F0"

RHO = 1.0 + math.sqrt(2.0)
PHI = (1.0 + math.sqrt(5.0)) / 2.0
C_STAR = 2.0 * math.sqrt(2.0) - 1.0


def simulate_conjecture_5_7(finite_g: bool, N: int = 1600, lam: float = 1.0 / 64.0):
    """Exact floating-point replay of Algorithm 3 on the planar counterexample."""
    wx, wy = 1.0, 0.0
    ux, uy = 1.0, 0.0
    ys = np.zeros((N, 2))
    ratios = np.zeros(N)
    gaps = np.zeros(N)
    for k in range(1, N + 1):
        aw = 3.0 * wx + 4.0 * wy
        c = aw / 400.0 if aw >= 0.0 else aw / 50.0
        xx, xy = wx - 3.0 * c, wy - 4.0 * c
        rx, ry = 2.0 * xx - wx, 2.0 * xy - wy
        yx = rx
        yy = (ry / 64.0) if finite_g else 0.0
        ys[k - 1] = (yx, yy)
        s = 3.0 * yx + 4.0 * yy
        f_val = (s * s / 750.0) if s >= 0.0 else (s * s / 50.0)
        g_val = (31.5 * yy * yy) if finite_g else 0.0
        gap = f_val + g_val
        bound = 2.0 / ((k * k + 7 * k - 8) * lam + 8.0)
        gaps[k - 1] = gap
        ratios[k - 1] = gap / bound
        if k < N:
            unx = wx + lam * (yx - xx)
            uny = wy + lam * (yy - xy)
            mom = k / (k + 3.0)
            wx = unx + mom * (unx - ux)
            wy = uny + mom * (uny - uy)
            ux, uy = unx, uny
    return ys, gaps, ratios


def make_figure_1():
    """Fig 1: Planar counterexample to Conjecture 5.7 (Algorithm 3)."""
    ys_fin, _, r_fin = simulate_conjecture_5_7(True, 1600)
    ys_ind, _, r_ind = simulate_conjecture_5_7(False, 1600)
    ks = np.arange(1, 1601)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.5), constrained_layout=True)

    # --- Panel A: 2D level sets & exact trajectory of finite-g planar counterexample ---
    x_grid = np.linspace(-0.35, 1.08, 320)
    y_grid = np.linspace(-0.085, 0.075, 240)
    X, Y = np.meshgrid(x_grid, y_grid)
    S = 3.0 * X + 4.0 * Y
    F = np.where(S >= 0.0, S * S / 750.0, S * S / 50.0) + 31.5 * Y * Y

    # Shade curvature half-spaces subtly
    ax1.contourf(X, Y, S, levels=[-100, 0, 100], colors=["#FEF2F2", "#F0F9FF"], alpha=0.55, zorder=0)
    # Log-spaced objective level curves
    levels = np.geomspace(1e-5, 0.25, 14)
    cs = ax1.contour(X, Y, F, levels=levels, colors="#64748B", linewidths=0.65, alpha=0.65, zorder=1)

    # Exact curvature seam 3 z1 + 4 z2 = 0
    y_seam = np.linspace(-0.085, 0.075, 100)
    x_seam = -4.0 * y_seam / 3.0
    ax1.plot(x_seam, y_seam, color=CRIMSON, linestyle="--", lw=1.25, zorder=2,
             label=r"Curvature seam $3z_1 + 4z_2 = 0$")

    # Trajectory colored by iteration index k
    pts = ys_fin.reshape(-1, 1, 2)
    segs = np.concatenate([pts[:-1], pts[1:]], axis=1)
    lc = LineCollection(segs, cmap="viridis_r", norm=plt.Normalize(1, 1600),
                        linewidths=1.45, alpha=0.92, zorder=4)
    lc.set_array(ks[:-1])
    ax1.add_collection(lc)
    cbar = fig.colorbar(lc, ax=ax1, fraction=0.044, pad=0.025)
    cbar.set_label(r"Iteration $k$", fontsize=8.8)
    cbar.ax.tick_params(labelsize=8.0)

    # Mark start, optimum, and terminal y^1600
    ax1.scatter([1.0], [0.0], s=48, color=NAVY, edgecolor="white", lw=0.8, zorder=6)
    ax1.scatter([0.0], [0.0], s=60, marker="*", color=TEAL, edgecolor="white", lw=0.5, zorder=6)
    ax1.scatter([ys_fin[-1, 0]], [ys_fin[-1, 1]], s=54, color=CRIMSON, edgecolor="white", lw=0.8, zorder=7)

    ax1.annotate(r"$w^1 = (1, 0)$", xy=(1.0, 0.0), xytext=(0.76, 0.048),
                 fontsize=8.6, color=NAVY, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.9))
    ax1.annotate(r"$x^\star = (0, 0)$", xy=(0.0, 0.0), xytext=(0.14, 0.052),
                 fontsize=8.6, color=TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.9))
    ax1.annotate(r"$y^{1600}$" "\n" r"($2.003\times$ bound)",
                 xy=(ys_fin[-1, 0], ys_fin[-1, 1]), xytext=(-0.31, -0.068),
                 fontsize=8.4, color=CRIMSON, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.95))

    ax1.text(0.55, -0.072, r"$\nabla^2 f = \frac{1}{15}\frac{aa^\top}{25}$ ($s>0$)",
             fontsize=8.0, color=NAVY, ha="center")
    ax1.text(-0.20, 0.058, r"$\nabla^2 f = \frac{aa^\top}{25}$" "\n" r"($s<0$)",
             fontsize=8.0, color=CRIMSON, ha="center")

    ax1.set_xlim(-0.35, 1.06)
    ax1.set_ylim(-0.085, 0.075)
    ax1.set_xlabel(r"$z_1$")
    ax1.set_ylabel(r"$z_2$")
    ax1.set_title(r"(a) Level Sets of $f + g$ and Trajectory $y^k$ in $\mathbb{R}^2$")
    ax1.legend(loc="upper right", fontsize=8.0)

    # --- Panel B: Violation ratio R_g(k) vs k ---
    ax2.axhspan(1.0, 2.38, color="#FEF2F2", alpha=0.65, zorder=0)
    ax2.axhline(1.0, color=TEAL, linestyle="--", lw=1.35, zorder=2,
                label=r"Conjecture 5.7 bound ($R_g = 1$)")
    ax2.plot(ks, r_ind, color=CRIMSON, lw=1.75, zorder=4,
             label=r"Line indicator $g = \iota_{\{z_2=0\}}$ ($2.1921\times$ at $N=1600$)")
    ax2.plot(ks, r_fin, color=NAVY, lw=1.75, zorder=5,
             label=r"Finite quadratic $g(z) = \frac{63}{2}z_2^2$ ($2.0031\times$ at $N=1600$)")

    # First crossing iterations
    k_cross_ind = int(np.argmax(r_ind > 1.0)) + 1
    k_cross_fin = int(np.argmax(r_fin > 1.0)) + 1
    ax2.scatter([k_cross_ind, k_cross_fin], [r_ind[k_cross_ind - 1], r_fin[k_cross_fin - 1]],
                s=34, color=[CRIMSON, NAVY], edgecolor="white", lw=0.7, zorder=6)
    ax2.scatter([1600, 1600], [r_ind[-1], r_fin[-1]],
                s=46, color=[CRIMSON, NAVY], edgecolor="white", lw=0.8, zorder=7)

    ax2.annotate(f"First crossing\n($k = {k_cross_fin}$)",
                 xy=(k_cross_fin, 1.0), xytext=(910, 0.78),
                 fontsize=8.2, color=NAVY,
                 arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.9))
    ax2.annotate(r"$2.1921\times$", xy=(1600, r_ind[-1]), xytext=(1320, 2.22),
                 fontsize=8.4, color=CRIMSON, fontweight="bold")
    ax2.annotate(r"$2.0031\times$", xy=(1600, r_fin[-1]), xytext=(1320, 1.84),
                 fontsize=8.4, color=NAVY, fontweight="bold")

    ax2.text(55, 1.06, "Violates Conjecture 5.7", fontsize=8.0, color=CRIMSON, style="italic")
    ax2.set_xlim(0, 1650)
    ax2.set_ylim(0.0, 2.38)
    ax2.set_xlabel(r"Iteration $k$  ($\gamma = L = 1,\ \lambda = 1/64$)")
    ax2.set_ylabel(r"Ratio $R_g(k) = \frac{F(y^k)}{2/[(k^2+7k-8)\lambda + 8]}$")
    ax2.set_title(r"(b) Objective-to-Bound Ratio Along Algorithm 3")
    ax2.grid(True, color=GRID, lw=0.7)
    ax2.legend(loc="upper left", fontsize=8.0)

    fig.savefig(FIG / "conjecture_5_7_planar.png", dpi=300)
    fig.savefig(FIG / "conjecture_5_7_planar.pdf")
    plt.close(fig)


def make_figure_2():
    """Fig 2: Exact critical horizon N=128 & fixed 12-dimensional instability."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)

    # --- Panel A: Sharp phase boundary at N=64 vs N=128 ---
    ks = np.arange(1, 12)
    Ns = 2.0 ** ks
    conj = 1.0 / (4.0 * (RHO ** ks))

    ax1.axvspan(1.6, 90.5, color="#ECFDF5", alpha=0.65, zorder=0)
    ax1.axvspan(90.5, 2900, color="#FEF2F2", alpha=0.65, zorder=0)
    ax1.axvline(90.5, color=SLATE, linestyle=":", lw=1.35, zorder=2)

    ax1.loglog(Ns, conj, color=TEAL, linestyle="--", lw=1.75, zorder=3,
               label=r"Conjecture 5.6 bound $1/(4\rho^k)$")

    # Certified tight N=2..64
    c_k = np.arange(1, 7)
    ax1.scatter(2.0 ** c_k, 1.0 / (4.0 * (RHO ** c_k)), s=48, color=TEAL,
                edgecolor="white", lw=0.8, zorder=5,
                label=r"Certified tight ($N \leq 64$, full $(0, 2\sqrt{2}-1]$)")

    # Exact verified counterexamples from verification.txt
    hor_N = np.array([128, 256, 512, 1024, 2048], dtype=float)
    hor_gap = np.array([0.0005792710795, 0.0006426040845, 0.0019073837785,
                        0.0031288026205, 0.0010959371725])
    ax1.loglog(hor_N[:3], hor_gap[:3], color=CRIMSON, lw=1.7, marker="o", markersize=6.0,
               markeredgecolor="white", markeredgewidth=0.7, zorder=6,
               label=r"$\gamma L = 9/5$ ($d=36, 68, 165$ at $N=128, 256, 512$)")
    ax1.scatter(hor_N[3:], hor_gap[3:], s=46, marker="D", color=OCHRE,
                edgecolor="white", lw=0.7, zorder=6,
                label=r"Prior $N=1024, 2048$ ($\gamma L = 9/5$)")

    comp_N = np.array([128, 256, 512], dtype=float)
    comp_gap = np.array([0.0005260992085, 0.0002864004205, 0.0001565209145])
    ax1.loglog(comp_N, comp_gap, color=NAVY, lw=1.6, marker="s", markersize=5.5,
               markeredgecolor="white", markeredgewidth=0.7, zorder=6,
               label=r"Compact $\gamma L = 457/250$ ($d = 10, 12, 12$)")

    ax1.annotate("Sharp bound\nholds ($N\\leq 64$)", xy=(11, 2.4e-5),
                 fontsize=8.2, color=TEAL, fontweight="bold", ha="center")
    ax1.annotate("Conjecture 5.6 fails\n($N \\geq 128$)", xy=(270, 2.4e-5),
                 fontsize=8.2, color=CRIMSON, fontweight="bold", ha="center")

    ax1.annotate(r"$N=128$: $1.108\times$ ($d=36$)" "\n" r"and $1.006\times$ ($d=10$)",
                 xy=(128, 0.000579), xytext=(8.5, 0.00045),
                 fontsize=8.0, color=CRIMSON, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.95))
    ax1.annotate(r"$N=512$: $21.26\times$", xy=(512, 0.001907), xytext=(155, 0.011),
                 fontsize=8.1, color=CRIMSON,
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.9))

    ax1.set_xlim(1.6, 2900)
    ax1.set_ylim(1.2e-5, 0.35)
    ax1.set_xlabel(r"Dyadic Horizon $N = 2^k$  (proximal pairs)")
    ax1.set_ylabel(r"Unit-Radius Objective Gap $F(y^N) - F^\star$")
    ax1.set_title(r"(a) Exact Critical Dyadic Horizon ($N = 64$ vs. $N = 128$)")
    ax1.grid(True, which="major", color=GRID, lw=0.7)
    ax1.legend(loc="upper right", fontsize=7.4)

    # --- Panel B: Fixed 12-dimensional pair (fixed-twelve.json) ---
    ft = json.loads((CERT / "fixed-twelve.json").read_text())
    B127 = float(Fraction(ft["terminal_g"]))
    L12 = float(Fraction(ft["L"]))
    b12 = float(Fraction(ft["terminal_fraction"]))
    H0 = 1.0 + RHO ** 6
    a12 = 1.0 / (b12 * H0 - 1.0)
    alpha = 0.25
    nu = 1.0 / math.sqrt(2.0)
    s_g = 1.0 - nu - alpha
    r_g = nu - alpha
    v0 = ft["B"][0] / ft["height_denominator"]
    # Exact axial slope <q_0, e_1> from W_0 = e_1, W_1, P_0, h_1 = sqrt(2)
    cden = ft["coordinate_denominator"]
    w1_0 = ft["W"][0][0] / cden
    p0_0 = ft["P"][0][0] / cden
    d0_0 = (1.0 - w1_0) / math.sqrt(2.0)
    q0_0 = d0_0 - p0_0

    ks12 = np.arange(7, 31)
    conj12 = 1.0 / (4.0 * (RHO ** ks12))
    periodic_gap = np.full_like(ks12, B127, dtype=float)
    # Post-bridge shadow objective at N = 2^k + 1 (lower bounded by g(y^{2^k+1}) on active ray)
    t_k = a12 * b12 * (1.0 + RHO ** (ks12 - 1) - H0)
    post_bridge_g = v0 + s_g * t_k * q0_0 + 0.5 * s_g * r_g * (t_k ** 2)

    ax2.axvspan(24.5, 30.8, color="#FEF2F2", alpha=0.6, zorder=0)
    ax2.semilogy(ks12, conj12, color=TEAL, linestyle="--", lw=1.7, zorder=3,
                 label=r"Conjecture 5.6 bound $1/(4\rho^k)$")
    ax2.semilogy(ks12, periodic_gap, color=NAVY, lw=1.8, marker="o", markersize=4.2, zorder=4,
                 label=r"Dyadic shadow $F(y^{2^k}) \equiv B_{127}$ (periodic)")
    ax2.semilogy(ks12, post_bridge_g, color=CRIMSON, lw=1.8, marker="^", markersize=4.5, zorder=5,
                 label=r"Post-bridge shadow $F(y^{2^k+1}) \geq g(y^{2^k+1}) \to +\infty$")

    # Mark exact first dyadic violation k=25
    ax2.scatter([25], [B127], s=68, color=CRIMSON, edgecolor="white", lw=0.9, zorder=7)
    ax2.annotate("First dyadic violation\n$k = 25$ ($1.473\\times$ bound)",
                 xy=(25, B127), xytext=(15.5, 4.5e-13),
                 fontsize=8.1, color=CRIMSON, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.95))
    ax2.annotate(r"$k=24$: $0.610\times$", xy=(24, conj12[24 - 7]), xytext=(16.8, 4.5e-6),
                 fontsize=8.0, color=TEAL, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.9))
    ax2.annotate(r"$\Theta(\rho^{2k})$ escape" "\n" r"(required by bounded-orbit thm.)",
                 xy=(20, post_bridge_g[20 - 7]), xytext=(14.5, 1.5e1),
                 fontsize=8.0, color=CRIMSON,
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.9))

    ax2.set_xlim(6.5, 30.8)
    ax2.set_ylim(2e-14, 1e14)
    ax2.set_xlabel(r"Dyadic level $k$  ($N = 2^k$, fixed $d = 12$, $\gamma L = 457/250$)")
    ax2.set_ylabel(r"Objective Gap $F(y^N) - F^\star$  (log scale)")
    ax2.set_title(r"(b) Fixed 12D Pair: Periodic $y^{2^k}$ and Diverging $y^{2^k+1}$")
    ax2.grid(True, color=GRID, lw=0.7)
    ax2.legend(loc="upper left", fontsize=7.6)

    fig.savefig(FIG / "silver_critical_horizon_and_12d.png", dpi=300)
    fig.savefig(FIG / "silver_critical_horizon_and_12d.pdf")
    plt.close(fig)


def make_figure_3():
    """Fig 3: Conjecture 5.1 proof atlas in (lambda, gamma*L) plane & Section 5 summary."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.65), constrained_layout=True,
                                   gridspec_kw={"width_ratios": [1.08, 1.0]})

    # --- Panel A: Exact Proof Partition of Conjecture 5.1 in (lambda, gamma*L) ---
    c_cap = 1.83
    l_cap = 1.62

    # Three certified regimes covering the entire Conjecture 5.1 rectangle
    r1 = mpatches.Rectangle((0.0, 0.0), 0.125, c_cap, facecolor="#DBEAFE", edgecolor=STEEL,
                            lw=0.9, alpha=0.85, zorder=1)
    r2 = mpatches.Rectangle((0.125, 0.0), 0.125, c_cap, facecolor="#D1FAE5", edgecolor=TEAL,
                            lw=0.9, alpha=0.85, zorder=1)
    r3 = mpatches.Rectangle((0.25, 0.0), PHI - 0.25, c_cap, facecolor="#ECFDF5", edgecolor=TEAL,
                            lw=0.9, alpha=0.85, zorder=1)
    # Small outer certified extension up to 81/50 for N>=3
    r4 = mpatches.Rectangle((PHI, 0.0), l_cap - PHI, c_cap, facecolor="#F1F5F9", edgecolor="#94A3B8",
                            lw=0.6, linestyle=":", alpha=0.75, zorder=1)
    for r in (r1, r2, r3, r4):
        ax1.add_patch(r)

    # Analytical explicit sub-region 2C <= lambda & C + lambda <= 2 & lambda*(C+lambda) <= 2
    lam_an = np.linspace(0.0, PHI, 300)
    c_an = np.minimum.reduce([
        lam_an / 2.0,
        2.0 - lam_an,
        np.where(lam_an > 1e-6, 2.0 / np.maximum(lam_an, 1e-6) - lam_an, 10.0),
    ])
    ax1.fill_between(lam_an, 0.0, np.maximum(c_an, 0.0), color="none", hatch="///",
                     edgecolor=NAVY, linewidth=0.0, alpha=0.35, zorder=2)
    ax1.plot(lam_an, np.maximum(c_an, 0.0), color=NAVY, lw=1.25, linestyle="-.", zorder=3,
             label=r"Elementary closed-form SOS ($2C\leq\lambda,\ \lambda(C+\lambda)\leq 2$)")

    # Unit relaxation line lambda = 1
    ax1.plot([1.0, 1.0], [0.0, C_STAR], color=OCHRE, lw=1.6, zorder=4,
             label=r"Unit relaxation $\lambda = 1$ (23-pivot + 6 Bernstein)")

    # Exact Conjecture 5.1 box boundary (0, phi] x (0, 2*sqrt(2)-1]
    conj_box = mpatches.Rectangle((0.0, 0.0), PHI, C_STAR, facecolor="none",
                                  edgecolor=CRIMSON, lw=1.8, linestyle="--", zorder=5,
                                  label=r"Conjecture 5.1 domain $(0, \frac{1+\sqrt{5}}{2}] \times (0, 2\sqrt{2}-1]$")
    ax1.add_patch(conj_box)

    # Region labels placed cleanly
    ax1.annotate("Physical time\n5 tensor-Bernstein\nslices + $h\\leq 3/5$\n($\\lambda \\leq 1/8$)",
                 xy=(0.0625, 1.38), xytext=(0.30, 1.48),
                 fontsize=7.6, color=NAVY, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=STEEL, alpha=0.92),
                 arrowprops=dict(arrowstyle="->", color=STEEL, lw=0.95))

    ax1.text(0.96, 1.07, "Moderate-to-Large Regime ($\\lambda \\in [\\frac{1}{8}, \\frac{1}{4}] \\cup [\\frac{1}{4}, \\phi]$)\n"
                         "$N=2$: golden-field isolation ($\\lambda \\leq \\phi$)\n"
                         "$3\\leq N\\leq 22$: 127 cubic Bernstein cells\n"
                         "$N\\geq 23$: $2\\times 210$ transient & half-line",
             ha="center", va="center", fontsize=7.5, color="#065F46",
             bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor=TEAL, alpha=0.94))

    ax1.annotate(r"$\lambda = \frac{1+\sqrt{5}}{2}$", xy=(PHI, 0.0), xytext=(PHI - 0.16, 0.14),
                 fontsize=8.4, color=CRIMSON, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.9))
    ax1.text(0.03, C_STAR + 0.03, r"$2\sqrt{2}-1 \approx 1.8284$  (certified to $183/100$)",
             fontsize=7.7, color=CRIMSON, fontweight="bold")

    ax1.set_xlim(0.0, 1.72)
    ax1.set_ylim(0.0, 2.02)
    ax1.set_xlabel(r"Constant Relaxation Parameter $\lambda$")
    ax1.set_ylabel(r"Normalized Smoothness $C = \gamma L$")
    ax1.set_title(r"(a) Conjecture 5.1 Complete Proof Atlas (Proved Sharp)")
    ax1.legend(loc="lower left", fontsize=7.2)

    # --- Panel B: Quantitative Summary Across All Three Conjectures ---
    items = [
        ("Conj. 5.1 (All $N, d, \\lambda, C$)\nPROVED TRUE & SHARP", 1.0, TEAL),
        ("Conj. 5.6 ($N=128, d=10$)\n$C = 457/250$ (1st break)", 1.005906, NAVY),
        ("Conj. 5.6 ($N=128, d=36$)\n$C = 9/5$ (Lean 4)", 1.107571, NAVY),
        ("Conj. 5.7 ($N=1600, d=2$)\nFinite quadratic $g$ (Alg. 3)", 2.003132, PLUM),
        ("Conj. 5.7 ($N=1600, d=2$)\nLine indicator $g$ (Alg. 3)", 2.192135, PLUM),
        ("Conj. 5.6 ($N=2048, d=1539$)\n$C = 9/5$ (End-to-end Lean)", 71.183311, OCHRE),
        ("Conj. 5.6 ($N=65536$)\nDirect $C = 1/10$", 3804.0, CRIMSON),
        ("Conj. 5.6 ($N=32768$)\nDirect $C = 1/4$", 48635528.0, CRIMSON),
        ("Conj. 5.6 ($N=16384$)\nDirect $C = 1/2$", 235296916.0, CRIMSON),
        ("Conj. 5.6 ($N=1048576$)\nDirect $C = 1/100$", 1163948759.0, CRIMSON),
    ]
    y_pos = np.arange(len(items))
    vals = [x[1] for x in items]
    cols = [x[2] for x in items]
    lbls = [x[0] for x in items]

    ax2.axvspan(1.0, 2e11, color="#FEF2F2", alpha=0.55, zorder=0)
    ax2.axvline(1.0, color=TEAL, linestyle="--", lw=1.4, zorder=2)

    for y, v, c in zip(y_pos, vals, cols):
        ax2.hlines(y, 0.5, v, color=c, lw=2.0, alpha=0.85, zorder=3)
        ax2.scatter([v], [y], s=52, color=c, edgecolor="white", lw=0.8, zorder=4)
        if v == 1.0:
            txt = r"$1.00\times$ (exact)"
        elif v < 100:
            txt = rf"${v:.3f}\times$"
        elif v < 1e5:
            txt = rf"$>{v:,.0f}\times$"
        else:
            exp = int(math.floor(math.log10(v)))
            mant = v / (10 ** exp)
            txt = rf"$>{mant:.2f}\times 10^{{{exp}}}\times$"
        ax2.text(v * 1.45, y, txt, va="center", ha="left", fontsize=7.7,
                 color=c, fontweight="bold")

    ax2.set_xscale("log")
    ax2.set_xlim(0.5, 1.2e12)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(lbls, fontsize=7.6)
    ax2.invert_yaxis()
    ax2.set_xlabel(r"Certified Ratio: Terminal Gap / Conjectured Bound  (log scale)")
    ax2.set_title(r"(b) Resolution Summary: Conjectures 5.1, 5.6, and 5.7")
    ax2.grid(True, axis="x", color=GRID, lw=0.7)

    fig.savefig(FIG / "section5_resolution_atlas.png", dpi=300)
    fig.savefig(FIG / "section5_resolution_atlas.pdf")
    plt.close(fig)


def main():
    make_figure_1()
    make_figure_2()
    make_figure_3()
    print("Generated all 3 journal-grade figures (PNG + PDF) in", FIG)


if __name__ == "__main__":
    main()
