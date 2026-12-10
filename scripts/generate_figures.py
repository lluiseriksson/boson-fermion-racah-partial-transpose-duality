#!/usr/bin/env python3
"""
Layer 4: Generate 3 publication-grade 300-DPI STIX figures for ARR-2026-4BE8FD7SB68DC9Q1.
"""

import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import verify_boson_fermion_racah_duality as v

FIG_DIR = ROOT.joinpath("paper", "figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 10.5,
    "axes.titlesize": 11.5,
    "axes.labelsize": 10.5,
    "legend.fontsize": 9.0,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def make_fig1():
    """Fig 1: (a) Cut-Reversal Transition d > k(k-2); (b) Universal k-r=5 Channel Transition at r=3."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.4), dpi=300)

    # Panel (a): E_{R,PPT}(rho_iso; r=2) vs E_{R,PPT}(rho_iso; r=1) = log2(k)
    colors = {4: "#1f5a99", 5: "#c0392b", 6: "#1e8449"}
    for k in [4, 5, 6]:
        ds = np.arange(k, 33)
        e_r2 = [math.log2(((k - 1) * d) / (d - k + 2)) for d in ds]
        e_r1 = [math.log2(k)] * len(ds)
        ax1.plot(ds, e_r2, marker="o", ms=3.2, lw=2.0, color=colors[k], label=rf"$r=2,\; k={k}$")
        ax1.plot(ds, e_r1, ls="--", lw=1.4, color=colors[k], alpha=0.75, label=rf"$r=1,\; k={k}$ ($\log_2 {k}$)")
        dc = k * (k - 2)
        ax1.scatter([dc], [math.log2(k)], s=58, zorder=6, color=colors[k], edgecolor="black", lw=0.9)

    ax1.annotate(
        r"Cut-reversal ties $d=k(k-2)$:" + "\n" + r"$d=8\;(k=4),\;15\;(k=5),\;24\;(k=6)$",
        xy=(15, math.log2(5)),
        xytext=(6.2, 1.62),
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fffdf5", edgecolor="#777777", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0),
    )
    ax1.set_xlabel(r"Single-particle Hilbert space dimension $d$")
    ax1.set_ylabel(r"Exact $E_{\mathrm{R,PPT}}(\rho_{\mathrm{iso}}(\Lambda^k); r)$ [ebits]")
    ax1.set_title(r"(a) Cut-Reversal Transition ($r=2$ vs. $r=1$)")
    ax1.set_xlim(3.5, 32.5)
    ax1.set_ylim(1.50, 4.10)
    ax1.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.94, fontsize=8.0)

    # Panel (b): r = 3 exact p_0^{max}(d, k, 3) vs 2-irrep formula for k = 6, 7, 8, 9
    c3 = {6: "#1f5a99", 7: "#7d3c98", 8: "#c0392b", 9: "#d35400"}
    for k in [6, 7, 8, 9]:
        ds = np.arange(k, 46)
        p_exact = [float(v.exact_lp_p0_max(int(d), k, 3)["p0"]) for d in ds]
        p_2ir = [((d - k + 2) * (d - k + 3)) / ((k - 2) * (d * d - d + k - 3)) for d in ds]
        ax2.plot(ds, p_exact, lw=2.1, color=c3[k], label=rf"Exact $k={k}$ ($k-r={k-3}$)")
        if k >= 8:
            ax2.plot(ds, p_2ir, ls=":", lw=1.6, color=c3[k], alpha=0.85, label=rf"2-irrep bound $k={k}$ (violates $y_3 \geq 0$)")
            dc = ((k - 3) * (k - 4)) // (k - 7)
            p_dc = float(v.exact_lp_p0_max(dc, k, 3)["p0"])
            ax2.scatter([dc], [p_dc], s=55, zorder=6, color=c3[k], edgecolor="black", lw=0.9)

    ax2.annotate(
        r"$k=8$: $j=3$ activation at $d_c=21$" + "\n" + r"($p_0 \to \frac{1}{8}$ vs. $\frac{1}{6}$)",
        xy=(21, 23 / 248),
        xytext=(24.5, 0.132),
        fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff5f5", edgecolor="#c0392b", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.0),
    )
    ax2.annotate(
        r"$k=9$: $d_c=16$",
        xy=(16, 103 / 2037),
        xytext=(25.5, 0.022),
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fff8f0", edgecolor="#d35400", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#d35400", lw=1.0),
    )
    ax2.set_xlabel(r"Single-particle Hilbert space dimension $d$")
    ax2.set_ylabel(r"Maximum PPT overlap $p_0^{\max}(d, k, 3)$")
    ax2.set_title(r"(b) Universal $k-r \geq 5$ Channel Transition ($r=3$)")
    ax2.set_xlim(5.5, 45.5)
    ax2.set_ylim(0.0, 0.255)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=7.8)

    fig.tight_layout(w_pad=2.2)
    out = FIG_DIR.joinpath("fig1_cut_reversal_and_channel_transition.png")
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig2():
    """Fig 2: (a) Exact Minimum Trace-Norm Negativity N_r; (b) Exact Fermionic Werner Threshold t_PPT."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.4), dpi=300)

    # Panel (a): Exact minimum negativity N_r(rho_iso(Lambda^k)) vs d for fixed k=6 (r=1,2,3) & k=4 (r=1,2)
    series = [
        (4, 1, "#1f5a99", "-", "o", r"$k=4,\; r=1$ ($\frac{3}{d-2}$)"),
        (4, 2, "#1f5a99", "--", "s", r"$k=4,\; r=2$"),
        (6, 1, "#c0392b", "-", "o", r"$k=6,\; r=1$ ($\frac{5}{d-4}$)"),
        (6, 2, "#c0392b", "--", "s", r"$k=6,\; r=2$"),
        (6, 3, "#1e8449", "-.", "^", r"$k=6,\; r=3$"),
    ]
    for k, r, col, ls, mk, lab in series:
        ds = np.arange(k, 21)
        negs = []
        for d in ds:
            d0 = math.comb(int(d), k)
            B = math.comb(k, r)
            neg = sum(
                math.comb(int(d) - k + j, j) * v.mult_ferm(int(d), k, r, j) / (d0 * B)
                for j in range(1, r + 1, 2)
            )
            negs.append(neg)
        ax1.plot(ds, negs, ls=ls, marker=mk, ms=3.4, lw=1.9, color=col, label=lab)

    ax1.set_yscale("log")
    ax1.set_xlabel(r"Single-particle Hilbert space dimension $d$")
    ax1.set_ylabel(r"Exact minimum negativity $\mathcal{N}_r(\rho_{\mathrm{iso}}(\Lambda^k))$")
    ax1.set_title(r"(a) Universal Fermionic Minimum Negativity Floor")
    ax1.set_xlim(3.5, 20.5)
    ax1.set_ylim(0.12, 14.0)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=8.4)

    # Panel (b): Exact Fermionic Werner Depolarization Threshold t_PPT(d, k, r)
    series2 = [
        (4, 1, "#1f5a99", "-", "o", r"$k=4,\; r=1$"),
        (4, 2, "#1f5a99", "--", "s", r"$k=4,\; r=2$"),
        (6, 1, "#c0392b", "-", "o", r"$k=6,\; r=1$"),
        (6, 2, "#c0392b", "--", "s", r"$k=6,\; r=2$"),
        (6, 3, "#1e8449", "-.", "^", r"$k=6,\; r=3$"),
        (8, 4, "#7d3c98", ":", "D", r"$k=8,\; r=4$"),
    ]
    for k, r, col, ls, mk, lab in series2:
        j_star = 2 * ((r - 1) // 2) + 1
        ds = np.arange(k, 23)
        ts = []
        for d in ds:
            d0 = math.comb(int(d), k)
            B = math.comb(k, r)
            nAnB = math.comb(int(d), r) * math.comb(int(d), k - r)
            abs_min = math.comb(int(d) - k + j_star, j_star) / (d0 * B)
            t_ppt = abs_min / (1.0 / nAnB + abs_min)
            ts.append(t_ppt)
        ax2.plot(ds, ts, ls=ls, marker=mk, ms=3.3, lw=1.9, color=col, label=lab)

    ax2.set_xlabel(r"Single-particle Hilbert space dimension $d$")
    ax2.set_ylabel(r"Exact depolarization threshold $t_{\mathrm{PPT}}(d, k, r)$")
    ax2.set_title(r"(b) Fermionic Werner Depolarization Threshold")
    ax2.set_xlim(3.5, 22.5)
    ax2.set_ylim(0.76, 1.02)
    ax2.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.94, fontsize=8.2)

    fig.tight_layout(w_pad=2.2)
    out = FIG_DIR.joinpath("fig2_negativity_and_werner_thresholds.png")
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig3():
    """Fig 3: (a) (4,2) Interior Water-Filling vs k>=5 Four-Metric Collapse; (b) Exact dist_HS^2 vs WF Bound."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.4), dpi=300)

    # Panel (a): Optimal intermediate irrep weight p_1^*(d, k, 2) for HS-closest PPT state
    cols = {4: "#1f5a99", 5: "#c0392b", 6: "#1e8449", 7: "#7d3c98"}
    for k in [4, 5, 6, 7]:
        ds = np.arange(k, 17)
        p1s = []
        for d in ds:
            dims = [v.weyl_dim_ferm(int(d), k, l) for l in range(3)]
            ms = [v.mult_ferm(int(d), k, 2, j) for j in range(3)]
            if k == 4 or int(d) == k:
                # Exact water-filling weight p_wf[1]
                d0 = dims[0]
                B = math.comb(k, 2)
                a = [((-1) ** j) * math.comb(int(d) - k + j, j) / (d0 * B) for j in range(3)]
                neg = -a[1] * ms[1]
                tau = neg / (ms[0] + ms[2])
                y_wf = [a[0] - tau, 0.0, a[2] - tau]
                p1 = sum(float(v.M_racah(int(d), k, 2, j, 1)) * ms[j] * y_wf[j] for j in range(3))
                p1s.append(p1)
            else:
                # Exact four-metric collapse: p_1^* == 0 identically!
                p1s.append(0.0)
        ax1.plot(ds, p1s, marker="o", ms=4.2, lw=2.1, color=cols[k], label=rf"$k={k},\; r=2$")

    ax1.annotate(
        r"$(4,2)$ unique exception:" + "\n" + r"$p_1^{\mathrm{HS}} > 0\;\forall d \geq 4$",
        xy=(6, 0.047),
        xytext=(7.4, 0.27),
        fontsize=8.8,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#f0f6ff", edgecolor="#1f5a99", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#1f5a99", lw=1.1),
    )
    ax1.annotate(
        r"Four-metric collapse ($k \geq 5,\; d \geq k+1$):" + "\n" + r"$p_1^{\mathrm{HS}} \equiv 0$ (exact KKT cubic $P \geq 36$)",
        xy=(10.5, 0.0),
        xytext=(7.8, 0.115),
        fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff5f5", edgecolor="#c0392b", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.1),
    )
    ax1.set_xlabel(r"Single-particle Hilbert space dimension $d$")
    ax1.set_ylabel(r"HS-optimal intermediate irrep weight $p_1^{\mathrm{HS}}(d, k, 2)$")
    ax1.set_title(r"(a) Exact $(4,2)$ vs. $k \geq 5$ Four-Metric Dichotomy")
    ax1.set_xlim(3.5, 16.5)
    ax1.set_ylim(-0.02, 0.42)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.6)

    # Panel (b): Ratio dist_HS^2(exact) / dist_HS^2(water-filling lower bound) for r=2, k=4,5,6,7
    for k in [4, 5, 6, 7]:
        ds = np.arange(k, 17)
        ratios = []
        for d in ds:
            dims = [v.weyl_dim_ferm(int(d), k, l) for l in range(3)]
            ms = [v.mult_ferm(int(d), k, 2, j) for j in range(3)]
            B = math.comb(k, 2)
            e1 = -(int(d) - k + 1) / (dims[0] * B)
            neg = -e1 * ms[1]
            wf_lb = ms[1] * e1 * e1 + (neg * neg) / (ms[0] + ms[2])
            if k == 4 or int(d) == k:
                hs_exact = wf_lb
            else:
                p0_star = (int(d) - k + 2) / ((k - 1) * int(d))
                hs_exact = (1.0 - p0_star) ** 2 * (1.0 / dims[0] + 1.0 / dims[2])
            ratios.append(hs_exact / wf_lb)
        ax2.plot(ds, ratios, marker="s", ms=3.8, lw=2.0, color=cols[k], label=rf"$k={k},\; r=2$")

    ax2.axhline(1.0, ls="--", color="#555555", lw=1.2)
    ax2.set_xlabel(r"Single-particle Hilbert space dimension $d$")
    ax2.set_ylabel(r"Ratio $\operatorname{dist}_{\mathrm{HS}}^2 / \operatorname{dist}_{\mathrm{WF}}^2$")
    ax2.set_title(r"(b) Exact Primal-PSD Penalty Over Water-Filling Bound")
    ax2.set_xlim(3.5, 16.5)
    ax2.set_ylim(0.96, 1.48)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=8.6)

    fig.tight_layout(w_pad=2.2)
    out = FIG_DIR.joinpath("fig3_four_metric_collapse_dichotomy.png")
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def main():
    paths = [make_fig1(), make_fig2(), make_fig3()]
    for p in paths:
        print(f"Generated {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
