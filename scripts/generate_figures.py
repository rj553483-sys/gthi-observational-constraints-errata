#!/usr/bin/env python3
"""Generate deterministic ground-truth figures for GTHI Revision & Observational Constraints Errata v2.1
directly from gthi_benchmark_data/ and gthi_empirical_test_results.json."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(exist_ok=True)

RESULTS = json.loads((ROOT / "gthi_empirical_test_results.json").read_text(encoding="utf-8"))
BLONDIN = json.loads((ROOT / "gthi_benchmark_data/blondin2008_table3_aging_rates.json").read_text(encoding="utf-8"))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.12,
})


def parse_sparc():
    mrt = (ROOT / "gthi_benchmark_data/SPARC_Lelli2016c.mrt").read_text(encoding="utf-8").splitlines()
    last_sep = max(i for i, ln in enumerate(mrt) if ln.startswith("---"))
    rows = []
    for ln in mrt[last_sep + 1:]:
        parts = ln.split()
        if len(parts) < 16:
            continue
        D = float(parts[2])
        f_D = int(parts[4])
        L36 = float(parts[7])
        Vflat = float(parts[15])
        rows.append((D, f_D, L36, Vflat))
    return rows


def make_fig1():
    rows = parse_sparc()
    D_hf = [r[0] for r in rows if r[1] == 1]
    D_ind = [r[0] for r in rows if r[1] != 1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    bins = np.linspace(0, 130, 27)
    ax1.hist([D_ind, D_hf], bins=bins, stacked=True, color=["#1f77b4", "#d62728"],
             edgecolor="#222", linewidth=0.5,
             label=["Independent (f_D=2-5, n=%d)" % len(D_ind), "Hubble Flow H0=73 (f_D=1, n=%d)" % len(D_hf)])
    ax1.axvline(47.74, color="#111", ls="--", lw=1.6, label="Claimed r_nexus = 47.74 Mpc (35/35 HF)")
    ax1.set_xlabel("SPARC Galaxy Distance D (Mpc)")
    ax1.set_ylabel("Number of Galaxies")
    ax1.set_title("(a) SPARC (n=175) Distance-Method Partition")
    ax1.legend(loc="upper right", fontsize=7.5)

    hf_v = [(np.log10(r[3]), np.log10(r[2])) for r in rows if r[1] == 1 and r[3] > 0 and r[2] > 0]
    ind_v = [(np.log10(r[3]), np.log10(r[2])) for r in rows if r[1] != 1 and r[3] > 0 and r[2] > 0]

    ax2.scatter([p[0] for p in ind_v], [p[1] for p in ind_v], s=18, color="#1f77b4", alpha=0.8, label="Independent (n=%d)" % len(ind_v))
    ax2.scatter([p[0] for p in hf_v], [p[1] for p in hf_v], s=18, color="#d62728", alpha=0.75, marker="^", label="Hubble Flow (n=%d)" % len(hf_v))
    btfr = RESULTS["sparc_audit"]["all_175"]["ols_log10L_vs_log10Vflat_BTFR"]
    xs = np.linspace(1.3, 2.55, 100)
    ax2.plot(xs, btfr["slope"] * xs + btfr["intercept"], "k-", lw=1.6,
             label="OLS BTFR: slope=%.2f, R^2=%.4f" % (btfr["slope"], btfr["r2"]))
    ax2.set_xlabel("log10(V_flat / km s^-1)")
    ax2.set_ylabel("log10(L_[3.6] / 10^9 L_sun)")
    ax2.set_title("(b) SPARC Tully-Fisher Relation (n=135 Valid V_flat)")
    ax2.legend(loc="upper left", fontsize=7.5)

    fig.suptitle("Figure 1: SPARC 175-Galaxy Distance Circularity & Tully-Fisher Audit (Lelli et al. 2016)", fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_sparc_distance_malmquist_audit.png", dpi=300)
    fig.savefig(FIG_DIR / "fig1_sparc_distance_malmquist_audit.svg")
    plt.close(fig)


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.1))

    zs = np.array([r["z"] for r in BLONDIN])
    rates = np.array([r["aging_rate"] for r in BLONDIN])
    errs = np.array([r["err"] for r in BLONDIN])
    zgrid = np.linspace(0, 0.72, 200)

    ax1.errorbar(zs, rates, yerr=errs, fmt="o", ms=4.5, color="#1f4e79", ecolor="#666", elinewidth=0.9, capsize=2, label="Blondin et al. (2008) Table 3 (n=35)")
    ax1.plot(zgrid, 1.0 / (1.0 + zgrid), "-", color="#2e7d32", lw=2.0, label="Expanding FLRW: (1+z)^-1")
    ax1.axhline(1.0, color="#b00020", ls="--", lw=1.6, label="Static / Tired-Light Null: 1.0")
    ax1.set_xlabel("Supernova Redshift z")
    ax1.set_ylabel("Spectral Aging Rate (1 / stretch)")
    ax1.set_title("(a) SN Ia Cosmological Time Dilation")
    ax1.set_ylim(0.45, 1.35)
    ax1.legend(loc="lower left", fontsize=7.5)

    desi7 = RESULTS["desi_2024_bao_7bin_with_lya"]
    models = ["Flat LCDM\n(Expanding)", "Static Tired-Light\n(ln(1+z))", "Static Linear\n(Euclidean z)"]
    desi_chi2_dof = [
        desi7["flat_lcdm"]["chi2"] / desi7["flat_lcdm"]["dof"],
        desi7["static_tired_light_ln1pz"]["chi2"] / desi7["static_tired_light_ln1pz"]["dof"],
        desi7["static_linear_z"]["chi2"] / desi7["static_linear_z"]["dof"],
    ]
    x = np.arange(len(models))
    bars = ax2.bar(x, desi_chi2_dof, color=["#2e7d32", "#c55a11", "#b00020"], edgecolor="#222", width=0.52)
    ax2.set_yscale("log")
    ax2.set_xticks(x)
    ax2.set_xticklabels(models, fontsize=8)
    ax2.set_ylabel("DESI 2024 7-Bin BAO Reduced chi^2 / dof (log scale)")
    ax2.set_title("(b) DESI 2024 7-Bin BAO (incl. Ly-alpha, 12 pts)")
    ax2.axhline(1.0, color="#333", ls=":", lw=1.2)
    for b, v in zip(bars, desi_chi2_dof):
        ax2.text(b.get_x() + b.get_width()/2, v * 1.18, "%.2f" % v, ha="center", va="bottom", fontsize=8, fontweight="bold")
    ax2.set_ylim(0.5, max(desi_chi2_dof) * 3.0)

    fig.suptitle("Figure 2: Empirical SN Ia Time Dilation & DESI 2024 BAO Constraints Against Static Models", fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_cosmological_tests_snia_bao.png", dpi=300)
    fig.savefig(FIG_DIR / "fig2_cosmological_tests_snia_bao.svg")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("Generated 2 verified figures for GTHI v2.1 in", FIG_DIR)
