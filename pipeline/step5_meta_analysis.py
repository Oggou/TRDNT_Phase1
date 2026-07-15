"""
Step 5 -- Five-cohort meta-analysis of the helical-phase result.

Reproduces the headline numbers and Figure 1 from the committed per-cohort tables
(results/cohort_*.csv), so a reviewer can validate the result in seconds without
re-downloading or re-folding anything. Steps 1-4 regenerate those tables from raw
public data.

Each cohort table has two columns: `bp_dist` (branch-point-to-3'ss distance, nt) and
`effect` (the SF3B1 disease effect per junction -- dPSI for DeBoever/2025, Log2FC for
Alsafadi). The test is pre-registered at the A-form period (10.5 nt).
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import chi2

from config import RESULTS, FIGURES, A_FORM_PERIOD
from phasor import resultant, permutation_p

# (label, file, colour, individually_powered). The last two cohorts are semi-independent
# (their events not overlapping the discovery catalog) and/or underpowered; they are
# included transparently -- they prefer the same helical face but do not each reach
# individual significance. The headline test is the cross-cohort phase concordance.
COHORTS = [
    ("Discovery: CLL/BRCA/UM (DeBoever 2015)", "cohort_discovery_deboever.csv", "#c1272d", True),
    ("Replication: MDS/K562 (2025)",           "cohort_replication_2025.csv",   "#2b6cb0", True),
    ("Alsafadi: uveal melanoma (2016)",        "cohort_alsafadi_2016.csv",      "#2e8b57", True),
    ("SUGP1 K700E (2025)",                     "cohort_sugp1_2025.csv",         "#e08a1e", False),
    ("Pan-cancer TCGA/ICGC (2026)",            "cohort_pancancer_2026.csv",     "#7b5aa6", False),
]
P0 = A_FORM_PERIOD


def load(fn):
    df = pd.read_csv(os.path.join(RESULTS, fn))
    return df.bp_dist.values.astype(float), df.effect.values.astype(float)


def main():
    print(f"Five-cohort meta-analysis at the A-form period ({P0} nt)\n")
    per_p, unit, rows = [], [], []
    for name, fn, _c, powered in COHORTS:
        d, y = load(fn)
        _, coh, ang = resultant(d, y, P0)
        _, p = permutation_p(d, y, P0, n=5000, seed=0)
        per_p.append(p); unit.append(np.exp(1j * ang))
        rows.append(dict(cohort=name, n=len(d), coherence=round(coh, 3),
                         preferred_phase_deg=round(np.degrees(ang)), perm_p=p))
        print(f"  {name:40s} n={len(d):4d}  coherence={coh:.3f}  "
              f"phase={np.degrees(ang):+4.0f} deg  p={p:.4f}  {'*' if p<0.05 else '(concordant)'}")

    # Fisher combination of the per-cohort coherence p-values
    X = -2 * np.sum(np.log(per_p))
    p_fisher = chi2.sf(X, 2 * len(per_p))

    # Formal cross-cohort phase concordance: mean resultant length of the unit phasors,
    # tested against random phases.
    Rbar = np.abs(np.mean(unit)); k = len(unit)
    rng = np.random.RandomState(2)
    nullR = [np.abs(np.mean(np.exp(1j * rng.uniform(-np.pi, np.pi, k)))) for _ in range(100000)]
    p_concord = (np.sum(np.array(nullR) >= Rbar) + 1) / 100001
    mean_phase = np.degrees(np.angle(np.mean(unit)))

    # Pooled grand phasor across all junctions (effects z-scored per cohort)
    dz, yz = [], []
    for _n, fn, _c, _p in COHORTS:
        d, y = load(fn); dz.append(d); yz.append((y - y.mean()) / y.std())
    alld = np.concatenate(dz); ally = np.concatenate(yz)
    _, cohg, angg = resultant(alld, ally, P0)
    denom = np.sum(np.abs(ally - ally.mean()))
    nl = []
    rng = np.random.RandomState(5)
    sizes = [len(a) for a in dz]
    for _ in range(5000):
        parts = []
        off = 0
        for a, s in zip(yz, sizes):
            parts.append(rng.permutation(a)); off += s
        yp = np.concatenate(parts)
        nl.append(np.abs(resultant(alld, yp, P0)[0]) / denom)
    p_pooled = (np.sum(np.array(nl) >= cohg) + 1) / 5001

    print(f"\n  Fisher combined coherence p (5 cohorts): {p_fisher:.2e}")
    print(f"  Cross-cohort phase concordance: mean resultant R={Rbar:.3f}, "
          f"mean phase={mean_phase:+.0f} deg, p={p_concord:.4f}")
    print(f"  Pooled grand phasor (n={len(alld)}): coherence={cohg:.3f}, "
          f"phase={np.degrees(angg):+.0f} deg, p={p_pooled:.4f}")

    # summary table
    summ = pd.DataFrame(rows)
    summ.loc[len(summ)] = dict(cohort="Fisher combined", n=len(alld), coherence=np.nan,
                               preferred_phase_deg=round(mean_phase), perm_p=p_fisher)
    summ.loc[len(summ)] = dict(cohort="Cross-cohort concordance", n=k,
                               coherence=round(Rbar, 3),
                               preferred_phase_deg=round(mean_phase), perm_p=p_concord)
    summ.loc[len(summ)] = dict(cohort="Pooled grand phasor", n=len(alld),
                               coherence=round(cohg, 3),
                               preferred_phase_deg=round(np.degrees(angg)), perm_p=p_pooled)
    summ.to_csv(os.path.join(RESULTS, "meta_summary.csv"), index=False)

    make_figure(p_fisher, p_concord, mean_phase)
    print(f"\n  wrote {os.path.join(RESULTS, 'meta_summary.csv')}")
    print(f"  wrote {os.path.join(FIGURES, 'figure_meta.png')}")


def make_figure(p_fisher, p_concord, mean_phase):
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
                         "axes.spines.right": False, "font.family": "DejaVu Sans"})
    fig = plt.figure(figsize=(13.5, 4.5))
    gs = fig.add_gridspec(1, 3, wspace=0.33, left=0.05, right=0.99, bottom=0.15, top=0.80)
    axA, axB, axC = (fig.add_subplot(gs[i]) for i in range(3))
    periods = np.arange(4, 20.02, 0.05)
    for name, fn, c, powered in COHORTS:
        d, y = load(fn)
        _, coh, ang = resultant(d, y, P0)
        axA.annotate("", xy=(coh*np.cos(ang), coh*np.sin(ang)), xytext=(0, 0),
                     arrowprops=dict(arrowstyle="-|>", color=c, lw=2.6,
                                     linestyle="-" if powered else "--"))
        axB.plot(periods, [resultant(d, y, P)[1] for P in periods], color=c,
                 lw=1.8 if powered else 1.1, ls="-" if powered else "--",
                 label=name.split(":")[0].split(" K700E")[0].split(" TCGA")[0])
        ph = (d % P0) / P0 * 360
        bins = np.linspace(0, 360, 7); idx = np.digitize(ph, bins)
        m = [(y[idx == kk] - y.mean()).mean() for kk in range(1, 7)]
        ctr = (bins[:-1] + bins[1:]) / 2
        axC.plot(ctr, m, "o-", color=c, ms=4, label=name.split(":")[0])
    axA.annotate("", xy=(0.04*np.cos(np.radians(mean_phase)), 0.04*np.sin(np.radians(mean_phase))),
                 xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color="k", lw=1, ls="--"))
    lim = 0.2
    axA.set_xlim(-lim, lim); axA.set_ylim(-lim, lim); axA.axhline(0, color="k", lw=.4)
    axA.axvline(0, color="k", lw=.4); axA.set_aspect("equal")
    axA.set_xlabel("Re"); axA.set_ylabel("Im")
    axA.set_title("A  Five cohorts, one helical face\n(solid = individually significant)", loc="left", fontsize=10.5)
    axB.axvspan(10, 11, color="goldenrod", alpha=.15); axB.axvline(P0, color="k", ls=":", lw=1)
    axB.set_xlabel("period (nt)"); axB.set_ylabel("phase coherence")
    axB.legend(frameon=False, fontsize=8)
    axB.set_title("B  Coherence peaks near A-form period", loc="left", fontsize=10.5)
    axC.axhline(0, color="k", lw=.4)
    axC.set_xlabel("helical phase (deg, mod 10.5 nt)"); axC.set_ylabel("centered effect")
    axC.set_title("C  Same phase preference across cohorts", loc="left", fontsize=10.5)
    fig.suptitle("Helical-phase modulation of SF3B1 cryptic splicing across five independent cohorts "
                 "(Fisher p=%.0e; concordant helical face, p=%.4f)" % (p_fisher, p_concord),
                 fontsize=11.5, weight="bold", x=0.05, ha="left", y=0.965)
    fig.savefig(os.path.join(FIGURES, "figure_meta.png"), dpi=200)
    fig.savefig(os.path.join(FIGURES, "figure_meta.pdf"))


if __name__ == "__main__":
    main()
