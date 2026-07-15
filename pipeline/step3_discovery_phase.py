"""
Step 3 -- Discovery cohort (DeBoever 2015; CLL / breast / uveal melanoma).

For each SF3B1 cryptic 3' splice site:
  * effect  = dPSI = mean cryptic usage in SF3B1-mutant minus wild-type samples
  * bp_dist = branch-point-to-3'ss distance from the PWM predictor (step 2)
dPSI and bp_dist are independent measurements, so the phase test is not circular.

Writes results/cohort_discovery_deboever.csv and prints the phase-coherence test.
"""
import os
import numpy as np
import pandas as pd

from config import DATA, RESULTS, A_FORM_PERIOD
from genome import fetch_many
from step2_build_bp_predictor import best_bp_distance
from phasor import resultant, permutation_p

INTRON_NT = 100  # intronic window fetched upstream of each 3'ss


def parse(junction):
    loc, strand = junction.rsplit(":", 1)
    chrom, rng = loc.split(":")
    s, e = rng.split("-")
    return chrom, int(s), int(e), strand


def main():
    logodds = np.load(os.path.join(DATA, "bp_pwm.npy"))

    # dPSI per cryptic junction
    s01 = pd.read_csv(os.path.join(DATA, "file_s01.tsv"), sep="\t")
    mut = set(s01[s01["SF3B1 mutated"] == True]["Sample Name"])
    wt = set(s01[s01["SF3B1 mutated"] == False]["Sample Name"])
    psi = pd.read_csv(os.path.join(DATA, "brca_cll_um_psi.tsv"), sep="\t", index_col=0)
    mc = [c for c in psi.columns if c in mut]
    wc = [c for c in psi.columns if c in wt]
    dpsi = (psi[mc].mean(1) - psi[wc].mean(1))

    junctions = list(psi.index)
    jobs = []
    for j in junctions:
        chrom, s, e, strand = parse(j)
        anchor = (e - 1) if strand == "+" else (s - 1)   # last intronic base (G of AG)
        if strand == "+":
            jobs.append(("hg19", chrom, anchor - INTRON_NT + 1, anchor + 1, "+"))
        else:
            jobs.append(("hg19", chrom, anchor, anchor + INTRON_NT, "-"))
    seqs = fetch_many(jobs)

    rows = []
    for j, seq in zip(junctions, seqs):
        if not seq or len(seq) < INTRON_NT or seq[-2:] != "AG":
            continue
        d = best_bp_distance(seq, logodds)
        if np.isfinite(d) and np.isfinite(dpsi.get(j, np.nan)):
            rows.append(dict(bp_dist=d, effect=dpsi[j]))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RESULTS, "cohort_discovery_deboever.csv"), index=False)

    _, coh, ang = resultant(df.bp_dist, df.effect, A_FORM_PERIOD)
    _, p = permutation_p(df.bp_dist.values, df.effect.values, A_FORM_PERIOD)
    print(f"Discovery (DeBoever): n={len(df)}  coherence={coh:.3f}  "
          f"phase={np.degrees(ang):+.0f} deg  p={p:.4f}")


if __name__ == "__main__":
    main()
