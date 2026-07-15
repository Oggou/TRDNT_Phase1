"""
Step 4 -- Two independent replication cohorts.

  (a) 2025 precursor-structure study (MDS patient + K562 isogenic K700E), hg38.
      rMATS A3SS table; cryptic 3'ss = the "long" (upstream) acceptor; effect = dPSI.
  (b) Alsafadi et al. 2016 (SF3B1-mutant uveal melanoma), hg19.
      Differential-junction table; Type == "Acceptor"; effect = Log2FC.

Writes results/cohort_replication_2025.csv and results/cohort_alsafadi_2016.csv.
A fourth candidate (SUGP1 2025) was excluded during development because only ~50% of
its extracted acceptors carried the obligatory AG dinucleotide (a coordinate-convention
mismatch we could not resolve); see rejected_hypotheses/README.md.
"""
import os
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
from config import DATA, RESULTS, A_FORM_PERIOD
from genome import fetch_many, rc
from step2_build_bp_predictor import best_bp_distance
from phasor import resultant, permutation_p

INTRON_NT = 55


def _mean_levels(x):
    try:
        return np.mean([float(v) for v in str(x).split(",") if v not in ("", "NA", "nan")])
    except Exception:
        return np.nan


def cohort_2025(logodds):
    df = pd.read_excel(os.path.join(DATA, "media-1.xlsx"), "Supp_Table_2")
    df["L1"] = df.IncLevel1.apply(_mean_levels)
    df["L2"] = df.IncLevel2.apply(_mean_levels)
    df["dpsi"] = df.L1 - df.L2
    df = df[df.FDR < 0.05].copy()
    df["ss3"] = np.where(df.strand == "+", df.longExonStart_0base, df.longExonEnd)
    df["key"] = df.chr + ":" + df.ss3.astype(str) + ":" + df.strand
    df = df.sort_values("FDR").drop_duplicates("key")

    jobs = []
    for _, r in df.iterrows():
        if r.strand == "+":
            jobs.append(("hg38", r.chr, int(r.ss3) - INTRON_NT, int(r.ss3), "+"))
        else:
            jobs.append(("hg38", r.chr, int(r.ss3), int(r.ss3) + INTRON_NT, "-"))
    df["seq"] = fetch_many(jobs)
    return _finish(df, "dpsi", logodds, "Replication 2025 (MDS/K562)",
                   "cohort_replication_2025.csv")


def cohort_alsafadi(logodds):
    df = pd.read_excel(os.path.join(DATA, "ncomms10615-s2.xlsx"), header=1)
    df = df[df.Type == "Acceptor"].copy()
    jobs = []
    for _, r in df.iterrows():
        if r.Strand == "+":
            jobs.append(("hg19", r.Chr, int(r.Pos2) - INTRON_NT, int(r.Pos2), "+"))
        else:
            jobs.append(("hg19", r.Chr, int(r.Pos1), int(r.Pos1) + INTRON_NT, "-"))
    df["seq"] = fetch_many(jobs)
    return _finish(df, "Log2FC", logodds, "Alsafadi 2016 (uveal melanoma)",
                   "cohort_alsafadi_2016.csv")


def _finish(df, effect_col, logodds, label, outname):
    df = df[df.seq.notna() & (df.seq.str.len() >= INTRON_NT)].copy()
    df = df[df.seq.str[-2:] == "AG"].copy()          # AG integrity check
    df["bp_dist"] = df.seq.apply(lambda s: best_bp_distance(s, logodds))
    df = df.dropna(subset=["bp_dist", effect_col])
    out = pd.DataFrame({"bp_dist": df.bp_dist.values.astype(float),
                        "effect": df[effect_col].values.astype(float)})
    out.to_csv(os.path.join(RESULTS, outname), index=False)
    _, coh, ang = resultant(out.bp_dist, out.effect, A_FORM_PERIOD)
    _, p = permutation_p(out.bp_dist.values, out.effect.values, A_FORM_PERIOD)
    print(f"{label}: n={len(out)}  coherence={coh:.3f}  "
          f"phase={np.degrees(ang):+.0f} deg  p={p:.4f}")


def main():
    logodds = np.load(os.path.join(DATA, "bp_pwm.npy"))
    cohort_2025(logodds)
    cohort_alsafadi(logodds)


if __name__ == "__main__":
    main()
