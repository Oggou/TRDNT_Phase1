"""
Step 4 -- Four independent replication cohorts.

  (a) 2025 precursor-structure study (MDS patient + K562 isogenic K700E), hg38.
      rMATS A3SS table; cryptic 3'ss = the "long" (upstream) acceptor; effect = dPSI.
  (b) Alsafadi et al. 2016 (SF3B1-mutant uveal melanoma), hg19.
      Differential-junction table; Type == "Acceptor"; effect = Log2FC.
  (c) SUGP1 2025 (K562 SF3B1-K700E vs 298 controls), hg19. Events not overlapping the
      DeBoever catalog only; effect = PSI(K700E) - mean(control).
  (d) Pan-cancer 2026 (TCGA/ICGC/Oxford; UVM, SKCM, MDS, CLL), hg19. Events not
      overlapping the DeBoever catalog only; effect = dPSI(mutant - wild-type).

Cohorts (c) and (d) are semi-independent (their events are disjoint from the discovery
catalog) and individually underpowered; they prefer the same helical face but do not each
reach individual significance (see step5's meta-analysis). All four write results/cohort_*.csv.
For (c)/(d) the authoritative "event id" coordinate field is parsed (100% carry the
obligatory AG); their alternative-junction columns use an inconsistent convention.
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


def _deboever_cryptic_keys():
    """3'ss locations (chrom:start-end) of DeBoever cryptic junctions, to exclude
    overlaps and keep the extra cohorts' geometry independent of the discovery set."""
    keys = set()
    for line in open(os.path.join(DATA, "proximal_to_annot.tsv")):
        for j in line.split():
            keys.add(j.rsplit(":", 1)[0])
    return keys


def _build_from_coords(df, logodds, label, outname):
    """df has columns chrom, a, b, strand, effect (DeBoever coordinate convention).
    Batch-fetches 100 nt introns up to each 3'ss, keeps AG-confirmed sites, computes
    branch-point distances, and emits the cohort table."""
    df = df.dropna(subset=["chrom", "effect"]).copy()
    jobs = []
    for _, r in df.iterrows():
        anchor = (int(r.b) - 1) if r.strand == "+" else (int(r.a) - 1)
        if r.strand == "+":
            jobs.append(("hg19", r.chrom, anchor - 99, anchor + 1, "+"))
        else:
            jobs.append(("hg19", r.chrom, anchor, anchor + 100, "-"))
    df["seq"] = fetch_many(jobs)
    df = df[df.seq.notna() & (df.seq.str.len() >= 100) & (df.seq.str[-2:] == "AG")]
    rows = [dict(bp_dist=best_bp_distance(s, logodds), effect=e)
            for s, e in zip(df.seq, df.effect)]
    rows = [r for r in rows if np.isfinite(r["bp_dist"])]
    _emit(rows, label, outname)


def cohort_sugp1(logodds):
    """SUGP1 2025 -- 295 cryptic events, SF3B1_K700E_1 vs 298 control PSI columns.
    Restricted to events not overlapping the DeBoever catalog (independent geometry)."""
    df = pd.read_excel(os.path.join(DATA, "sugp1_table_s5.xlsx"), header=2)
    df = df[df["Alternative event ID"].astype(str).str.contains("chr")].copy()
    ctrl = [c for c in df.columns if str(c).lower().startswith("control")]
    df["effect"] = df["SF3B1_K700E_1"].astype(float) - df[ctrl].astype(float).mean(1)
    df["ev"] = df["Alternative event ID"].astype(str).str.replace(" ", "")
    df = df[~df.ev.isin(_deboever_cryptic_keys())].copy()
    coords = df.ev.str.extract(r"(chr[\w]+):(\d+)-(\d+)")
    df["chrom"], df["a"], df["b"] = coords[0], coords[1].astype(float), coords[2].astype(float)
    df["strand"] = df["strand"].astype(str)
    _build_from_coords(df, logodds, "SUGP1 2025 (K700E)", "cohort_sugp1_2025.csv")


def cohort_pancancer(logodds):
    """Pan-cancer 2026 -- TCGA/ICGC/Oxford SF3B1-mutant cryptic 3'ss, effect = dPSI(MUT-WT).
    Restricted to events not overlapping the DeBoever catalog (independent geometry)."""
    df = pd.read_excel(os.path.join(DATA, "adz8289_table_s2.xlsx"), header=20)
    df = df[df["Events id"].astype(str).str.contains("chr")].copy()
    eff = "ΔPSI (MUT-WT)"
    coords = df["Events id"].astype(str).str.replace(" ", "").str.extract(r"(chr[\w]+):(\d+)-(\d+)")
    df["chrom"], df["a"], df["b"] = coords[0], coords[1].astype(float), coords[2].astype(float)
    df["ev"] = df.chrom + ":" + df.a.astype("Int64").astype(str) + "-" + df.b.astype("Int64").astype(str)
    df = df[~df.ev.isin(_deboever_cryptic_keys())].copy()
    df["strand"] = df["Strand"].astype(str); df["effect"] = df[eff]
    _build_from_coords(df, logodds, "Pan-cancer 2026 (TCGA/ICGC)", "cohort_pancancer_2026.csv")


def _emit(rows, label, outname):
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RESULTS, outname), index=False)
    _, coh, ang = resultant(out.bp_dist, out.effect, A_FORM_PERIOD)
    _, p = permutation_p(out.bp_dist.values, out.effect.values, A_FORM_PERIOD)
    print(f"{label}: n={len(out)}  coherence={coh:.3f}  "
          f"phase={np.degrees(ang):+.0f} deg  p={p:.4f}")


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
    cohort_sugp1(logodds)
    cohort_pancancer(logodds)


if __name__ == "__main__":
    main()
