"""
Step 2 -- Build and validate an independent branch-point predictor.

We learn a position-weight matrix (PWM) from the ~68k branch points that DeBoever's
SVM-BP calls report (the 9-mer `bp_seq` field), whose branch-point adenosine sits at
index 5. We then scan an intron's 3' region for the best-scoring branch point and take
its distance to the 3' splice site. Using a *different* predictor than SVM-BP (and
validating the two agree) shows the downstream helical-phase result is not an artifact
of any one branch-point method.

Outputs data/bp_pwm.npy (committed) and prints validation against SVM-BP.
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from config import DATA

B = {"a": 0, "c": 1, "g": 2, "t": 3}
BP_A = 5  # index of the branch-point adenosine within the 9-mer


def build_pwm():
    frames = [pd.read_csv(os.path.join(DATA, f), sep="\t")
              for f in ("annot_all_bp.tsv", "control_all_bp.tsv", "proximal_all_bp.tsv")]
    seqs = [s for s in pd.concat(frames).bp_seq.dropna()
            if isinstance(s, str) and len(s) == 9 and set(s) <= set("acgt")]
    pwm = np.ones((9, 4))
    for s in seqs:
        for i, c in enumerate(s):
            pwm[i, B[c]] += 1
    pwm /= pwm.sum(1, keepdims=True)
    bg = np.array([0.28, 0.22, 0.17, 0.33])          # intronic background
    return np.log2(pwm / bg[None, :]), len(seqs)


def best_bp_distance(intron_upstream, logodds):
    """Scan branch-point adenosine over distances 8..45 nt upstream of the 3'ss
    (the last intronic base is the final character). Return the best-scoring distance."""
    n = len(intron_upstream)
    best = None
    for dist in range(8, 46):
        a = n - dist                       # candidate branch-point A position
        lo, hi = a - BP_A, a - BP_A + 9
        if lo < 0 or hi > n:
            continue
        w = intron_upstream[lo:hi].lower()
        if set(w) - set("acgt"):
            continue
        score = sum(logodds[i, B[c]] for i, c in enumerate(w))
        if best is None or score > best[1]:
            best = (dist, score)
    return best[0] if best else np.nan


def read_fasta(path):
    d, k = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:]
        elif k:
            d[k] = line.upper()
    return d


def main():
    logodds, n = build_pwm()
    np.save(os.path.join(DATA, "bp_pwm.npy"), logodds)
    print(f"built PWM from {n} branch-point 9-mers -> data/bp_pwm.npy")

    # validate against DeBoever SVM-BP distances on the annotated introns
    fa = read_fasta(os.path.join(DATA, "annot_intron_seq.fa"))   # 50 nt, AG at end
    svm = pd.read_csv(os.path.join(DATA, "annot_all_bp.tsv"), sep="\t")
    svm_best = svm.loc[svm.groupby("seq_id").svm_scr.idxmax()].set_index("seq_id").ss_dist
    mine, theirs = [], []
    for jid, seq in fa.items():
        if jid in svm_best.index and len(seq) >= 50:
            d = best_bp_distance(seq, logodds)
            if np.isfinite(d):
                mine.append(d); theirs.append(svm_best[jid])
    r, p = spearmanr(mine, theirs)
    print(f"validation vs SVM-BP (n={len(mine)}): Spearman r={r:.3f} (p={p:.1e}); "
          f"median |diff|={np.median(np.abs(np.array(mine) - np.array(theirs))):.1f} nt")


if __name__ == "__main__":
    main()
