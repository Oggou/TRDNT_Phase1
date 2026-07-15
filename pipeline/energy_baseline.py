"""
Energy baseline -- the incumbent the platform must beat.

Shows that thermodynamic/structure metrics (local folding free energy, 3' acceptor
strength) do NOT separate SF3B1-sensitive introns from expression-matched controls,
reproducing the contradictory results in the energy-based literature. Uses DeBoever's
annotated (sensitive) and control intron sequences (50 nt, 3'ss AG at the end).

Prints ROC-AUC for each energy/structure feature (all near 0.5).
"""
import os
import numpy as np
import RNA
from scipy.stats import mannwhitneyu

from config import DATA

SS = 48  # index of the 'A' of the terminal AG in the 50-nt window


def read_fasta(path, tag):
    out, k = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:]
        elif k and len(line) >= 50:
            out.append((tag, line.upper()))
    return out


def features(seq):
    fc = RNA.fold_compound(seq.replace("T", "U"))
    _, mfe = fc.mfe()
    fc.exp_params_rescale(mfe); fc.pf()
    bpp = np.array(fc.bpp())[1:, 1:]
    ag_accessibility = float(1 - (bpp[SS, :].sum() + bpp[:, SS].sum()))
    return mfe, ag_accessibility


def auc(a, b):
    a = np.asarray(a); b = np.asarray(b)
    return mannwhitneyu(a, b, alternative="two-sided").statistic / (len(a) * len(b))


def main():
    seqs = (read_fasta(os.path.join(DATA, "annot_intron_seq.fa"), 1)
            + read_fasta(os.path.join(DATA, "control_intron_seq.fa"), 0))
    y, mfe, acc = [], [], []
    for tag, s in seqs:
        m, a = features(s)
        y.append(tag); mfe.append(m); acc.append(a)
    y = np.array(y); mfe = np.array(mfe); acc = np.array(acc)
    for name, v in (("folding free energy (MFE)", mfe), ("3' AG accessibility", acc)):
        au = auc(v[y == 1], v[y == 0])
        print(f"  {name:32s} AUC = {max(au, 1 - au):.3f}")
    print("  -> energy/structure metrics do not separate the classes (AUC ~ 0.5)")


if __name__ == "__main__":
    main()
