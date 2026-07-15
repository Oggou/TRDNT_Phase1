"""
REJECTED HYPOTHESIS 2 -- "splice-site selection degeneracy" classifier.

We hypothesized that SF3B1-sensitive introns have a more degenerate 3' acceptor
landscape (more competing AGs) than controls. A classifier appeared to separate the
classes well -- but this was definitional leakage: "sensitive" introns are *defined*
by having an activatable cryptic AG 10-30 nt upstream of the canonical site, and that
AG sits inside the scan window. This script demonstrates the leakage directly and
rejects the hypothesis.

Diagnostic: count AG dinucleotides inside vs outside the cryptic zone (10-30 nt upstream
of the canonical 3'ss), for sensitive (annotated) vs control introns. If the signal is
only inside the cryptic zone, it is the defining feature, not biology.
"""
import os
import numpy as np
from scipy.stats import mannwhitneyu

import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'pipeline'))
from config import DATA


def read_fasta(path, tag):
    out, k = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:]
        elif k and len(line) >= 50:
            out.append((tag, line.upper()))
    return out


def ag_count(seq, lo, hi):
    return sum(1 for p in range(lo, hi) if p + 1 < len(seq) and seq[p:p + 2] == "AG")


def auc(a, b):
    return mannwhitneyu(a, b, alternative="greater").statistic / (len(a) * len(b))


def main():
    seqs = (read_fasta(os.path.join(DATA, "annot_intron_seq.fa"), 1)
            + read_fasta(os.path.join(DATA, "control_intron_seq.fa"), 0))
    # 50-nt window, canonical 3'ss AG at index 48; cryptic zone (10-30 nt up) = indices 18..38
    inside = {1: [], 0: []}
    outside = {1: [], 0: []}
    for tag, s in seqs:
        inside[tag].append(ag_count(s, 18, 39))
        outside[tag].append(ag_count(s, 0, 18) + ag_count(s, 39, 48))
    ai = auc(inside[1], inside[0])
    ao = auc(outside[1], outside[0])
    print(f"  AG count INSIDE cryptic zone (10-30 nt up):  AUC = {ai:.3f}  (definitional)")
    print(f"  AG count OUTSIDE cryptic zone:               AUC = {max(ao, 1 - ao):.3f}  (no signal)")
    print("  -> the 'degeneracy' signal is the defining cryptic AG itself. Hypothesis rejected.")
    print("     (The surviving result -- helical phase of the branch-point distance -- is")
    print("      immune to this leakage: dPSI and bp_dist are independent measurements.)")


if __name__ == "__main__":
    main()
