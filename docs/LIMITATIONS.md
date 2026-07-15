# Limitations and threats to validity

Stated upfront and unflinchingly, because that is what makes the rest trustworthy. If you
are evaluating this work, these are the places to push.

### 1. The ~10.5-nt period is ubiquitous in nucleic-acid biology

Helical (~10–11 bp) periodicity appears in nucleosome positioning, DNA looping, and
transcription-factor-site phasing. The single most important alternative explanation for our
signal is that it reflects some generic helical/nucleosomal periodicity rather than
branch-point–anchored splice-site geometry.

**What defends against it:** the periodicity is present in the SF3B1 *effect* (ΔPSI) and
absent in wild-type baseline splicing at the same sites — a generic periodicity should appear
in both. **What we have not yet done:** shown directly that the signal is branch-point-anchored
and not nucleosome-anchored (e.g., that it does not track nucleosome occupancy, and does not
appear in matched exonic windows). This is the first control we would add.

### 2. All branch points are predicted, from one model shared across cohorts

Branch-point-to-3′ss distances come from a position-weight-matrix predictor (learned from
~70k SVM-BP calls). The same predictor feeds all five cohorts, so a systematic bias in it is
a shared dependency.

**What defends against it:** the predictor agrees with the independent SVM-BP method
(Spearman 0.44), the discovery result holds under *both* predictors, and the permutation test
controls for the distance distribution. **What would close it:** repeating the analysis on
**experimentally-mapped branch points** (lariat-seq atlases; e.g. Mercer 2015, Pineda 2018).
If the phase signal survives on orthogonally-measured branch points, this concern is gone.

### 3. The effect is modest

Phase coherence is 0.06–0.19 across cohorts — helical phase explains a small fraction of the
variance in cryptic usage. It is **one contributor** alongside branch-point strength,
polypyrimidine-tract strength, and branch-point distance, not a dominant determinant. The
strength of the result is its *reproducibility and phase concordance across cohorts*, not its
effect size. Any framing that implies helical phase is "the" mechanism overstates it.

### 4. Cohorts 4 and 5 are semi-independent and underpowered

SUGP1 (2025) and the pan-cancer set (2026) are restricted to events disjoint from the
discovery catalog, but the field's cryptic-site catalogs share lineage, so their independence
is partial. Both are individually underpowered (p = 0.06 and 0.25); the pan-cancer set pools
two SF3B1 hotspots (R625 and K700). They strengthen the *concordance* test (same helical face)
but should not be counted as fully independent significant replications. The honest core is
**three powered cohorts plus two concordant ones.**

### 5. The signal is correlational, not yet causal

We observe an association between helical phase and cryptic-usage change. We have not shown
that changing the phase changes the outcome. The proposed **periodic-shift experiment**
(sliding the branch-point-to-3′ss distance by ~5 nt vs. ~10–11 nt and measuring the change in
SF3B1-sensitivity) is what would convert this from correlation to a causal, periodic response.

### 6. The exact period is not pinned to nucleotide precision

We pre-registered the A-form period (10.5 nt) and test there. The per-cohort coherence peaks
fall in a helical-scale band (roughly one turn) but do not all sit exactly at 10.5 nt; the
underlying period is not resolved to single-nucleotide precision across cohorts. We treat "A-form
helical scale" as the claim, not "exactly 10.5 nt."

### 7. Scope of the platform claim

The validated result supports the **diagnostic** premise (a phase determinant of SF3B1
selection that energy tools miss). The **intervention** half of the platform (designing ASOs
that restore correct selection) and the **multi-disease** extension (myotonic dystrophy,
Huntington's) are hypotheses and aims, not demonstrated capability.
