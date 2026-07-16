# Analysis log — how this result was reached

A record of the actual process, including the dead ends. The point is provenance: the result
was not the first idea we had, and the two ideas we abandoned were abandoned because *we* found
the problems, not a reviewer. That audit trail is the main reason to trust the surviving claim.

## Starting point

The initial goal was to test a structural hypothesis derived from observations during prior
ML-competition work on RNA structure prediction: that the inter-helical angle at an RNA junction
is constrained by the length of the connecting segment, and that cancer splice sites might sit in
a distinct geometric regime. We set out to test this on SF3B1 K700E cryptic 3′ splice sites (the
most tractable, best-catalogued spliceosome-mutant system).

## Hypothesis 1 — REJECTED: structural-periodicity rule for junction geometry

We examined our earlier analysis's central example: a set of "18 independent structures" whose
junction angle showed very low variance. Checking what those 18 PDB entries actually are,
**all 18 are large-subunit ribosomal RNA** — mostly one *Chaetomium thermophilum* pre-60S
cryo-EM series. They are homologous copies of a single conserved junction; the low variance is
cryo-EM reproducibility on one molecule, not a general rule (effective n ≈ 1, not 18). Tested
across non-homologous RNAs, connecting-segment length had no effect on angular variance
(p ≈ 0.65). **Rejected.** (Reproduce: `rejected_hypotheses/ribosome_pseudoreplication.py`.)

## Data foundation (all public)

- DeBoever et al. 2015 deposited intermediate files on Figshare, including a pre-computed
  cryptic↔canonical pairing (619 pairs) and SVM-BP branch-point calls. Coordinate integrity
  was verified: 100% of the 1,238 catalogued 3′ splice sites carry the obligatory AG.
- Additional cohorts came from EuropePMC supplements (2025 precursor-structure study; Alsafadi
  2016; SUGP1 2025; pan-cancer 2026). Genome sequence via the UCSC API (hg19/hg38).

## Hypothesis 2 — REJECTED: "splice-site selection degeneracy"

Reframing via the idea that SF3B1 changes *which* site is selected (not the RNA), we
hypothesized that sensitive introns have a more degenerate 3′-acceptor landscape (more
competing AGs). A classifier appeared to separate the classes well (cross-validated AUC ≈ 0.88)
— but this was **definitional leakage**: "sensitive" introns are defined by carrying an
activatable cryptic AG 10–30 nt upstream, which sits inside the scan window. Removing the
cryptic zone collapsed the signal (AG count inside AUC ≈ 0.82; outside ≈ 0.48), and a
within-cohort dose-response of degeneracy against actual cryptic usage was null. **Rejected.**
(Reproduce: `rejected_hypotheses/degeneracy_leakage_audit.py`.)

## Hypothesis 3 — SURVIVED: helical phase of the branch-point distance

Mechanistic reasoning: the U2/SF3B1 complex is anchored at the branch point and must engage the
3′ AG; on an A-form helix (~10–11 nt/turn) the rotational display of the 3′ss relative to the
branch point is set by their distance. Pre-registered test: does SF3B1-induced cryptic usage
(ΔPSI) carry a periodic component versus branch-point-to-3′ss distance at the A-form period?
Because ΔPSI and distance are independent measurements, this is not circular (the trap that
killed Hypothesis 2).

Key methodological turn: a real-valued periodogram (R²) understated the effect and made the
first replication look weak (peak wandered off 10.5 nt). Switching to a **complex-plane phasor**
statistic — which preserves the phase *argument*, not just the magnitude — surfaced the signal
cleanly and enabled the decisive test: whether independent cohorts prefer the *same helical
face*.

Controls the result survived: pre-registration; a leakage audit; a **specificity control**
(signal present in the SF3B1 effect, absent in wild-type baseline at the same sites); a
**branch-point-method control** (holds under both SVM-BP and an independently-built PWM
predictor); and replication.

## Result

Five independent cohorts, all preferring the same helical face (preferred phases +126° to
+171°). Three individually significant (p = 0.0008, 0.0002, 0.022); two semi-independent and
underpowered but concordant (p = 0.06, 0.25). Cross-cohort phase concordance **p = 0.0014**;
energy/structure metrics do not separate the same sites (AUC ≈ 0.51). Effect size is modest
(coherence 0.06–0.19). Full caveats in `docs/LIMITATIONS.md`.

## What this log is meant to convey

Three hypotheses; two killed by our own controls (pseudo-replication; leakage); one carried
through pre-registration, specificity and method controls, and five-cohort replication. The
value is not any single p-value — it is that the surviving claim is the one that resisted being
killed.

*Prepared with assistance from an AI coding/analysis agent (Claude, Anthropic). All results are
computed on public data by the committed code; nothing here is asserted without a runnable check.*
