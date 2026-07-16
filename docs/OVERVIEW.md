# Overview — start here

*A one-page orientation for a scientist evaluating this work. Plain language, honest
bottom line, and what we're asking.*

## The claim, in one sentence

In SF3B1-mutant cancers, which cryptic 3′ splice site gets activated appears to be
modulated by the **helical phase of the branch-point-to-3′-splice-site distance** — a
rotational/positional property of the intron that energy-based structure tools do not
model — and this signal reproduces across five independent patient cohorts.

## Why it might matter

SF3B1 (and U2AF1, SRSF2) mutations are among the most recurrent drivers in myeloid
malignancy and drive reproducible aberrant splicing. Current tools predict RNA structure
by minimizing free energy, and the energy-based literature on SF3B1 cryptic sites openly
contradicts itself (one study finds these sites *more* structured, another *less*). If the
disease signal lives in a **positional/phase** property rather than a thermodynamic one,
that contradiction is expected — and a phase-aware method could see what energy methods miss.

## What we actually found

- Energy/structure metrics (folding free energy, acceptor strength) **do not** separate
  SF3B1-sensitive introns from matched controls (AUC ≈ 0.51).
- A complex-plane (phasor) analysis of cryptic-usage change (ΔPSI) against the
  branch-point-to-3′ss distance shows significant **phase coherence at the A-form helical
  period (~10.5 nt)**, pre-registered.
- It reproduces across **five independent cohorts** (DeBoever 2015; 2025 precursor-structure
  study; Alsafadi 2016; SUGP1 2025; pan-cancer 2026). All five prefer the **same helical
  face** (preferred phases +126° to +171°). Three reach individual significance; two are
  underpowered but concordant. **Cross-cohort phase-concordance p = 0.0014.**

See `figures/figure_meta.png`. Reproduce the headline in seconds:
`cd pipeline && python step5_meta_analysis.py`.

## The honest bottom line

The effect is **real and reproducible but modest** (phase coherence 0.06–0.19). It is a
correlational signal from predicted branch points; it is one contributor alongside
branch-point strength, polypyrimidine tract, and distance — not "the" mechanism. What makes
it credible is not the p-values but the audit trail: three hypotheses were tested, **two were
rejected on our own controls** (a structural-periodicity rule for junction geometry that
turned out to be ribosomal pseudo-replication; a degeneracy classifier that turned out to be definitional
leakage — both in `rejected_hypotheses/`), and only the phase result survived pre-registration,
a leakage audit, a specificity control, a branch-point-method control, and multi-cohort
replication. Full limitations are in `docs/LIMITATIONS.md`; what is and isn't novel is in
`docs/PRIOR_ART.md`.

## What we're asking

Two specific things from a domain expert:

1. **Is the finding credible, and is it novel?** Have you seen helical-phase modulation of
   SF3B1 (or any spliceosome-mutant) 3′-splice-site selection reported? If it's known, we
   want to know now (see `docs/PRIOR_ART.md`).
2. **Is the validation plan sound?** The two experiments we think would make this
   kill-or-confirm are (a) repeating the analysis on **experimentally-mapped branch points**
   (lariat-seq atlases) to remove the prediction dependency, and (b) a **periodic-shift
   experiment**: sliding the branch-point-to-3′ss distance by ~5 nt (half a helical turn)
   should flip a site's SF3B1-sensitivity, ~10–11 nt (a full turn) should preserve it.

If it holds up to your scrutiny, we'd value your input on the NIH TRDNT Phase I submission
(`submission/`) and, if you're willing, being named as a scientific advisor.
