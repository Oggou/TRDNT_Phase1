# Rejected hypotheses

Part of the analytical record. Three hypotheses were tested; two were rejected on our
own controls before the third was accepted. Documenting the rejections is deliberate —
it is what makes the surviving result trustworthy.

### 1. "Tight vs loose junction" crystal-geometry rule — REJECTED (pseudo-replication)

Claim: a loop-length signature (1,4,7) yields deterministic RNA junction geometry across
"18 independent crystal structures." Reality: those 18 PDB entries are homologous copies
of a single conserved large-subunit ribosomal RNA junction (mostly one *Chaetomium
thermophilum* pre-60S cryo-EM series). The tiny angular variance reflects cryo-EM
reproducibility on one molecule; effective sample size ≈ 1. The general "phase
commensurability of loop lengths" rule showed **no** effect on angular variance when
tested across non-homologous RNAs (p ≈ 0.65).

Run: `python ribosome_pseudoreplication.py` (queries RCSB for the 18 PDB IDs).

### 2. "Splice-site selection degeneracy" classifier — REJECTED (definitional leakage)

Claim: SF3B1-sensitive introns have a more degenerate 3' acceptor landscape than controls.
A classifier appeared to separate the classes (cross-validated AUC ≈ 0.88), but this was
leakage: "sensitive" introns are *defined* by carrying an activatable cryptic AG 10–30 nt
upstream, which sits inside the scan window. Removing the cryptic zone collapses the signal
(AG count inside the zone AUC ≈ 0.82; outside AUC ≈ 0.48). A within-cohort dose-response of
degeneracy against actual cryptic usage was null.

Run: `python degeneracy_leakage_audit.py` (uses public DeBoever intron sequences).

### 3. Helical-phase determinant of cryptic activation — ACCEPTED

The surviving result (see the top-level README). It is immune to the leakage that killed
(2), because the SF3B1 effect (dPSI) and the branch-point-to-3′ss distance are independent
measurements. Pre-registered, significant in three independent cohorts, with concordant
preferred phase.

### A note on coordinate conventions (SUGP1 / pan-cancer)

Two of the five cohorts (SUGP1 2025; pan-cancer 2026) initially failed the AG-integrity
check (~50–74% AG) when their *alternative-junction* coordinate columns were used. Parsing
the authoritative *event-id* field instead (DeBoever's coordinate convention) restores 100%
AG, and both are included as semi-independent cohorts (events disjoint from the discovery
catalog). They are individually underpowered — SUGP1 p ≈ 0.06; pan-cancer p ≈ 0.25, the
latter pooling two SF3B1 hotspots (R625 and K700) across TCGA/ICGC — but both prefer the
same helical face as the three powered cohorts, and they strengthen the cross-cohort phase-
concordance test. Nothing was dropped for being null; the AG-integrity check is a validity
filter, not an effect-related selection.
