# Draft email to a prospective RNA-scientist advisor

*A starting point — personalize the bracketed parts. Keep it short; the repo is the
attachment, the email is the pitch. Fill in [NAME], [challenge name], and trim to taste.*

---

**Subject:** SF3B1 splice-site selection may be helical-phase modulated — sanity check?

Hi [NAME],

We crossed paths through [the CrunchDAO / <challenge name> challenge], where I placed
[Nth / among the winners]. I've been working on something in SF3B1-mutant splicing and would
value a domain expert's read before I take it further — you came to mind.

Short version: in SF3B1-mutant cancers, which cryptic 3′ splice site gets activated appears to
be modulated by the **helical phase of the branch-point-to-3′ss distance** — a rotational,
positional property that energy-based structure tools don't model. Energy metrics don't separate
sensitive from control introns (AUC ≈ 0.51); a phasor analysis of ΔPSI against branch-point
distance shows phase coherence at the A-form period (~10.5 nt), and it reproduces across five
independent SF3B1 cohorts, all preferring the same helical face (cross-cohort concordance
p = 0.0014). The effect is modest but consistent, it's pre-registered, and — importantly — I
tested and threw out two earlier hypotheses on my own controls before this one survived.

Everything is in one private repo (code, five-cohort data, figure, limitations, and prior-art
notes): [REPO LINK]. Start with `docs/OVERVIEW.md`; you can reproduce the headline number in
about ten seconds (`cd pipeline && python step5_meta_analysis.py`).

Two specific things I'd value your eyes on:
1. **Is it credible and is it novel?** Have you seen helical-phase modulation of
   spliceosome-mutant 3′-splice-site selection reported? If it's known, I'd rather learn that
   now (I list what I think is prior art in `docs/PRIOR_ART.md`).
2. **Is the validation plan sound?** I think the two decisive experiments are repeating the
   analysis on experimentally-mapped (lariat-seq) branch points, and a periodic-shift assay
   (sliding the branch-point-to-3′ss distance by ~5 nt vs. ~10–11 nt and reading out
   SF3B1-sensitivity).

If it holds up to your scrutiny, I'm preparing an NIH TRDNT Phase I submission and would be glad
to discuss whether you'd be open to being named as a scientific advisor — but mostly I want an
honest expert opinion on whether this is real.

Thanks for considering it,
[YOUR NAME]
[affiliation / contact]

---

*Tone notes:* lead with the ask for scrutiny, not the ask for a name — experts respond to
"tell me if I'm wrong" far more than to "endorse me." Don't oversell: "modest but consistent"
is the honest register and it reads as more credible than superlatives. The line about killing
your own hypotheses is worth keeping — it signals you're a careful collaborator, not someone
chasing a result.
