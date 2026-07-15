# Prior art — what is known, and what we believe is new

We are not RNA-splicing specialists, and this literature is large. This note states plainly
what we know is established and what we believe is novel, precisely so a domain expert can
correct us. **If the novel claim below is already published, we want to know before we build
on it.**

### Established (not our contribution)

- **Helical (~10–11 nt) periodicity is ubiquitous in nucleic-acid biology** — nucleosome
  positioning, DNA looping/bending, transcription-factor-site phasing. Any helical-period
  signal must be distinguished from this background (see `docs/LIMITATIONS.md`, item 1).
- **SF3B1 mutations shift branch-point selection.** SF3B1 mutants use an alternative branch
  point and activate cryptic 3′ splice sites ~10–30 nt upstream of the canonical site
  (Darman et al. 2015, *Cell Reports*; DeBoever et al. 2015, *PLoS Comput Biol*;
  Alsafadi et al. 2016, *Nat Commun*).
- **SF3B1-sensitive sites have weak branch points / polypyrimidine tracts.** A recognized
  feature of the sensitive class.
- **Energy/accessibility analyses of SF3B1 cryptic sites exist — and disagree.** One reports
  the sites are *more* sequestered in secondary structure (Kesarwani et al. 2016, *Oncogene*);
  a 2025 study reports the sensitive junctions are *less* structured / more flexible. This
  contradiction is part of our motivation.

### What we believe is new (please check us)

To our knowledge, the following has **not** been reported: that SF3B1-induced cryptic
3′-splice-site usage is modulated by the **helical phase of the branch-point-to-3′ss distance**
— i.e., that the rotational register of the 3′ splice site relative to the branch point on the
A-form helix, rather than any thermodynamic property, carries a reproducible, disease-specific
signal; and that this signal is **phase-concordant across five independent SF3B1 cohorts**
(same preferred helical face) while energy/structure metrics do not separate the same sites.

The analytical framing — using a **complex-plane / phasor** statistic (which preserves the
phase argument) rather than a magnitude statistic — is what surfaced the signal cleanly; a
real-valued periodogram understated it.

### The specific questions for a reviewer

1. Is helical-phase (rotational-register) modulation of spliceosome-mutant 3′-splice-site
   selection reported anywhere we've missed?
2. Is there a known structural reason (from U2/SF3B1–branch-point cryo-EM) to expect a
   preferred rotational face for 3′ss presentation — i.e., a mechanistic anchor for the
   ~+155° preferred phase we observe?
3. Are there experimentally-mapped branch-point datasets (lariat-seq) you would trust for the
   orthogonal-branch-point replication we propose?
