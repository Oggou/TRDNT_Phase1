"""Shared paths for the TRDNT Phase 1 pipeline. All paths are relative to the repo
root, so the pipeline runs unchanged wherever the repository is cloned."""
import os

ROOT     = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA     = os.path.join(ROOT, "data")       # downloaded + derived data (git-ignored except bp_pwm.npy)
RESULTS  = os.path.join(ROOT, "results")    # committed per-cohort tables + summaries
FIGURES  = os.path.join(ROOT, "figures")    # committed figures

for d in (DATA, RESULTS, FIGURES):
    os.makedirs(d, exist_ok=True)

# A-form RNA helical period used as the pre-registered test point (nt/turn).
A_FORM_PERIOD = 10.5

UCSC = "https://api.genome.ucsc.edu/getData/sequence"
