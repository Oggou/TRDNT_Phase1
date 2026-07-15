"""Shared complex-plane (phasor) helical-phase statistics.

Each junction contributes a phasor exp(i * 2*pi * d / P) at branch-point-to-3'ss
distance d and period P, weighted by the (mean-centered) SF3B1 effect. The complex
resultant's magnitude is phase coherence; its argument is the preferred helical face.
Significance is by permutation of the effect labels (distances held fixed), which
controls for the distance distribution.
"""
import numpy as np


def resultant(dist, effect, period):
    """Return (Z, coherence, angle) for the effect-weighted complex resultant."""
    dist = np.asarray(dist, float)
    effect = np.asarray(effect, float)
    theta = 2 * np.pi * dist / period
    w = effect - effect.mean()
    Z = np.sum(w * np.exp(1j * theta))
    coherence = np.abs(Z) / np.sum(np.abs(w))
    return Z, coherence, np.angle(Z)


def permutation_p(dist, effect, period, n=5000, seed=0):
    """Permutation p-value for the coherence at `period` (shuffle effect labels)."""
    dist = np.asarray(dist, float)
    effect = np.asarray(effect, float)
    _, obs, _ = resultant(dist, effect, period)
    rng = np.random.RandomState(seed)
    denom = np.sum(np.abs(effect - effect.mean()))
    null = [np.abs(resultant(dist, rng.permutation(effect), period)[0]) / denom
            for _ in range(n)]
    return obs, (np.sum(np.array(null) >= obs) + 1) / (n + 1)


def coherence_spectrum(dist, effect, periods):
    return np.array([resultant(dist, effect, P)[1] for P in periods])
