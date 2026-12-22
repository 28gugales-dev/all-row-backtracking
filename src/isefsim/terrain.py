"""Row layouts on rolling terrain (terrain varies across the rows only, constant along each axis)."""
from dataclasses import dataclass

import numpy as np


@dataclass
class Field:
    u: np.ndarray       # row axis positions, metres toward the west, increasing
    z: np.ndarray       # axis heights, metres
    width: float        # collector width ℓ, metres

    def __post_init__(self):
        self.u = np.asarray(self.u, float)
        self.z = np.asarray(self.z, float)
        assert self.u.ndim == 1 and self.u.shape == self.z.shape and np.all(np.diff(self.u) > 0), "rows must be sorted west-ward"

    @property
    def n(self):
        return len(self.u)

    def pair_slope(self):
        """Cross-axis slope (deg) between each row i and its western neighbour i+1; positive when the east row is higher."""
        return np.degrees(np.arctan2(self.z[:-1] - self.z[1:], np.diff(self.u)))

    def mean_slope(self):
        """Best-fit-plane cross-axis slope (deg), the 'average terrain' used by industry slope-aware backtracking."""
        b = np.polyfit(self.u, self.z, 1)[0]
        return float(np.degrees(np.arctan(-b)))


def flat(n=10, pitch=3.0, width=1.05):
    return Field(np.arange(n) * pitch, np.zeros(n), width)


def plane(n=10, pitch=3.0, width=1.05, slope_deg=5.0):
    """Uniform cross-axis slope; positive = east side higher."""
    u = np.arange(n) * pitch
    return Field(u, -np.tan(np.radians(slope_deg)) * u, width)


def sinusoid(n=10, pitch=3.0, width=1.05, max_slope_deg=5.0, n_waves=3, rng=None):
    """Random sum of sinusoids rescaled so the steepest ground slope equals `max_slope_deg` (LP-paper-style benchmark)."""
    rng = np.random.default_rng(rng)
    u = np.arange(n) * pitch
    fine = np.linspace(u[0], u[-1], 50 * n)
    lam = rng.uniform(2 * pitch, max(4 * pitch, n * pitch), n_waves)
    amp, phase = rng.uniform(0.2, 1.0, n_waves), rng.uniform(0, 2 * np.pi, n_waves)
    shape = lambda x: (amp * np.sin(2 * np.pi * x[:, None] / lam + phase)).sum(1)
    scale = np.tan(np.radians(max_slope_deg)) / np.abs(np.gradient(shape(fine), fine)).max()
    return Field(u, scale * shape(u), width)


def as_built_roughness(n=10, pitch=3.0, width=1.05, rms_dh_over_pitch=0.01, corr_rows=2.0, rng=None):
    """Zero-mean row-height noise with ~`corr_rows` correlation length: invisible to a per-tracker best-fit slope."""
    rng = np.random.default_rng(rng)
    w = rng.normal(size=n + 20)
    k = np.exp(-0.5 * (np.arange(-10, 11) / corr_rows) ** 2)
    z = np.convolve(w, k / k.sum(), mode="same")[10:-10]
    z -= np.polyval(np.polyfit(np.arange(n), z, 1), np.arange(n))  # zero-mean, no plane
    dz = np.diff(z)
    z *= rms_dh_over_pitch * pitch / np.sqrt(np.mean(dz ** 2))
    return Field(np.arange(n) * pitch, z, width)
