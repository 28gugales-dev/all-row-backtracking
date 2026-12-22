"""Learned local controller: one small network shared by every row, seeing only its own and r neighbours' positions.

Each tracker could run it on its own controller with no field-wide solve and no messages. Frame: everything is mirrored
so the sun is always west (psza ≥ 0, shade comes from row i+1); outputs are mirrored back. The network outputs a
correction (degrees) to *local* slope-aware backtracking (pvlib's equations with the slope and pitch to the sun-side
neighbour), so a zero output is already a sensible physics baseline.
Training: imitate the RowChain DP teacher, then fine-tune on the differentiable energy itself (`torch_energy`, the same
geometry and electrical rung as `shading.energy`). Needs torch: `uv run --group ml ...`.
"""
import numpy as np
import pvlib
import torch
from torch import nn

from .shading import RUNGS


def local_backtrack(ps, du, dz, width, max_angle=60.0):
    """pvlib's slope-aware backtracking for one row using only its sun-side neighbour (ps ≥ 0, neighbour west)."""
    beta = np.degrees(np.arctan2(-dz, du))           # cross-axis slope, positive when the east (this) row is higher
    gcr = width / du
    tt = ps
    temp = np.abs(np.cos(np.radians(tt - beta))) / (gcr * np.cos(np.radians(beta)))
    corr = np.where(temp < 1, -np.sign(tt) * np.degrees(np.arccos(np.minimum(temp, 1))), 0.0)
    return np.clip(tt + corr, -max_angle, max_angle)


def canonical(field, ps):
    """(u, z, sign): row positions/heights in the sun-west frame for one step, and the sign that maps angles back."""
    if ps >= 0:
        return field.u, field.z, 1.0
    return -field.u[::-1], field.z[::-1], -1.0


def _sun_terms(sun):
    """A = dni·|s_xz| (beam normal to the axis), canonical psza ψ ≥ 0, dhi, ghi per step."""
    zen, az = np.radians(sun.apparent_zenith.to_numpy()), np.radians(sun.azimuth.to_numpy())
    sx, sz = np.sin(zen) * np.sin(az), np.cos(zen)
    return sun.dni.to_numpy() * np.sqrt(sx ** 2 + sz ** 2), np.abs(sun.psza.to_numpy()), sun.dhi.to_numpy(), sun.ghi.to_numpy()


def features(field, sun, r):
    """X[t, i, F] in the sun-west frame, base angle[t, i] (deg, canonical), pair geometry du[t, i], dz[t, i] to the
    sun-side neighbour (NaN for the sun-most row), sign[t], and per-step sun terms."""
    A, psi, dhi, ghi = _sun_terms(sun)
    ps_raw = sun.psza.to_numpy()
    T, n, w = len(sun), field.n, field.width
    X, base, du_s, dz_s, sign = [], np.zeros((T, n)), np.full((T, n), np.nan), np.full((T, n), np.nan), np.zeros(T)
    for t in range(T):
        u, z, sign[t] = canonical(field, ps_raw[t])
        idx = np.arange(n)
        cols = [np.full(n, psi[t] / 90), np.full(n, np.sin(np.radians(psi[t]))), np.full(n, np.cos(np.radians(psi[t]))),
                np.full(n, A[t] / 1000), np.full(n, dhi[t] / 1000), np.full(n, ghi[t] / 1000),
                np.full(n, dhi[t] / max(ghi[t], 1.0))]
        for k in [*range(1, r + 1), *range(-1, -r - 1, -1)]:      # sun-side neighbours first, then down-sun ones
            j = idx + k
            ok = (j >= 0) & (j < n)
            jj = np.clip(j, 0, n - 1)
            cols += [np.where(ok, (z[jj] - z) / w, 0.0), np.where(ok, (u[jj] - u) / w, 0.0), (~ok).astype(float)]
        du_s[t, :-1], dz_s[t, :-1] = np.diff(u), np.diff(z)
        b = np.clip(np.full(n, psi[t]), -60, 60)                  # sun-most row (last in this frame): true tracking
        b[:-1] = local_backtrack(psi[t], du_s[t, :-1], dz_s[t, :-1], w)
        base[t] = b
        cols.append(b / 60)
        X.append(np.stack(cols, axis=1))
    return np.array(X, dtype=np.float32), base, du_s, dz_s, sign, (A, psi, dhi, ghi)


class LocalPolicy(nn.Module):
    def __init__(self, n_features, hidden=64):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(n_features, hidden), nn.SiLU(), nn.Linear(hidden, hidden), nn.SiLU(),
                                 nn.Linear(hidden, 1))
        nn.init.zeros_(self.net[-1].weight)
        nn.init.zeros_(self.net[-1].bias)                       # starts as local slope-aware backtracking

    def forward(self, X, base):
        """Canonical rotations (deg) from features X[..., F] and base angles base[...]."""
        return torch.clamp(base + 30 * self.net(X).squeeze(-1), -60, 60)


def torch_energy(theta, du, dz, sun_terms, width, electrical="1p_halfcut", albedo=0.2):
    """Differentiable step energy per row (W/m²) in the sun-west frame: theta[B, n], du/dz[B, n-1] (row i → i+1),
    sun_terms = (A, psi, dhi, ghi) each [B]. Same physics as `shading.energy` (pvlib shaded_fraction1d, isotropic)."""
    A, psi, dhi, ghi = (s[:, None] for s in sun_terms)
    rad = torch.deg2rad
    beta = torch.atan2(-dz, du)                                  # radians, + when the east (shaded) row is higher
    c2 = torch.abs(torch.cos(rad(theta[:, :-1] - psi)))
    c1 = torch.abs(torch.cos(rad(theta[:, 1:] - psi)))
    f = 0.5 + c1 / c2 / 2 - du / width * torch.cos(rad(psi) - beta) / c2 / torch.cos(beta)
    f = torch.clamp(f, 0, 1)
    f = torch.where(psi > 0, f, torch.zeros_like(f))
    f = torch.cat([f, torch.zeros_like(f[:, :1])], dim=1)       # sun-most row unshaded
    if electrical == "linear":
        mult = 1 - f
    else:
        s, rr = RUNGS[electrical]
        depth = torch.clamp(f[..., None] - torch.arange(s, dtype=f.dtype) / s, 0, 1 / s)
        mult = torch.clamp(1 - s * rr * depth, 0, 1).mean(-1)
    beam = A * torch.clamp(torch.cos(rad(theta - psi)), min=0)
    ct = torch.cos(rad(theta))
    return beam * mult + dhi * (1 + ct) / 2 + ghi * albedo * (1 - ct) / 2


def predict(model, field, sun, r):
    """Rotations theta[t, i] in the original frame (degrees)."""
    X, base, *_, sign, _ = features(field, sun, r)
    with torch.no_grad():
        th = model(torch.from_numpy(X), torch.from_numpy(base.astype(np.float32))).numpy()
    out = th * sign[:, None]
    flip = sign < 0
    out[flip] = out[flip][:, ::-1]
    return out
