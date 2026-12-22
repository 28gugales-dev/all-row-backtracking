"""Per-row shaded fraction (pvlib's Anderson & Jensen 2024 closed form) and a beam-shading energy evaluator.

Limits, stated once: `shaded_fraction` lets only the adjacent sun-side row cast shade (a taller row two away is
ignored; `shaded_fraction_exact` counts every row); diffuse is isotropic with no neighbour masking in the optimizer
(`sky_view_factor` adds sky masking for scoring, PREREG Part 14); electrical loss is one of the rungs in
`beam_multiplier`.
"""
import numpy as np
import pandas as pd
import pvlib

from .solar import AXIS_AZIMUTH


def shaded_fraction(field, theta, sun):
    """f[t, i] in [0, 1] for rotations theta[t, i]. Afternoon: the west neighbour shades; morning: the east one."""
    theta = np.asarray(theta, float)
    T, N = theta.shape
    f = np.zeros((T, N))
    zen, az, ps = (sun[c].to_numpy()[:, None] for c in ("apparent_zenith", "azimuth", "psza"))
    beta, du = field.pair_slope()[None, :], np.diff(field.u)[None, :]
    kw = dict(axis_azimuth=AXIS_AZIMUTH, collector_width=field.width)
    # shaded row i, shading row i+1 (west of it): applies when the sun is west (psza > 0)
    west = pvlib.shading.shaded_fraction1d(zen, az, shaded_row_rotation=theta[:, :-1], shading_row_rotation=theta[:, 1:],
                                           pitch=du, cross_axis_slope=beta, **kw)
    # shaded row i+1, shading row i (east of it): applies when the sun is east (psza < 0)
    east = pvlib.shading.shaded_fraction1d(zen, az, shaded_row_rotation=theta[:, 1:], shading_row_rotation=theta[:, :-1],
                                           pitch=du, cross_axis_slope=beta, **kw)
    f[:, :-1] = np.where(ps > 0, west, 0.0)
    f[:, 1:] += np.where(ps < 0, east, 0.0)
    return np.nan_to_num(f)


def _union_len(lo, hi, a, b):
    """Length of [a, b] ∩ ∪[lo_j, hi_j]."""
    lo, hi = np.clip(lo, a, b), np.clip(hi, a, b)
    keep = hi > lo
    idx = np.argsort(lo[keep])
    total, end = 0.0, a
    for l, h in zip(lo[keep][idx], hi[keep][idx]):
        if h > end:
            total += h - max(l, end)
            end = h
    return total


def shaded_fraction_exact(field, theta, sun, max_reach=None, halves=False):
    """f[t, i] from exact panels-only 2D geometry, counting every sun-side row (max_reach=None) or the nearest
    `max_reach`. Project each collector on the line ⊥ to the sun's rays (cross-axis plane, ψ = psza): row k covers
    [c_k − h_k, c_k + h_k], c_k = u_k cos ψ − z_k sin ψ, h_k = (w/2)|cos(θ_k − ψ)|; row i's shade is the part of its
    interval covered by the others. Equals `shaded_fraction` on flat ground at equal rotations. Differences: the
    closed form uses the shading row's top edge only (it overstates shade at unequal rotations) and counts the region
    under a high neighbour as shaded (ground/posts); this one has panels only.
    halves=True returns f[t, i, 2]: the shaded length inside each half of the collector (split at its midline), as a
    fraction of the whole width, so a band in the middle is not mistaken for one growing from an edge (PREREG Part 10)."""
    theta = np.asarray(theta, float)
    T, N = theta.shape
    ps = np.radians(sun.psza.to_numpy())
    zen = sun.apparent_zenith.to_numpy()
    f = np.zeros((T, N, 2) if halves else (T, N))
    for t in range(T):
        if zen[t] >= 90 or ps[t] == 0:
            continue
        c = field.u * np.cos(ps[t]) - field.z * np.sin(ps[t])
        h = field.width / 2 * np.abs(np.cos(np.radians(theta[t]) - ps[t]))
        step = 1 if ps[t] > 0 else -1                    # sun west: rows i+1, i+2, ... shade row i
        for i in range(N):
            a, b = c[i] - h[i], c[i] + h[i]
            if b - a < 1e-12:
                continue
            ks = np.arange(i + step, N if step > 0 else -1, step)[:max_reach]
            if len(ks) and halves:
                f[t, i] = [_union_len(c[ks] - h[ks], c[ks] + h[ks], lo, hi) / (b - a) for lo, hi in ((a, c[i]), (c[i], b))]
            elif len(ks):
                f[t, i] = _union_len(c[ks] - h[ks], c[ks] + h[ks], a, b) / (b - a)
    return np.clip(f, 0, 1)   # float roundoff only


# (sections stacked across the collector width, cell rows per section); see beam_multiplier
RUNGS = {"1p_fullcut": (1, 12), "1p_halfcut": (2, 12), "4l_substring": (12, 2)}


def beam_multiplier(f, electrical="linear"):
    """Fraction of beam power kept at shaded fraction f (the inter-row shadow is a band along the lower edge).

    linear:       1 − f (shade costs only its area).
    sectioned:    the width is split into s independent sections (bypass substrings or parallel halves), each r cell
                  rows tall; a section's beam is gone once one of its cell rows is covered, because a series string is
                  limited by its most-shaded cell. Kept = mean over sections of clip(1 − s·r·depth_j), depth_j = shade
                  depth inside section j.
      1p_fullcut   (1, 12): 1P portrait full-cell; the band crosses every bypass substring, so bypass diodes don't help.
                   Matches the LP paper's "full shade on 8 % of a module can zero its output".
      1p_halfcut   (2, 12): 1P portrait half-cut; the top half is in parallel with the bottom half and keeps working.
                   Same numbers as 2P portrait full-cell with bypass diodes.
      4l_substring (12, 2): 4 landscape 72-cell modules; each module's 3 bypass substrings run along the axis.
    shortcut: sections are treated as ideally independent (no parallel-voltage or string-MPP coupling, diffuse share of
    the shaded cells ignored); replace with a single-diode string model before claiming a rung's exact loss.
    """
    if electrical == "linear":
        return 1 - f
    s, r = RUNGS[electrical]
    f = np.asarray(f, float)
    kept = np.zeros_like(f)
    for j in range(s):     # section j's depth is f − j/s clipped to [0, 1/s]; with r ≥ 1 the clip on 1 − s·r·depth covers both ends
        kept += np.clip(1 - s * r * (f - j / s), 0, 1)
    return kept / s


def energy(field, theta, sun, albedo=0.2, step_hours=None, electrical="linear", f=None):
    """Annual-style energy per row (Wh per m² of collector) and the shaded-fraction array, for rotations theta[t, i].
    `f`: a precomputed shaded fraction (e.g. `shaded_fraction_exact`); default the closed form."""
    theta = np.asarray(theta, float)
    if step_hours is None:
        # the typical spacing: a UTC-day slice can start with one evening step followed by a 12-h night gap
        step_hours = pd.Series(sun.index).diff().median().total_seconds() / 3600
    f = shaded_fraction(field, theta, sun) if f is None else f
    beam, rest = poa_parts(theta, sun, albedo)
    if electrical.endswith("_sd"):                       # cell-level single-diode check (celldiode.py)
        from .celldiode import multiplier
        power = (beam + rest) * multiplier(f, beam, rest, electrical)
    else:
        power = beam * beam_multiplier(f, electrical) + rest
    per_row = (power * step_hours).sum(axis=0)
    assert np.all(per_row >= 0) and np.all((f >= 0) & (f <= 1))
    return per_row, f


def sky_view_factor(field, theta, n_pts=7, n_bins=720):
    """F[t, i]: 2D view factor from row i's front face to the sky above the horizon, minus the angles every other
    collector covers (panels only, actual heights and rotations), averaged over n_pts points along the collector
    (PREREG Part 14). No neighbours gives (1 + cos tilt)/2. Directions are angles φ from the west horizon (+u) to the
    east one; a sky element at angle α from the normal adds cos α dα / 2. Bins of π/n_bins (0.25°) set the accuracy."""
    th = np.radians(np.asarray(theta, float))
    T, N = th.shape
    phi = (np.arange(n_bins) + 0.5) * np.pi / n_bins
    s = (np.arange(n_pts) + 0.5) / n_pts - 0.5
    ex = np.stack([field.u + sgn * field.width / 2 * np.cos(th) for sgn in (1, -1)], -1)       # (T, N, 2) endpoints
    ez = np.stack([field.z - sgn * field.width / 2 * np.sin(th) for sgn in (1, -1)], -1)
    F = np.empty((T, N))
    for i in range(N):
        px = field.u[i] + s * field.width * np.cos(th[:, i, None])                               # (T, P)
        pz = field.z[i] - s * field.width * np.sin(th[:, i, None])
        alpha = phi - (np.pi / 2 - th[:, i, None])                                              # (T, bins)
        w = np.where(np.abs(alpha) < np.pi / 2, np.cos(alpha), 0.0) * (np.pi / n_bins) / 2
        seen = np.ones((T, n_pts, n_bins), bool)
        for k in range(N):
            if k == i:
                continue
            du, dz = ex[:, k, None, :] - px[..., None], ez[:, k, None, :] - pz[..., None]       # (T, P, 2)
            # an endpoint below this point's horizon clips the blocked range at the horizon on its side
            ang = np.where(dz > 0, np.arctan2(dz, du), np.where(du > 0, 0.0, np.pi))
            lo, hi = ang.min(-1)[..., None], ang.max(-1)[..., None]
            seen &= ~((phi >= lo) & (phi <= hi))
        F[:, i] = (seen * w[:, None, :]).sum(-1).mean(-1)
    return F


def pair_sky_loss(field, grid, n_pts=7):
    """L[j, a, b]: sky view factor that neighbours j and j+1 take from each other, with row j at grid[a] and row j+1 at
    grid[b] (PREREG Part 15). Time-independent, so DHI × L is a pairwise term of the chain. Neighbours only; their
    blocked ranges sit on opposite sides of a row, so F ≈ (1 + cos tilt)/2 − loss from the east − loss from the west."""
    th = np.radians(np.asarray(grid, float))
    s = (np.arange(n_pts) + 0.5) / n_pts - 0.5

    def loss(u0, z0, u1, z1, a, b):
        """View factor row (u0, z0) at angles a[:, None] loses to the segment of row (u1, z1) at angles b[None, :]."""
        px = u0 + s * field.width * np.cos(a)[:, None, None]                                  # [a, 1, P]
        pz = z0 - s * field.width * np.sin(a)[:, None, None]
        ang = []
        for sgn in (1, -1):
            du = u1 + sgn * field.width / 2 * np.cos(b)[None, :, None] - px                  # [a, b, P]
            dz = z1 - sgn * field.width / 2 * np.sin(b)[None, :, None] - pz
            ang.append(np.where(dz > 0, np.arctan2(dz, du), np.where(du > 0, 0.0, np.pi)))
        nrm = (np.pi / 2 - a)[:, None, None]
        lo = np.maximum(np.minimum(*ang), np.maximum(0.0, nrm - np.pi / 2))
        hi = np.minimum(np.maximum(*ang), np.minimum(np.pi, nrm + np.pi / 2))
        return np.where(hi > lo, (np.sin(hi - nrm) - np.sin(lo - nrm)) / 2, 0.0).mean(-1)   # [a, b]

    u, z = field.u, field.z
    return np.stack([loss(u[j], z[j], u[j + 1], z[j + 1], th, th) + loss(u[j + 1], z[j + 1], u[j], z[j], th, th).T
                     for j in range(field.n - 1)])


SKY = "isotropic"   # or "perez" (PREREG Part 9); read by poa_parts, which the optimizer also uses
BIFACIAL = None     # planning table set by `bifacial.plan` (PREREG Part 30); None = front side only


def _rear_lookup(cfg, theta, sun):
    """PHI × rear light at rotations theta (broadcast against (T, ·)), linear in angle between grid points."""
    assert sun.index.equals(cfg["index"]), "bifacial planning table was built for different weather"
    g, tab = cfg["grid"], cfg["tab"]
    theta = np.broadcast_to(theta, (len(sun), theta.shape[-1]))
    x = np.clip((theta - g[0]) / (g[1] - g[0]), 0, len(g) - 1)
    k = np.minimum(x.astype(int), len(g) - 2)
    w, r = x - k, np.arange(len(sun))[:, None]
    return cfg["phi"] * ((1 - w) * tab[r, k] + w * tab[r, k + 1])


def poa_parts(theta, sun, albedo=0.2):
    """(beam, rest) W/m² for rotations theta[t, i]: see `_poa_front`; plus the bifacial rear in `rest` while planning."""
    beam, rest = _poa_front(theta, sun, albedo)
    if BIFACIAL is not None:
        rest = rest + _rear_lookup(BIFACIAL, np.asarray(theta, float), sun)
    return beam, rest


def _poa_front(theta, sun, albedo=0.2):
    """Plane-of-array beam and diffuse (sky + ground) irradiance, W/m², for rotations theta[t, i]; neither depends on
    row heights. With SKY = "perez" the circumsolar part counts as beam (it is shaded like beam). poa_parts adds the
    bifacial rear term while `bifacial.plan` is active."""
    theta = np.asarray(theta, float)
    col = lambda c: sun[c].to_numpy()[:, None]
    tilt, azim = np.abs(theta), np.where(theta >= 0, 270.0, 90.0)
    zen, az = col("apparent_zenith"), col("azimuth")
    beam = np.clip(np.nan_to_num(pvlib.irradiance.beam_component(tilt, azim, zen, az, col("dni"))), 0, None)
    ground = np.nan_to_num(pvlib.irradiance.get_ground_diffuse(tilt, col("ghi"), albedo))
    if SKY == "perez":
        p = pvlib.irradiance.perez(tilt, azim, col("dhi"), col("dni"),
                                   pvlib.irradiance.get_extra_radiation(sun.index).to_numpy()[:, None], zen, az,
                                   pvlib.atmosphere.get_relative_airmass(zen), return_components=True)
        return (beam + np.nan_to_num(np.asarray(p["poa_circumsolar"], float)),
                np.nan_to_num(np.asarray(p["poa_isotropic"], float)) + np.nan_to_num(np.asarray(p["poa_horizon"], float)) + ground)
    return beam, np.nan_to_num(pvlib.irradiance.isotropic(tilt, col("dhi"))) + ground
