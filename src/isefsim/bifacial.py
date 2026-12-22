"""Rear-side light for bifacial modules (PREREG Part 30), from pvlib's ANTS-2D view-factor model.

`rear_energy` scores each row at its own rotation and local slope. `plan` switches the planners on: while it is
active, `shading.poa_parts` adds PHI × rear (a table on the 1° grid at the field's mean slope) to the light that row
shading does not cut, so every irradiance- or energy-maximizing method plans with it. ANTS-2D assumes the neighbouring
rows share the rotation (its limit, reported in Part 30).
"""
import warnings

import numpy as np
import pandas as pd
import pvlib
from pvlib.bifacial import ants2d

from . import shading
from .solar import AXIS_AZIMUTH

PHI = 0.70              # bifaciality
HEIGHT_PER_WIDTH = 1.5 / 2.1
CHUNK = 20000           # points per ANTS-2D call


def local_slope(field):
    """Each row's cross-axis slope (deg, pvlib's sign = ours): mean of its two pair slopes; an end row uses its one."""
    p = field.pair_slope()
    return np.concatenate([[p[0]], (p[:-1] + p[1:]) / 2, [p[-1]]])


def rear(field, theta, sun, slope, albedo=0.2, sky=None):
    """ANTS-2D rear irradiance, W/m², for rotations theta[t, j] (a (1, J) row broadcasts over the sun's steps) at
    cross-axis slope `slope` (scalar or one per column)."""
    T = len(sun)
    th = np.broadcast_to(np.asarray(theta, float), (T, np.shape(theta)[-1]))
    J = th.shape[1]
    slope = np.broadcast_to(np.asarray(slope, float), (J,))
    pitch = float(np.diff(field.u).mean())
    sky = sky or shading.SKY
    col = lambda x: np.repeat(np.asarray(x, float), J)
    w = {c: col(sun[c]) for c in ("apparent_zenith", "azimuth", "ghi", "dhi", "dni")}
    w["dni_extra"] = col(pvlib.irradiance.get_extra_radiation(sun.index))
    out = np.empty((T, J))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")      # divide/arccos warnings at grazing sun; NaNs become 0 below
        for s in np.unique(slope):           # ANTS-2D takes one cross-axis slope per call
            idx = np.flatnonzero(np.tile(slope == s, T))
            back = np.empty(len(idx))
            for a in range(0, len(idx), CHUNK):  # bounded memory: ANTS-2D's work arrays grow with the point count
                m = idx[a:a + CHUNK]
                o = ants2d.get_irradiance(th.ravel()[m], AXIS_AZIMUTH, w["apparent_zenith"][m], w["azimuth"][m],
                                          gcr=field.width / pitch, height=HEIGHT_PER_WIDTH * field.width, pitch=pitch,
                                          ghi=w["ghi"][m], dhi=w["dhi"][m], dni=w["dni"][m], albedo=albedo, model=sky,
                                          dni_extra=w["dni_extra"][m], row_segments=1, ground_segments=10,
                                          cross_axis_slope=float(s))
                back[a:a + CHUNK] = np.asarray(o["poa_back"], float)
            out[:, slope == s] = back.reshape(T, -1)
    return np.clip(np.nan_to_num(out), 0, None)


def rear_energy(field, theta, sun, albedo=0.2, step_hours=None, phi=PHI):
    """PHI × rear light per row over the run (Wh per m² of collector), each row at its own rotation and local slope.
    Add it to `shading.energy` (computed outside `plan`) to score bifacial modules."""
    if step_hours is None:
        step_hours = pd.Series(sun.index).diff().median().total_seconds() / 3600
    return phi * (rear(field, theta, sun, local_slope(field), albedo) * step_hours).sum(axis=0)


class plan:
    """`with bifacial.plan(field, sun):` planners see PHI × rear at the field's mean slope (a table on `grid`)."""

    def __init__(self, field, sun, albedo=0.2, grid=None, phi=PHI):
        from .optimal import GRID
        grid = GRID if grid is None else np.asarray(grid, float)
        self.cfg = {"phi": phi, "index": sun.index, "grid": grid,
                    "tab": rear(field, grid[None, :], sun, field.mean_slope(), albedo)}

    def __enter__(self):
        shading.BIFACIAL = self.cfg
        return self

    def __exit__(self, *exc):
        shading.BIFACIAL = None
