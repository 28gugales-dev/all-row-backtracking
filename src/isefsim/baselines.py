"""Closed-form tracker baselines from pvlib: true tracking, flat backtracking, slope-aware backtracking."""
import numpy as np
import pvlib

from .solar import AXIS_AZIMUTH


def _singleaxis(sun, gcr, backtrack, cross_axis_tilt, max_angle):
    out = pvlib.tracking.singleaxis(sun.apparent_zenith, sun.azimuth, axis_tilt=0, axis_azimuth=AXIS_AZIMUTH,
                                    max_angle=max_angle, backtrack=backtrack, gcr=gcr, cross_axis_tilt=cross_axis_tilt)
    return np.nan_to_num(out["tracker_theta"].to_numpy())


def true_tracking(field, sun, max_angle=60):
    th = _singleaxis(sun, field.width / np.mean(np.diff(field.u)), False, 0, max_angle)
    return np.repeat(th[:, None], field.n, axis=1)


def flat_backtracking(field, sun, max_angle=60):
    th = _singleaxis(sun, field.width / np.mean(np.diff(field.u)), True, 0, max_angle)
    return np.repeat(th[:, None], field.n, axis=1)


def slope_aware(field, sun, max_angle=60):
    """Industry practice per the LP paper: backtrack as if the terrain were one plane at the average slope."""
    beta = field.mean_slope()
    # pvlib's slope-aware equations take gcr on the horizontal pitch (checked: along-slope gcr leaves f ≈ 0.4–1.5 % on planes)
    gcr = field.width / np.mean(np.diff(field.u))
    th = _singleaxis(sun, gcr, True, beta, max_angle)
    return np.repeat(th[:, None], field.n, axis=1)


def slope_aware_per_row(field, sun, max_angle=60):
    """Per-row slope-aware backtracking: each row backtracks on its own local cross-axis slope (central difference of
    the row heights), the strongest closed-form baseline with the same terrain information as the optimizers."""
    beta = np.degrees(np.arctan(-np.gradient(field.z, field.u)))
    gcr = field.width / np.mean(np.diff(field.u))
    return np.column_stack([_singleaxis(sun, gcr, True, b, max_angle) for b in beta])
