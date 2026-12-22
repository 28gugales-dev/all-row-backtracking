"""Public tracker-control methods rebuilt from their sources for a like-for-like test (PREREG Part 29).

  aj2024      Anderson & Jensen 2024 (JRSE 16, 023504), row-by-row backtracking on rolling terrain, Eqs. 14-15
  aneja2022   Anderson & Aneja 2022 (PVSC), "all-times" irradiance-maximizing field angle under the no-shade limit
  ftc_patent  FTC Solar US10935992B1, diffuse mode when DHI > DNI: best angle between the current one and flat
  borea2026   Adinolfi Borea et al. 2026 (Electronics 15, 597), flat stow when DNI/DHI < C1 has held C2 minutes

Same conventions as the rest of the package: rotation and projected sun angle positive = west, field.u metres west.
"""
import numpy as np

from .baselines import slope_aware
from .optimal import GRID, _pair_f, _unary


def aj2024_eq14(f_s, theta_2, theta_s, p, beta_c, l, z_0=0.0):
    """Their Eq. 14 (front-row rotation given the rear row's), with the exceptional cases exactly as their Zenodo code;
    array inputs. Returns (theta_1, unavoidable) where unavoidable marks their second exceptional case."""
    theta_2, theta_s, p, beta_c = (np.asarray(x, float) for x in (theta_2, theta_s, p, beta_c))
    sg = np.sign(theta_s)
    r = np.radians
    num = ((f_s - 0.5) * np.cos(r(theta_2 - theta_s)) - sg * z_0 / l * np.sin(r(theta_2 - theta_s))
           + p / l * np.cos(r(theta_s - beta_c)) / np.cos(r(beta_c)))
    a = num / np.sqrt(0.25 + (z_0 / l) ** 2)
    adj = sg * (np.degrees(np.arctan(2 * z_0 / l)) + np.degrees(np.arccos(np.clip(a, -1, 1))))
    unavoidable = (a <= 1) & ((a < 0) | (adj > 90))       # their code's order: a > 1 wins (no backtracking needed)
    th = np.where(a > 1, theta_s, np.where(unavoidable, theta_s - sg * 90, theta_s - adj))
    return th, unavoidable


def _eq15(theta_s, p, beta_c, l, f_s=0.0):
    """Their Eq. 15 (uniform pair), used for the rear-most row; no backtracking when the arccos argument exceeds 1."""
    r = np.radians
    a = p / l * np.abs(np.cos(r(theta_s - beta_c))) / ((1 - f_s) * np.cos(r(beta_c)))
    return np.where(a > 1, theta_s, theta_s - np.sign(theta_s) * np.degrees(np.arccos(np.clip(a, -1, 1))))


def _pair_geom(u, z, front, rear):
    """p and beta_c for a pair as their test script defines them: L = the west row, R = the east row."""
    west = np.where(u[front] > u[rear], front, rear)
    east = np.where(u[front] > u[rear], rear, front)
    p = u[west] - u[east]
    return p, np.degrees(np.arctan((z[east] - z[west]) / p))


def aj2024(field, sun, max_angle=60.0, f_s=0.0, z_0=0.0):
    """Their steps 1-5: the rear-most row by Eq. 15 against its neighbour, then each row toward the sun by Eq. 14
    against the nearest previous row that was not unavoidably shaded. Each angle is clipped to ±max_angle before the
    next row uses it (the paper is silent on limits). z_0 = 0 matches our collector model."""
    ts = sun.psza.to_numpy()
    u, z, n = np.asarray(field.u, float), np.asarray(field.z, float), field.n
    out = np.zeros((len(ts), n))
    for west_sun, order in ((True, range(n)), (False, range(n - 1, -1, -1))):
        m = ts > 0 if west_sun else ts < 0
        if not m.any():
            continue
        t = ts[m]
        order = list(order)                                   # rear-most first: the row farthest from the sun
        p, bc = _pair_geom(u, z, np.full(m.sum(), order[1]), np.full(m.sum(), order[0]))
        th = np.zeros((m.sum(), n))
        th[:, order[0]] = np.clip(_eq15(t, p, bc, field.width, f_s), -max_angle, max_angle)
        ref = np.full(m.sum(), order[0])
        for k in order[1:]:
            p, bc = _pair_geom(u, z, np.full(m.sum(), k), ref)
            th1, bad = aj2024_eq14(f_s, th[np.arange(m.sum()), ref], t, p, bc, field.width, z_0)
            th[:, k] = np.clip(th1, -max_angle, max_angle)
            ref = np.where(bad, ref, k)
        out[m] = th
    return out


def aneja2022(field, sun, albedo=0.2, grid=GRID):
    """One field angle per step maximizing plane-of-array irradiance (beam + sky + ground, the package's sky model)
    among angles where no row shades its neighbour; slope-aware backtracking when no angle is shade-free."""
    beam, rest = _unary(sun, grid, albedo)
    poa = beam + rest
    zen, az, ps = (sun[c].to_numpy() for c in ("apparent_zenith", "azimuth", "psza"))
    base = slope_aware(field, sun)
    idx = np.arange(len(grid))
    out = base.copy()
    for t in range(len(ps)):
        ok = _pair_f(field, zen[t], az[t], ps[t], grid)[:, idx, idx].max(0) < 1e-9 if field.n > 1 else np.ones(len(grid), bool)
        if ok.any():
            out[t] = grid[np.flatnonzero(ok)[poa[t, ok].argmax()]]
    return out


def _contiguous(sun):
    """True where a step directly follows the previous one on the same day (same spacing as the data)."""
    idx = sun.index
    dt = (idx[1:] - idx[:-1]).total_seconds().to_numpy()
    c = np.zeros(len(idx), bool)
    c[1:] = (dt == np.median(dt)) & (idx.date[1:] == idx.date[:-1])
    return c


def ftc_patent(field, sun, albedo=0.2, grid=GRID, deadband=2.0):
    """US10935992B1: track (slope-aware backtracking here) unless DHI > DNI at this sample and the one before (detect,
    wait one sampling period, re-check); then the angle with the most plane-of-array irradiance among 1° steps from
    the current angle to flat, moving only if it differs by more than `deadband`. Leaves diffuse mode when DNI >= DHI.
    Shading is ignored, as in the patent."""
    base = slope_aware(field, sun)[:, 0]
    beam, rest = _unary(sun, grid, albedo)
    poa = beam + rest
    cloudy = sun.dhi.to_numpy() > sun.dni.to_numpy()
    cont = _contiguous(sun)
    out = np.empty(len(base))
    for t in range(len(base)):
        if cloudy[t] and cont[t] and cloudy[t - 1]:
            cur = out[t - 1]
            span = (grid >= min(cur, 0.0) - 1e-9) & (grid <= max(cur, 0.0) + 1e-9)
            target = grid[np.flatnonzero(span)[poa[t, span].argmax()]]
            out[t] = target if abs(target - cur) > deadband else cur
        else:
            out[t] = base[t]
    return np.repeat(out[:, None], field.n, axis=1)


def borea2026(field, sun, c2_min=50.0, c1=0.5):
    """Electronics 15, 597 (Fig. 1): flat (0°) when DNI/DHI < c1 has held for at least c2_min minutes (consecutive
    samples, duration (n - 1) × step, reset by any clear sample and each day; DHI = 0 counts as clear); otherwise
    tracking (slope-aware backtracking here). Exit is immediate."""
    th = slope_aware(field, sun)
    dhi, dni = sun.dhi.to_numpy(), sun.dni.to_numpy()
    cloudy = (dhi > 0) & (dni < c1 * dhi)
    cont = _contiguous(sun)
    step_min = np.median((sun.index[1:] - sun.index[:-1]).total_seconds().to_numpy()) / 60
    run = np.zeros(len(cloudy), int)
    for t in range(len(cloudy)):
        run[t] = (run[t - 1] + 1 if t and cont[t] else 1) if cloudy[t] else 0
    stow = cloudy & ((run - 1) * step_min >= c2_min - 1e-9)
    th[stow] = 0.0
    return th
