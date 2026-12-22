"""Reproduction gates for the rebuilt public methods (PREREG Part 29, gate G1) and unit checks of their rules.
tests/data/aj2024_backtracking_cases.csv: Anderson & Jensen 2024 test cases, Zenodo 10.5281/zenodo.17536816 (v4)."""
from pathlib import Path

import numpy as np
import pandas as pd

from isefsim import baselines, competitors, shading, solar, terrain


def test_aj2024_eq14_reproduces_all_24_zenodo_cases():
    d = pd.read_csv(Path(__file__).parent / "data" / "aj2024_backtracking_cases.csv")
    p = d.x_L - d.x_R                                         # their convention: positive x to the left (west)
    bc = np.degrees(np.arctan((d.z_R - d.z_L) / p))
    for (_, r), pi, bi in zip(d.iterrows(), p, bc):
        th, _ = competitors.aj2024_eq14(r.f_s, r.theta_2, r.theta_s, pi, bi, r.l, r.z_0)
        assert round(float(th), 6) == r.theta_1, r.Case


def _day(n=60):
    sun = solar.clearsky_day(35.0, -106.0, "2023-03-20", freq="10min")
    return sun


def test_aj2024_on_a_plane_equals_pvlib_slope_aware():
    sun = _day()
    for beta in (0.0, 3.0, -6.0):
        u = np.arange(8) * 6.0
        fld = terrain.Field(u, -np.tan(np.radians(beta)) * u, 2.1)
        up = np.abs(sun.psza.to_numpy() - beta) < 90              # sun above the ground plane (their Eq. 14 has no abs)
        np.testing.assert_allclose(competitors.aj2024(fld, sun)[up], baselines.slope_aware(fld, sun)[up], atol=1e-6)


def test_aj2024_is_shade_free_on_rolling_ground():
    sun = _day()
    fld = terrain.sinusoid(10, 6.0, 2.1, 8.0, rng=3)
    th = competitors.aj2024(fld, sun)
    f = shading.shaded_fraction(fld, th, sun)
    mid = np.abs(sun.psza.to_numpy()) <= 70                   # at lower sun their rule accepts "unavoidable" shade
    assert f[mid].max() < 1e-6


def _weather(dni, dhi):
    sun = _day()
    idx = sun.index[(sun.apparent_zenith < 60).to_numpy()][: len(dni)]
    s = sun.loc[idx].copy()
    s["dni"], s["dhi"] = dni, dhi
    return s


def test_borea_stows_only_after_c2_minutes_and_leaves_at_once():
    cloudy = np.array([0, 1, 1, 1, 1, 1, 0, 1, 1], bool)
    s = _weather(np.where(cloudy, 10.0, 800.0), np.full(len(cloudy), 100.0))
    fld = terrain.Field(np.arange(3) * 6.0, np.zeros(3), 2.1)
    stow = (competitors.borea2026(fld, s, c2_min=20.0)[:, 0] == 0)
    step = (s.index[1] - s.index[0]).total_seconds() / 60
    run = 1 + int(np.ceil(20.0 / step))                       # samples of cloud needed before the first stow
    assert stow.tolist() == [False] + [i + 1 >= run for i in range(5)] + [False, False, run <= 2]


def test_ftc_patent_waits_one_sample_and_stays_between_current_and_flat():
    cloudy = np.array([0, 0, 1, 1, 1, 0], bool)
    s = _weather(np.where(cloudy, 20.0, 800.0), np.where(cloudy, 300.0, 100.0))
    fld = terrain.Field(np.arange(3) * 6.0, np.zeros(3), 2.1)
    th, base = competitors.ftc_patent(fld, s)[:, 0], baselines.slope_aware(fld, s)[:, 0]
    assert th[2] == base[2] and th[5] == base[5]               # first cloudy sample: still tracking; clear: back at once
    for t in (3, 4):
        lo, hi = sorted((th[t - 1], 0.0))
        assert lo - 1e-9 <= th[t] <= hi + 1e-9
