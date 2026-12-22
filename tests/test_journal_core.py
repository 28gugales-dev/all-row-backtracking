"""Independent rescoring for the finite-grid and local claims in THEORY.md."""
from itertools import product

import numpy as np
import pandas as pd
import pytest

from isefsim import optimal, shading, solar, terrain

EL = "1p_halfcut"
DAY = solar.clearsky_day(35., -106.6, "2026-03-20")
TOL = 1e-9


def sky(psi):
    p = np.atleast_1d(np.asarray(psi, float))
    return pd.DataFrame(dict(psza=p, apparent_zenith=abs(p), azimuth=np.where(p > 0, 270., 90.),
                             dni=800., dhi=100., ghi=100.+800.*np.cos(np.radians(p))),
                        index=pd.date_range("2026-03-20", periods=len(p), freq="h"))


@pytest.mark.parametrize("intervals,fraction", [
    ([(1, 2), (2, 3), (0, 1)], 0.),       # farther endpoint outside neighbour
    ([(.25, .75), (0, 1), (0, 1)], 1.),   # contained
    ([(0, 1), (.25, .75), (0, 1)], 1.),   # skip adds both sides
    ([(0, .5), (.25, .75), (0, 1)], .75),
    ([(.5, .5), (1, 2), (0, 1)], 0.),     # zero-width caster
    ([(0, 1), (0, 1), (.5, .5)], 0.),     # zero-width target
])
def test_union_boundaries(intervals, fraction):
    lo, hi = np.array(intervals, float).T
    actual = optimal._union_f(lo[None], hi[None])[0, -1]
    assert actual == fraction
    assert shading._union_len(lo[:-1], hi[:-1], lo[-1], hi[-1]) == fraction*(hi[-1]-lo[-1])


@pytest.mark.parametrize("sign", [-1, 1])
def test_grazing_contained_and_skip(sign):
    # At 60 degrees align centres using z = u cot(psi). Widths are 1, 1/2 and 0.
    sun = sky(sign*60)
    u = np.arange(3)*2.
    fld = terrain.Field(u, u/np.tan(np.radians(sign*60)), 1.)
    for angles, expected in [([60, 0, -30], .5), ([60, -30, 60], 1.), ([-30, 60, 60], 0.)]:
        th = sign*np.array([angles])[:, ::sign]
        f = shading.shaded_fraction_exact(fld, th, sun, halves=True)[0, ::sign]
        np.testing.assert_allclose(f[0], expected/2, atol=1e-12)
        if angles[1] == -30:
            assert shading.shaded_fraction_exact(fld, th, sun, max_reach=1)[0, ::sign][0] < 1e-12
        if angles[0] == -30:
            assert shading.poa_parts(th, sun)[0][0, ::sign][0] < 1e-10


def test_projection_mirror_and_noon():
    f = terrain.Field([0, 2, 5], [0, -.3, .45], 1.)
    g = terrain.Field(-f.u[::-1], f.z[::-1], f.width)
    th = np.array([[40., -5., 20.]])
    west = shading.shaded_fraction_exact(f, th, sky(86))
    east = shading.shaded_fraction_exact(g, -th[:, ::-1], sky(-86))
    assert west.max() > 0 and west[0, -1] == east[0, 0] == 0
    np.testing.assert_allclose(west, east[:, ::-1], atol=1e-12)
    assert not shading.shaded_fraction_exact(f, th, sky(0)).any()


def test_numeric_grazing_convention():
    # Document the denominator-floor discrepancy without requiring it to persist.
    psi = np.radians(60.)
    u = np.array([0., 2.])
    f = terrain.Field(u, u/np.tan(psi), 1.)
    th = np.array([[-30., 60.]])
    c = f.u*np.cos(psi) - f.z*np.sin(psi)
    h = .5*np.abs(np.cos(np.radians(th)-psi))
    internal = optimal._union_f((c-h)[:, ::-1], (c+h)[:, ::-1])[0, 1]
    public = shading.shaded_fraction_exact(f, th, sky(60))[0, 0]
    assert public == 0
    assert 0 <= internal < 1e-4
    beam = shading.poa_parts(th, sky(60))[0][0, 0]
    assert beam*(1-shading.beam_multiplier(internal, EL)) < 1e-10


def scores(fld, one, candidates, reach=None):
    repeated = one.iloc[np.zeros(len(candidates), int)]
    beam, rest = shading.poa_parts(candidates, repeated)
    frac = shading.shaded_fraction_exact(fld, candidates, repeated, max_reach=reach)
    return (beam*shading.beam_multiplier(frac, EL)+rest).sum(1)


def count_sweeps(monkeypatch, cap):
    # These fixtures have n, K, T distinct from the sweep limit.
    counts = []

    def ranges(*args):
        if args != (cap,):
            return range(*args)
        counts.append(0)

        def counted():
            for i in range(cap):
                counts[-1] += 1
                yield i
        return counted()

    monkeypatch.setattr(optimal, "range", ranges, raising=False)
    return counts


@pytest.mark.parametrize("n", [3, 5])
def test_all_schedules_and_polish(n, monkeypatch, record_property):
    fld = terrain.Field(3.*np.arange(n), [0., -.6, .4, -1.5, .3][:n], 1.05)
    grid = np.arange(-60., 61., 10 if n == 3 else 20)
    if n == 3:
        sun = DAY.iloc[[0, 1, 2, 6, -3, -2, -1]].copy()
        sun.iloc[3, sun.columns.get_loc("dni")] = 0.
    else:
        sun = DAY.iloc[[1, 3, 11, 13]]
        psi = np.radians(sun.psza.to_numpy()[:, None])
        c = fld.u*np.cos(psi) - fld.z*np.sin(psi)
        near = abs(c[:, 2:] - c[:, :-2]) < fld.width
        assert (near.any(1) & ~near.all(1)).any()
    combos = np.array(list(product(grid, repeat=n)))
    starts = []
    for reach in (1, 2):
        th, info = optimal.rowchain_dp_exact(fld, sun, EL, grid=grid, reach=reach, eps=0)
        starts.append(th)
        if reach == 2:
            assert info["reach2_steps"] > 0
        regrets = []
        for i in range(len(sun)):
            one = sun.iloc[[i]]
            optimum = scores(fld, one, combos, reach).max()
            got = scores(fld, one, th[[i]], reach)[0]
            regrets.append(abs(optimum-got)/max(1., abs(optimum)))
        record_property(f"reach{reach}_max_regret", max(regrets))
        assert max(regrets) <= TOL

    counts = count_sweeps(monkeypatch, 20)
    full, info = optimal.rowchain_dp_exact(fld, sun, EL, grid=grid, refine=True, eps=0)
    assert len(counts) == info["refined_steps"]
    if n == 5:
        assert counts
    record_property("polish_sweeps", str(counts))
    record_property("polish_limit_reached", counts.count(20))
    regrets = []
    for i, angles in enumerate(full):
        one = sun.iloc[[i]]
        current = scores(fld, one, angles[None])[0]
        optimum = scores(fld, one, combos).max()
        regrets.append(abs(optimum-current)/max(1., abs(optimum)))
        tol = TOL*max(1., abs(current))
        assert scores(fld, one, np.array([x[i] for x in starts])).max() <= current + tol
        moves = np.tile(angles, (n*len(grid), 1))
        moves[np.arange(len(moves)), np.repeat(np.arange(n), len(grid))] = np.tile(grid, n)
        assert scores(fld, one, moves).max() <= current + tol
    record_property("full_max_regret", max(regrets))
    if n == 3:
        assert max(regrets) <= TOL


@pytest.mark.parametrize("limit", [1, 8])
def test_every_row_path(limit, monkeypatch, record_property):
    fld = terrain.Field([0, 3, 6], [0., -.6, .4], 1.05)
    grid = np.arange(-60., 61., 20)
    sun = sky([-85, -70, 65, 82])
    cap, charge = 40., .5
    init = np.full((len(sun), fld.n), -20.)
    counts = count_sweeps(monkeypatch, limit)
    plan = optimal.rowchain_plan(fld, sun, EL, grid=grid, max_step=cap, travel=charge,
                                 eps=0, init=init, sweeps=limit)
    assert len(counts) == 1
    record_property("plan_sweeps", counts[0])
    record_property("plan_limit_reached", int(counts[0] == limit))
    assert np.abs(np.diff(plan, axis=0)).max() <= cap
    paths = np.array(list(product(grid, repeat=len(sun))))
    paths = paths[np.abs(np.diff(paths, axis=1)).max(1) <= cap]

    def value(batch):
        th = batch.reshape(-1, fld.n)
        s = sun.iloc[np.tile(np.arange(len(sun)), len(batch))]
        beam, rest = shading.poa_parts(th, s)
        f = shading.shaded_fraction(fld, th, s).astype(np.float32)
        p = (beam*shading.beam_multiplier(f, EL)+rest).reshape(batch.shape)
        return p.sum((1, 2)) - charge*np.abs(np.diff(batch, axis=1)).sum((1, 2))

    current = value(plan[None])[0]
    tol = TOL*max(1., abs(current))
    assert current + tol >= value(init[None])[0]
    residuals = []
    for row in range(fld.n):
        batch = np.repeat(plan[None], len(paths), 0)
        batch[:, :, row] = paths
        residuals.append(float(value(batch).max()-current))
    record_property("path_residuals", str(residuals))
    if limit == 8:  # only this fixture/run is tested for local optimality
        assert max(residuals) <= tol
    else:
        assert max(residuals) > tol


def test_eps_is_not_lexicographic():
    fld = terrain.flat(n=2)
    sun = sky(40).assign(dhi=803.680746, ghi=1416.5163)
    default = optimal.rowchain_dp_exact(fld, sun, EL)[0]
    raw = optimal.rowchain_dp_exact(fld, sun, EL, eps=0)[0]
    assert (default == 31).all() and (raw == 30).all()
    assert scores(fld, sun, default)[0] < scores(fld, sun, raw)[0]


def test_matched_uniform_and_gap_weights(monkeypatch):
    from pathlib import Path
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import journal_replication as study

    fld = terrain.Field([0, 6, 12, 18], [0, .5, -.8, .2], 2.1)
    sun = sky([-87, -65, 0, 60, 85])
    sun.index = sun.index + pd.to_timedelta([0, 14, 14, 14, 14], unit="h")
    th, p = study.uniform(fld, sun)
    candidates = np.repeat(study.GRID[:, None], fld.n, axis=1)
    oracle = [scores(fld, sun.iloc[[i]], candidates).max() for i in range(len(sun))]
    np.testing.assert_allclose(p, oracle, rtol=TOL)
    f = shading.shaded_fraction_exact(fld, th, sun)
    e = shading.energy(fld, th, sun, electrical=EL, step_hours=1, f=f)[0]
    assert p.sum()*study.HOURS == pytest.approx(e.sum(), rel=TOL)


def test_signed_rank_ties_zeros_and_cluster_unit(monkeypatch):
    from pathlib import Path
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import journal_replication as study

    assert study.signed_rank([0, 0])["p_greater"] == 1
    # Doubled ranks [3, 3, 6], upper tail at 9 has 3 sign patterns out of 8.
    assert study.signed_rank([0, -1, 1, 2])["p_greater"] == 3/8
    frame = pd.DataFrame({"unit": np.repeat(np.arange(40), 3),
                          "kind": np.repeat(list("abcd"), 30),
                          "full": np.tile([101., 102., 200.], 40)})
    for key in ("hybrid", "repo_lp", "satlib", "slope_aware", "reach1", "reach2"):
        frame[key] = 100.
    units, report = study.summarize(frame, True)
    assert len(units) == 40
    primary = report["full_minus_hybrid"]
    assert primary["ci95_pp"] == [2., 2.] and primary["p_greater"] == 2**-40
