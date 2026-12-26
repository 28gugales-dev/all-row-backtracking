"""docs/journal/INPUTS_DESIGN.md. Run: python scripts/journal_inputs.py check | run [workers] | report"""
from concurrent.futures import ProcessPoolExecutor
import json
import sys

import numpy as np
import pandas as pd
import pvlib

import journal_replication as jr
from journal_posthoc import COORDS, summary
from isefsim import baselines, competitors, lp, optimal, shading, terrain

OUT = jr.ROOT / "docs/journal/results"
RUNS = jr.ROOT / "journal-runs/inputs"
LEVELS = (1, 2, 5)                                   # cm
RIVALS = ("hybrid", "satlib", "iterative", "slope_aware")
shading.RUNGS["strict"] = (1, 10**9)                 # any shade costs the row its whole beam


def search(field, sun, el=jr.EL, reach=2, refine=True, eps=0.):
    return optimal.rowchain_dp_exact(field, sun, el, grid=jr.GRID, reach=reach, refine=refine, eps=eps)[0]


def hybrid(field, sun, table):
    common, u = jr.uniform(field, sun)
    return np.where((u > jr.power(field, sun, table))[:, None], common, table)


def tables(field, sun):
    grid = np.arange(-90., 90.1, .5)
    ours = np.array([lp.solve_step(field, p, f_cap=0.) for p in grid])
    theirs = jr.author_lp()(grid, -field.u[::-1], field.z[::-1], jr.WIDTH, 60., gang_size=1, max_shaded_fraction=0)[:, ::-1]
    return [np.column_stack([np.interp(sun.psza, grid, c) for c in t.T]) for t in (ours, theirs)]


def stale(sun, lat, lon):
    """Last hour's clear-sky indices at the current sun position; clear sky after a gap."""
    cs = pvlib.location.Location(lat, lon).get_clearsky(sun.index, model="ineichen")
    gap = pd.Series(sun.index).diff().to_numpy() != np.timedelta64(1, "h")
    out = sun.copy()
    for c in ("ghi", "dni"):
        k = (sun[c] / cs[c].where(cs[c] > 20)).clip(0, 1.5).shift(1).where(~gap).fillna(1.)
        out[c] = cs[c] * k
    out["dhi"] = np.clip(out.ghi - out.dni * np.cos(np.radians(out.apparent_zenith)), 0, None)
    return out


def job(case):
    path = RUNS / f"{case['key']}.json"
    if path.exists():
        return json.loads(path.read_text())
    field, year = jr.inputs(case)
    rng = np.random.default_rng([20261222, case["unit"], sorted(jr.CLIMATES).index(case["climate"])])
    pick = np.arange(rng.integers(4), len(year), 4)
    sun, old = year.iloc[pick], stale(year, *COORDS[case["climate"]]).iloc[pick]
    with np.load(jr.ROOT / f"journal-runs/replication/{case['key']}.npz") as z:
        keep = {k: z[k][pick] for k in ("slope_aware", "repo_lp", "satlib", "hybrid", "reach1", "reach2", "full")}
    s = lambda th: float(jr.power(field, sun, th).sum())
    row = dict(key=case["key"], kind=case["kind"], unit=case["unit"], climate=case["climate"], hours=len(sun),
               **{f"true_{k}": s(v) for k, v in keep.items()}, true_iterative=s(competitors.aj2024(field, sun)))
    np.testing.assert_allclose(search(field, sun.iloc[:60]), keep["full"][:60])       # same planner as the archive
    error = rng.standard_normal(field.n)
    for cm in LEVELS:
        wrong = terrain.Field(field.u, field.z + cm / 100 * error, field.width)
        ours, theirs = tables(wrong, sun)
        plan = dict(slope_aware=baselines.slope_aware(wrong, sun), iterative=competitors.aj2024(wrong, sun), repo_lp=ours,
                    satlib=theirs, hybrid=hybrid(wrong, sun, ours), reach1=search(wrong, sun, reach=1, refine=False), full=search(wrong, sun))
        row.update({f"cm{cm}_{k}": s(v) for k, v in plan.items()})
    row["old_hybrid"], row["old_full"] = s(hybrid(field, old, keep["repo_lp"])), s(search(field, old))
    beam = sun.assign(ghi=0., dhi=0.)
    row["src_beam"] = s(search(field, beam, eps=1e-6))
    row["src_strict"] = s(search(field, sun, "strict"))
    row["src_both"] = s(search(field, beam, "strict", eps=1e-6))
    high = sun.apparent_zenith.to_numpy() < 85
    for k in ("slope_aware", "reach1"):
        extra = (shading.shaded_fraction_exact(field, keep[k], sun) - shading.shaded_fraction_exact(field, keep[k], sun, max_reach=1) > 1e-3).any(1)
        row[f"far_{k}"], row[f"far5_{k}"] = float(extra.mean()), float(extra[high].mean())
    jr.write_json(path, row)
    print(case["key"], flush=True)
    return row


def check():
    # A flat field with no shade tolerance and beam only must track without any shade.
    case = next(jr.synthetic("run"))
    field, year = jr.inputs(case)
    sun = year.iloc[100:140]
    th = search(field, sun.assign(ghi=0., dhi=0.), "strict", eps=1e-6)
    lit = sun.dni.to_numpy() > 0
    f = shading.shaded_fraction_exact(field, th, sun)[lit]
    print("strict schedule, largest shade", f.max(), "| rows shaded", (f > 1e-6).mean())
    o = stale(year, *COORDS[case["climate"]])
    assert np.isfinite(o[["ghi", "dni", "dhi"]]).all().all() and len(o) == len(year)
    print("old weather, annual GHI ratio", o.ghi.sum() / year.ghi.sum(), "corr", np.corrcoef(o.ghi, year.ghi)[0, 1])


def report():
    cases = list(jr.synthetic("run"))
    d = pd.DataFrame([json.loads((RUNS / f"{c['key']}.json").read_text()) for c in cases])
    assert len(d) == 120 and d.key.nunique() == 120
    d.to_csv(OUT / "inputs_cases.csv", index=False)
    rows = []
    def add(test, a, b):
        x = d.assign(slope_aware=d.true_slope_aware)
        r = summary(x, a, b)
        rows.append(dict(test=test, **r, reading="holds" if r["lo"] > 0 else "lost" if r["hi"] < 0 else "unclear"))
    for r in RIVALS + ("reach2",): add("true inputs", "true_full", f"true_{r}")
    for cm in LEVELS:
        for r in RIVALS + ("reach1",): add(f"{cm} cm", f"cm{cm}_full", f"cm{cm}_{r}")
    add("old weather", "old_full", "old_hybrid")
    for r in RIVALS[1:]: add("old weather", "old_full", f"true_{r}")
    for v in ("src_beam", "src_strict", "src_both"):
        add("source", "true_full", v); add("source", v, "true_hybrid"); add("source", v, "true_satlib"); add("source", v, "true_slope_aware")
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "inputs_summary.csv", index=False)
    print(t.round(4).to_string(index=False))
    print(d[[c for c in d if c.startswith("far")]].median().round(4).to_string())


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    if sys.argv[1] == "run":
        RUNS.mkdir(parents=True, exist_ok=True)
        with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 6) as ex:
            list(ex.map(job, jr.synthetic("run")))
    if sys.argv[1] in ("run", "report"):
        report()
