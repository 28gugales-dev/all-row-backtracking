"""docs/journal/SPACING_DESIGN.md. Run: python scripts/journal_spacing.py [workers]"""
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np
import pandas as pd

import journal_inputs as ji
import journal_replication as jr
from journal_blocked import blocked
from isefsim import baselines, terrain

PITCHES = (4.2, 5.25, 6., 7.5)
AGES = (.25, .5, 1.)
PAIRS = (("reach2", "reach1"), ("full", "reach2"), ("full", "hybrid"), ("full", "satlib"), ("full", "slope_aware"))


def job(case):
    base, year = jr.inputs(case)
    pick = np.arange(case["unit"] % 4, len(year), 4)
    who = {k: case[k] for k in ("key", "kind", "unit", "climate")}
    make = terrain.as_built_roughness if case["kind"] == "bumps" else terrain.sinusoid
    sun, wide = year.iloc[pick], []
    for pitch in PITCHES:
        field = make(10, pitch, jr.WIDTH, jr.CLASSES[case["kind"]], rng=case["unit"])
        ours, theirs = ji.tables(field, sun)
        plan = dict(slope_aware=baselines.slope_aware(field, sun), satlib=theirs, hybrid=ji.hybrid(field, sun, ours),
                    reach1=ji.search(field, sun, reach=1, refine=False), reach2=ji.search(field, sun, reach=2, refine=False), full=ji.search(field, sun))
        if pitch == jr.PITCH:
            np.testing.assert_array_equal(field.z, base.z)
            with np.load(jr.ROOT / f"journal-runs/replication/{case['key']}.npz") as z:
                np.testing.assert_allclose(plan["full"], z["full"][pick])                # same planner as the archive
            keep = plan, ours
        wide.append(dict(who, pitch=pitch, hours=len(sun), **{k: float(jr.power(field, sun, v).sum()) for k, v in plan.items()}))
    off = blocked(year)
    lit = ~off[pick]
    now = year.iloc[pick[lit]]
    past = ji.stale(year[~off], *ji.COORDS[case["climate"]]).loc[now.index]
    plan, ours = keep
    s = lambda th: float(jr.power(base, now, th).sum())
    late = []
    for age in AGES:
        mix = now.copy()
        for c in ("ghi", "dni", "dhi"):
            mix[c] = age * past[c] + (1 - age) * now[c]
        late.append(dict(who, age=age, slope_aware=s(plan["slope_aware"][lit]), satlib=s(plan["satlib"][lit]),
                         hybrid=s(ji.hybrid(base, mix, ours[lit])), full=s(ji.search(base, mix))))
    return wide, late


if __name__ == "__main__":
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as ex:
        out = list(ex.map(job, list(jr.synthetic("run"))))
    for name, k, by, pairs in (("spacing", 0, "pitch", PAIRS), ("age", 1, "age", PAIRS[2:])):
        d = pd.DataFrame(sum((o[k] for o in out), []))
        assert d.key.nunique() == 120 and (d.groupby(by).size() == 120).all()
        d.to_csv(ji.OUT / f"{name}_cases.csv", index=False)
        rows = []
        for v, g in d.groupby(by):
            for a, b in pairs:
                pp = (100 * (g[a] - g[b]) / g.slope_aware).groupby(g.climate)
                rows.append({by: v, **ji.summary(g, a, b), **pp.median().round(3).to_dict()})
        t = pd.DataFrame(rows)
        t.to_csv(ji.OUT / f"{name}_summary.csv", index=False)
        print(t.round(4).to_string(index=False), "\n")
