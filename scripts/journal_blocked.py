"""Second part of docs/journal/CLOCK_AMENDMENT.md. Run: python scripts/journal_blocked.py [workers]"""
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np
import pandas as pd

import journal_inputs as ji
import journal_replication as jr
from isefsim import competitors

MAIN = ("slope_aware", "satlib", "repo_lp", "hybrid", "reach1", "reach2", "full")


def blocked(year):
    """No beam in any record at this UTC hour within 15 days, sun below 25 degrees."""
    day, hour, dni = year.index.dayofyear.to_numpy(), year.index.hour.to_numpy(), year.dni.to_numpy()
    out = np.zeros(len(year), bool)
    for h in np.unique(hour):
        k = np.flatnonzero(hour == h)
        gap = np.abs(day[k][:, None] - day[k][None])
        out[k] = np.where(np.minimum(gap, 365 - gap) <= 15, dni[k][None], 0).max(1) == 0
    return out & (year.apparent_zenith.to_numpy() > 65)


def job(case):
    field, year = jr.inputs(case)
    off = blocked(year)
    with np.load(jr.ROOT / f"journal-runs/replication/{case['key']}.npz") as z:
        keep = {k: z[k] for k in MAIN}
    row = dict(key=case["key"], kind=case["kind"], unit=case["unit"], climate=case["climate"], hours=len(year), blocked=int(off.sum()),
               blocked_ghi=float(year.ghi[off].sum() / year.ghi.sum()))
    row.update({f"year_{k}": float(jr.power(field, year, v)[~off].sum()) for k, v in keep.items()})
    rng = np.random.default_rng([20261222, case["unit"], sorted(jr.CLIMATES).index(case["climate"])])   # as journal_inputs
    pick = np.arange(rng.integers(4), len(year), 4)
    pick = pick[~off[pick]]
    sun, old = year.iloc[pick], ji.stale(year[~off], *ji.COORDS[case["climate"]]).loc[year.index[pick]]
    s = lambda th: float(jr.power(field, sun, th).sum())
    row.update({f"true_{k}": s(keep[k][pick]) for k in MAIN})
    row.update(true_iterative=s(competitors.aj2024(field, sun)), old_hybrid=s(ji.hybrid(field, old, keep["repo_lp"][pick])),
               old_full=s(ji.search(field, old)))
    return row


if __name__ == "__main__":
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as ex:
        d = pd.DataFrame(ex.map(job, list(jr.synthetic("run"))))
    assert len(d) == 120 and d.key.nunique() == 120 and (d.blocked[d.climate == "greensboro"] == 0).all()
    d.to_csv(ji.OUT / "blocked_cases.csv", index=False)
    rows = []
    for test, base, pairs in (("year", "year_slope_aware", [("year_full", f"year_{k}") for k in ("hybrid", "satlib", "slope_aware", "reach2")] + [("year_reach2", "year_reach1")]),
                              ("old weather", "true_slope_aware", [("old_full", "old_hybrid")] + [("old_full", f"true_{k}") for k in ("satlib", "iterative", "slope_aware")])):
        for a, b in pairs:
            r = ji.summary(d.assign(slope_aware=d[base]), a, b)
            v = 100 * (d[a] - d[b]) / d[base]
            rows.append(dict(test=test, **r, reading="holds" if r["lo"] > 0 else "lost" if r["hi"] < 0 else "unclear",
                             **{c: round(g.median(), 3) for c, g in v.groupby(d.climate)}, **{c + "_won": int((g > 0).sum()) for c, g in v.groupby(d.climate)}))
    t = pd.DataFrame(rows)
    t.to_csv(ji.OUT / "blocked_summary.csv", index=False)
    print(t.round(4).to_string(index=False))
