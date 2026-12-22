"""Post hoc checks A and B of docs/journal/POSTHOC_DESIGN.md. Run: python scripts/journal_posthoc.py [workers]"""
from concurrent.futures import ProcessPoolExecutor
import json
import sys

import numpy as np
import pandas as pd

import journal_replication as jr
import pvlib
from isefsim import baselines, competitors, lp, optimal, solar

OUT = jr.ROOT / "docs/journal/results"
RUNS = jr.ROOT / "journal-runs/replication"
LIMITS = {"none": None, "5": 50.0, "2": 20.0, "1": 10.0}      # degrees per minute: degrees per 10-minute step


COORDS = dict(jr.CLIMATES, greensboro=(36.07, -79.79))


def weather_days(lat, lon, hourly):
    """12 real-weather days at 10-min steps: hourly clear-sky indices (GHI, DNI) interpolated onto 10-min clear sky."""
    loc = pvlib.location.Location(lat, lon)
    year = hourly.index[0].year
    out = []
    for m in range(1, 13):
        date = pd.Timestamp(f"{year}-{m:02d}-21").date()
        h = hourly[hourly.index.date == date]
        ten = solar.clearsky_day(lat, lon, str(date), freq="10min")
        if len(h) < 4 or ten.empty:
            continue
        cs = loc.get_clearsky(h.index, model="ineichen")
        k = lambda a, b: np.clip(np.where(cs[b] > 20, h[a] / cs[b].where(cs[b] > 20), np.nan), 0, 1.5)
        t_h, t_10 = h.index.asi8, ten.index.asi8
        for col, ratio in (("ghi", k("ghi", "ghi")), ("dni", k("dni", "dni"))):
            ok = np.isfinite(ratio)
            ten[col] = ten[col] * (np.interp(t_10, t_h[ok], ratio[ok]) if ok.any() else 0.0)
        ten["dhi"] = np.clip(ten.ghi - ten.dni * np.cos(np.radians(ten.apparent_zenith)), 0, None)
        out.append(ten)
    return pd.concat(out)


def follow(target, days, cap):
    """Move each row toward its target by at most cap per step, restarting each day on target."""
    if cap is None:
        return target
    out = target.copy()
    for t in range(1, len(out)):
        if days[t] == days[t - 1]:
            out[t] = out[t - 1] + np.clip(target[t] - out[t - 1], -cap, cap)
    return out


def check_follow():
    x = np.array([[0.0], [30.0], [30.0], [-60.0]])
    got = follow(x, [1, 1, 1, 2], 20.0)[:, 0].tolist()
    assert got == [0.0, 20.0, 30.0, -60.0], got


def job(case):
    field, sun = jr.inputs(case)
    old = json.loads((RUNS / f"{case['key']}.json").read_text())["energy"]
    slope = jr.power(field, sun, baselines.slope_aware(field, sun)).sum()
    np.testing.assert_allclose(slope, old["slope_aware"], rtol=1e-10)
    it = jr.power(field, sun, competitors.aj2024(field, sun)).sum()
    base = dict(key=case["key"], kind=case["kind"], unit=case["unit"], climate=case["climate"])
    a = dict(base, iterative=it, **{k: old[k] for k in ("slope_aware", "hybrid", "full", "satlib", "repo_lp")})

    ten = weather_days(*COORDS[case["climate"]], sun)
    plan = {"slope_aware": baselines.slope_aware(field, ten), "repo_lp": lp.lp_lookup(field, ten),
            "iterative": competitors.aj2024(field, ten)}
    plan["uniform"], u = jr.uniform(field, ten)
    p = jr.power(field, ten, plan["repo_lp"])
    plan["hybrid"] = np.where((u > p)[:, None], plan["uniform"], plan["repo_lp"])
    for name, reach, refine in (("reach1", 1, False), ("full", 2, True)):
        plan[name] = optimal.rowchain_dp_exact(field, ten, jr.EL, grid=jr.GRID, reach=reach, refine=refine, eps=0.)[0]
    days = ten.index.date
    b = [dict(base, limit=lim, samples=len(ten),
              **{k: jr.power(field, ten, follow(th, days, cap)).sum() for k, th in plan.items()})
         for lim, cap in LIMITS.items()]
    print(case["key"], flush=True)
    return a, b


def summary(d, x, y):
    """Median of profile medians with the registered stratified bootstrap."""
    pp = (100 * (d[x] - d[y]) / d.slope_aware)
    units = pp.groupby([d.kind, d.unit]).median()
    rng = np.random.default_rng(60621)
    draws = [rng.choice(units[k].to_numpy(), (10000, 10)) for k in sorted(d.kind.unique())]
    lo, hi = np.percentile(np.median(np.concatenate(draws, 1), 1), [2.5, 97.5])
    return dict(contrast=f"{x} - {y}", median=units.median(), lo=lo, hi=hi,
                cases=int((pp > 0).sum()), profiles=int((units > 0).sum()))


def main():
    check_follow()
    cases = list(jr.synthetic("run"))
    assert len(cases) == 120
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as ex:
        res = list(ex.map(job, cases))
    a, b = pd.DataFrame([r[0] for r in res]), pd.DataFrame([x for r in res for x in r[1]])
    a.to_csv(OUT / "posthoc_iterative.csv", index=False)
    b.to_csv(OUT / "posthoc_motor.csv", index=False)
    rows = [dict(limit="annual", **summary(a, *c)) for c in
            (("full", "hybrid"), ("full", "iterative"), ("hybrid", "iterative"), ("iterative", "slope_aware"))]
    for lim in LIMITS:
        d = b[b.limit == lim].reset_index(drop=True)
        rows += [dict(limit=lim, **summary(d, "full", y)) for y in ("hybrid", "iterative", "repo_lp", "slope_aware")]
        rows.append(dict(limit=lim, **summary(d, "reach1", "hybrid")))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "posthoc_summary.csv", index=False)
    print(t.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
