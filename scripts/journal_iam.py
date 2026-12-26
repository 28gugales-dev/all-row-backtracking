"""docs/journal/IAM_DESIGN.md. Run: python scripts/journal_iam.py [workers]"""
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np
import pandas as pd
import pvlib

import journal_inputs as ji
import journal_replication as jr
from isefsim import competitors, shading

KEEP = ("slope_aware", "satlib", "hybrid", "reach1", "reach2", "full")
PAIRS = [("full", k) for k in ("slope_aware", "iterative", "satlib", "hybrid", "reach2")] + [("reach2", "reach1"), ("reach1", "hybrid")]
TILT = np.arange(0., 61.)
DIFFUSE = pvlib.iam.marion_diffuse("physical", TILT)
# no ground is in view at zero tilt, so the average there is undefined and its weight is zero
DIFFUSE = {k: np.nan_to_num(np.asarray(DIFFUSE[k], float)) for k in ("sky", "ground")}


def power(field, sun, theta, glass=True):
    f = shading.shaded_fraction_exact(field, theta, sun)
    col = lambda c: sun[c].to_numpy()[:, None]
    tilt, azim = np.abs(theta), np.where(theta >= 0, 270., 90.)
    beam = shading.poa_parts(theta, sun)[0]
    sky, ground = pvlib.irradiance.isotropic(tilt, col("dhi")), pvlib.irradiance.get_ground_diffuse(tilt, col("ghi"), .2)
    if glass:
        beam = beam * np.nan_to_num(pvlib.iam.physical(pvlib.irradiance.aoi(tilt, azim, col("apparent_zenith"), col("azimuth"))))
        sky, ground = sky * np.interp(tilt, TILT, DIFFUSE["sky"]), ground * np.interp(tilt, TILT, DIFFUSE["ground"])
    return (beam * shading.beam_multiplier(f, jr.EL) + sky + ground).sum(1)


def job(case):
    field, sun = jr.inputs(case)
    with np.load(jr.ROOT / f"journal-runs/replication/{case['key']}.npz") as z:
        plans = {k: z[k] for k in KEEP}
    plans["iterative"] = competitors.aj2024(field, sun)
    np.testing.assert_allclose(power(field, sun, plans["full"], glass=False), jr.power(field, sun, plans["full"]), rtol=1e-9, atol=1e-7)
    return dict(key=case["key"], kind=case["kind"], unit=case["unit"], climate=case["climate"],
                **{k: float(power(field, sun, v).sum()) for k, v in plans.items()},
                **{f"plain_{k}": float(jr.power(field, sun, v).sum()) for k, v in plans.items()})


if __name__ == "__main__":
    assert abs(pvlib.iam.physical(0.) - 1) < 1e-9 and pvlib.iam.physical(80.) < .8 and np.all(DIFFUSE["sky"] > .9)
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as ex:
        d = pd.DataFrame(ex.map(job, list(jr.synthetic("run"))))
    assert len(d) == 120 and d.key.nunique() == 120
    d.to_csv(ji.OUT / "iam_cases.csv", index=False)
    rows = []
    for test, p in (("reflection", ""), ("no reflection", "plain_")):
        for a, b in PAIRS:
            r = ji.summary(d.assign(slope_aware=d[p + "slope_aware"]), p + a, p + b)
            rows.append(dict(test=test, **r, reading="holds" if r["lo"] > 0 else "lost" if r["hi"] < 0 else "unclear"))
    t = pd.DataFrame(rows)
    t.to_csv(ji.OUT / "iam_summary.csv", index=False)
    print(t.round(4).to_string(index=False))
    print("reflected share of slope-aware total", (1 - d.slope_aware / d.plain_slope_aware).median())
