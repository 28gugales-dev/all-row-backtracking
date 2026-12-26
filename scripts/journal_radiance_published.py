"""Independent-simulator check of docs/journal/RADIANCE_PUBLISHED_DESIGN.md.
Same environment as journal_radiance.py. Run: python scripts/journal_radiance_published.py [workers]"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import sys

import journal_radiance as jr          # sets one thread per worker; import before numpy
import numpy as np
import pandas as pd
from isefsim import competitors, shading, terrain

RIVALS, STEP = ("slope_aware", "satlib", "iterative"), 20
OLD = pd.read_csv(jr.OUT/"posthoc_iterative.csv").set_index("key")


def job(key):
    d, meta = np.load(jr.RUNS/f"{key}.npz"), json.loads((jr.RUNS/f"{key}.json").read_text())
    field = terrain.Field(d["u"], d["z"], jr.W)
    sun = pd.DataFrame({c: d[c] for c in ("apparent_zenith", "azimuth", "dni", "dhi", "ghi", "psza")},
                       index=pd.to_datetime(d["time"]))
    angle = {m: d[m] for m in ("full", "slope_aware", "satlib")}
    angle["iterative"] = competitors.aj2024(field, sun)
    model, clear = {}, {}
    for m, th in angle.items():
        clear[m], rest = shading.poa_parts(th, sun)
        f = shading.shaded_fraction_exact(field, th, sun)
        model[m] = (clear[m]*shading.beam_multiplier(f, "1p_halfcut") + rest).sum(1)
        want = OLD.loc[key, "iterative"] if m == "iterative" else meta["energy"][m]
        np.testing.assert_allclose(model[m].sum(), want, rtol=1e-9)
    differ = np.flatnonzero(np.max([np.abs(d["full"] - angle[m]).max(1) for m in RIVALS], 0) > 1e-9)
    start = np.random.default_rng(meta["case"]["unit"] + len(sun)).integers(STEP)
    module, rows = jr.Module(), []
    for t in differ[start::STEP]:
        r = sun.iloc[t]
        s = {m: jr.score(module, *jr.light(field.u, field.z, th[t], (r.apparent_zenith, r.azimuth, r.dni, r.dhi)),
                         clear[m][t]) for m, th in angle.items()}
        row = dict(key=key, hour=int(t), elevation=90-r.apparent_zenith)
        for m in RIVALS:
            row[f"{m}_model"] = model["full"][t] - model[m][t]
            for k in ("circuit", "light"):
                row[f"{m}_{k}"] = s["full"][k] - s[m][k]
        rows.append(row)
    h = pd.DataFrame(rows)
    scale, base = len(differ)/len(h), meta["energy"]["slope_aware"]
    out = dict(key=key, kind=meta["case"]["kind"], unit=meta["case"]["unit"], climate=meta["case"]["climate"],
               differing=len(differ), sampled=len(h))
    for m in RIVALS:
        annual = model["full"].sum() - model[m].sum()
        out[f"{m}_model"] = 100*annual/base
        for k in ("circuit", "light"):
            gap = h[f"{m}_{k}"] - h[f"{m}_model"]
            out[f"{m}_{k}"] = 100*(annual + scale*gap.sum())/base
            out[f"{m}_{k}_plain"] = 100*scale*h[f"{m}_{k}"].sum()/base
            out[f"{m}_{k}_se"] = 100*scale*np.sqrt(len(h))*gap.std()/base
    return out, h


def main():
    jr.check()
    keys = sorted(p.stem for p in jr.RUNS.glob("*.npz"))
    assert len(keys) == 120
    res = {}
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as ex:
        jobs = {ex.submit(job, k): k for k in keys}
        for f in as_completed(jobs):
            res[jobs[f]] = f.result()
            print(len(res), jobs[f], flush=True)
    cases = pd.DataFrame([res[k][0] for k in keys])
    cases.to_csv(jr.OUT/"radiance_published_cases.csv", index=False)
    pd.concat([res[k][1] for k in keys]).round(5).to_csv(jr.OUT/"radiance_published_hours.csv", index=False)
    table = pd.DataFrame([jr.summary(cases, c) for c in cases.columns[6:] if not c.endswith("_se")])
    table.to_csv(jr.OUT/"radiance_published_summary.csv", index=False)
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
