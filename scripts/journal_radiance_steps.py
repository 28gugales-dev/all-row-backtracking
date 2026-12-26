"""Independent-simulator check of docs/journal/RADIANCE_STEPS_DESIGN.md.
Same environment as journal_radiance.py. Run: python scripts/journal_radiance_steps.py [workers]"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import sys

import journal_radiance as jr          # sets one thread per worker; import before numpy
import numpy as np
import pandas as pd
from isefsim import shading, terrain

STEPS = {"first": ("reach1", "hybrid", 20), "second": ("reach2", "reach1", 5), "rest": ("full", "reach2", 5)}


def job(key):
    d, meta = np.load(jr.RUNS/f"{key}.npz"), json.loads((jr.RUNS/f"{key}.json").read_text())
    field = terrain.Field(d["u"], d["z"], jr.W)
    sun = pd.DataFrame({c: d[c] for c in ("apparent_zenith", "azimuth", "dni", "dhi", "ghi", "psza")},
                       index=pd.to_datetime(d["time"]))
    angle, model, clear = {m: d[m] for m in ("hybrid", "reach1", "reach2", "full")}, {}, {}
    for m, th in angle.items():
        clear[m], rest = shading.poa_parts(th, sun)
        f = shading.shaded_fraction_exact(field, th, sun)
        model[m] = (clear[m]*shading.beam_multiplier(f, "1p_halfcut") + rest).sum(1)
        np.testing.assert_allclose(model[m].sum(), meta["energy"][m], rtol=1e-9)
    base, module, rows = meta["energy"]["slope_aware"], jr.Module(), []
    rng = np.random.default_rng(meta["case"]["unit"] + len(sun))
    out = dict(key=key, kind=meta["case"]["kind"], unit=meta["case"]["unit"], climate=meta["case"]["climate"])
    for name, (a, b, step) in STEPS.items():
        differ = np.flatnonzero(np.abs(angle[a] - angle[b]).max(1) > 1e-9)
        annual, h = model[a].sum() - model[b].sum(), []
        for t in differ[rng.integers(min(step, max(len(differ), 1)))::step]:
            r = sun.iloc[t]
            sa, sb = (jr.score(module, *jr.light(field.u, field.z, angle[m][t],
                                                 (r.apparent_zenith, r.azimuth, r.dni, r.dhi)), clear[m][t]) for m in (a, b))
            h.append(dict(key=key, step=name, hour=int(t), elevation=90-r.apparent_zenith, model=model[a][t]-model[b][t],
                          circuit=sa["circuit"]-sb["circuit"], light=sa["light"]-sb["light"]))
        rows += h
        h = pd.DataFrame(h, columns=["model", "circuit", "light"])
        scale = len(differ)/max(len(h), 1)
        out |= {f"{name}_differing": len(differ), f"{name}_sampled": len(h), f"{name}_model": 100*annual/base}
        for k in ("circuit", "light"):
            out[f"{name}_{k}"] = 100*(annual + scale*(h[k] - h.model).sum())/base
            out[f"{name}_{k}_plain"] = 100*scale*h[k].sum()/base
    return out, pd.DataFrame(rows)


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
    cases.to_csv(jr.OUT/"radiance_steps_cases.csv", index=False)
    pd.concat([res[k][1] for k in keys]).round(5).to_csv(jr.OUT/"radiance_steps_hours.csv", index=False)
    table = pd.DataFrame([jr.summary(cases, c) for c in cases.columns[4:] if not c.endswith(("_differing", "_sampled"))])
    table.to_csv(jr.OUT/"radiance_steps_summary.csv", index=False)
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
