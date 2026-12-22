"""Independent-simulator check of docs/journal/RADIANCE_DESIGN.md.
Needs pyradiance==1.3.1 and pvmismatch==4.1 in a separate environment. Run: python scripts/journal_radiance.py [workers]"""
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import warnings

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import pyradiance
from pvmismatch import pvcell, pvmodule, pvsystem

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from isefsim import shading, terrain

RUNS, OUT = ROOT / "journal-runs/replication", ROOT / "docs/journal/results"
W, LENGTH, HUB, FAR, CELLS, SUB, STEP = 2.1, 100., 1.5, 300., 24, 4, 10
BIN = Path(pyradiance.__file__).parent
ENV = dict(os.environ, PATH=f"{BIN/'bin'}:/usr/bin:/bin", RAYPATH=f".:{BIN/'lib'}")
MATERIALS = "void plastic glass 0 0 5 .05 .05 .05 0 0\nvoid plastic soil 0 0 5 .2 .2 .2 0 0\n"
DOME = "skyfunc glow skyglow 0 0 4 1 1 1 0\nskyglow source sky 0 0 4 0 0 1 180\n"
SCORES = ("circuit", "light", "rule")


def run(cmd, text, cwd):
    p = subprocess.run(cmd, input=text.encode(), capture_output=True, env=ENV, cwd=cwd)
    if p.returncode:
        raise RuntimeError(p.stderr.decode())
    return p.stdout


def polygon(material, name, pts):
    return f"{material} polygon {name} 0 0 {3*len(pts)} " + " ".join(f"{v:.6f}" for p in pts for v in p) + "\n"


def scene(u, z, th, ground):
    """x east, y north, z up; the paper's u points west and positive rotations face west."""
    s, t = MATERIALS, np.radians(th)
    for i in range(len(u)):
        a, b = [(-(u[i] + k*W/2*np.cos(t[i])), z[i] - k*W/2*np.sin(t[i])) for k in (1, -1)]
        s += polygon("glass", f"r{i}", [(x, y, h) for (x, h), y in
                                       ((a, -LENGTH/2), (b, -LENGTH/2), (b, LENGTH/2), (a, LENGTH/2))])
    if ground:
        gu, gz = np.r_[u[0]-FAR, u, u[-1]+FAR], np.r_[z[0], z, z[-1]] - HUB
        for i in range(len(gu)-1):
            s += polygon("soil", f"g{i}", [(-gu[i+1], -FAR, gz[i+1]), (-gu[i], -FAR, gz[i]),
                                           (-gu[i], FAR, gz[i]), (-gu[i+1], FAR, gz[i+1])])
    return s


def sensors(u, z, th, n):
    """n points across each row at mid-length, 5 mm above the front, west edge first."""
    t = np.radians(np.asarray(th, float))[:, None]
    s = (.5 - (np.arange(n) + .5)/n)*W
    x, h = -(u[:, None] + s*np.cos(t) + .005*np.sin(t)), z[:, None] - s*np.sin(t) + .005*np.cos(t)
    pts = np.stack(np.broadcast_arrays(x, 0*x, h, -np.sin(t), 0*x, np.cos(t)), -1).reshape(-1, 6)
    return "\n".join(" ".join(f"{v:.6f}" for v in p) for p in pts)


def trace(pts, cwd, *opts):
    out = run(["rtrace", "-I+", "-h", "-ov", "-dt", "0", "-dj", "0", *opts, "s.oct"], pts, cwd).decode()
    return np.array([float(line.split()[0]) for line in out.splitlines() if line.strip()])


def light(u, z, th, sun, ground=True):
    """Direct [row, cell, sub] and diffuse [row, cell] irradiance in W/m2. sun = zenith, azimuth, dni, dhi."""
    zen, az, dni, dhi = sun
    sky = run(["gendaylit", "-ang", f"{90-zen:.5f}", f"{az-180:.5f}", "-W", f"{dni:.4f}", f"{dhi:.4f}",
               "-O", "1", "-g", "0.2"], "", None).decode()
    with tempfile.TemporaryDirectory() as d:
        Path(d, "s.rad").write_text(sky + DOME + scene(u, z, th, ground))
        Path(d, "s.oct").write_bytes(run(["oconv", "s.rad"], "", d))
        mid = sensors(u, z, th, CELLS)
        beam = trace(sensors(u, z, th, CELLS*SUB), d, "-ab", "0").reshape(len(u), CELLS, SUB)
        total = trace(mid, d, "-ab", "2", "-ad", "1000", "-as", "0", "-aa", "0", "-lw", ".0005")
        return beam, (total - trace(mid, d, "-ab", "0")).reshape(len(u), CELLS)


class Module:
    def __init__(self):
        pat = pvmodule.STD72
        self.row = np.empty(72, int)
        for substring in pat:
            for column in substring:
                for r, c in enumerate(column):
                    self.row[c["idx"]] = r
        self.sys = pvsystem.PVsystem(numberStrs=2, numberMods=1,
                                     pvmods=pvmodule.PVmodule(cell_pos=pat, pvcells=pvcell.PVcell()))
        self.full = self.sys.Pmp

    def power(self, cells):
        # shortcut: a 0.5 W/m2 floor keeps the I-V solver defined in darkness; irrelevant above about 5 W/m2
        e = np.maximum(cells, .5)/1000
        self.sys.setSuns({k: {0: {"cells": list(range(72)), "Ee": e[12*k:12*k+12][self.row]}} for k in (0, 1)})
        return 1000*self.sys.Pmp/self.full


def score(module, beam, diffuse, clear):
    """Sum over rows. clear[row] is the direct light the row would receive with nothing in the way."""
    cells = beam.mean(2) + diffuse
    lit = np.divide(beam.mean(2), clear[:, None], out=np.ones_like(diffuse), where=clear[:, None] > 1e-6)
    lost = np.clip(1 - lit, 0, 1).reshape(len(clear), 2, 12).sum(2)
    kept = np.clip(1 - lost, 0, 1).mean(1)
    return dict(circuit=sum(module.power(c) for c in cells), light=cells.mean(1).sum(),
                rule=(clear*kept + diffuse.mean(1)).sum())


def job(key):
    d, meta = np.load(RUNS/f"{key}.npz"), json.loads((RUNS/f"{key}.json").read_text())
    field = terrain.Field(d["u"], d["z"], W)
    sun = pd.DataFrame({c: d[c] for c in ("apparent_zenith", "azimuth", "dni", "dhi", "ghi", "psza")},
                       index=pd.to_datetime(d["time"]))
    model, clear = {}, {}
    for m in ("full", "hybrid"):
        clear[m], rest = shading.poa_parts(d[m], sun)
        f = shading.shaded_fraction_exact(field, d[m], sun)
        model[m] = (clear[m]*shading.beam_multiplier(f, "1p_halfcut") + rest).sum(1)
        np.testing.assert_allclose(model[m].sum(), meta["energy"][m], rtol=1e-9)
    differ = np.flatnonzero(np.abs(d["full"] - d["hybrid"]).max(1) > 1e-9)
    start = np.random.default_rng(meta["case"]["unit"] + len(sun)).integers(STEP)
    module, rows = Module(), []
    for t in differ[start::STEP]:
        r = sun.iloc[t]
        row = dict(key=key, hour=int(t), elevation=90-r.apparent_zenith, model=model["full"][t]-model["hybrid"][t])
        for ground in (True, False):
            s = {m: score(module, *light(field.u, field.z, d[m][t], (r.apparent_zenith, r.azimuth, r.dni, r.dhi),
                                         ground), clear[m][t]) for m in ("full", "hybrid")}
            for k in SCORES:
                row[f"{k}_{'ground' if ground else 'open'}"] = s["full"][k] - s["hybrid"][k]
        rows.append(row)
    h = pd.DataFrame(rows)
    scale = len(differ)/len(h)
    annual, base = model["full"].sum() - model["hybrid"].sum(), meta["energy"]["slope_aware"]
    out = dict(key=key, kind=meta["case"]["kind"], unit=meta["case"]["unit"], climate=meta["case"]["climate"],
               differing=len(differ), sampled=len(h), model=100*annual/base, model_plain=100*scale*h.model.sum()/base)
    for c in h.columns[4:]:
        out[c] = 100*(annual + scale*(h[c] - h.model).sum())/base
        out[f"{c}_plain"] = 100*scale*h[c].sum()/base
    print(key, out["model"], out["circuit_ground"], flush=True)
    return out, h


def summary(d, col):
    units = d[col].groupby([d.kind, d.unit]).median()
    rng = np.random.default_rng(60621)
    draws = [rng.choice(units[k].to_numpy(), (10000, 10)) for k in sorted(d.kind.unique())]
    lo, hi = np.percentile(np.median(np.concatenate(draws, 1), 1), [2.5, 97.5])
    return dict(score=col, median=units.median(), lo=lo, hi=hi, cases=int((d[col] > 0).sum()), profiles=int((units > 0).sum()))


def check():
    """A lone level row must see the horizontal irradiance; unshaded and one-cell-row-shaded modules must scale."""
    one = np.zeros(1)
    b, s = light(one, one, one, (40, 200, 800, 100))
    assert abs(b.mean() - 800*np.cos(np.radians(40))) < .5 and abs(s.mean() - 100) < 3, (b.mean(), s.mean())
    m, x = Module(), np.full(24, 1000.)
    assert abs(m.power(x) - 1000) < 1e-6
    x[0] = 0
    assert 450 < m.power(x) < 550


def main():
    check()
    keys = sorted(p.stem for p in RUNS.glob("*.npz"))
    assert len(keys) == 120
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as ex:
        res = list(ex.map(job, keys))
    cases = pd.DataFrame([r[0] for r in res])
    cases.to_csv(OUT/"radiance_cases.csv", index=False)
    pd.concat([r[1] for r in res]).round(5).to_csv(OUT/"radiance_hours.csv", index=False)
    table = pd.DataFrame([summary(cases, c) for c in cases.columns[6:]])
    table.to_csv(OUT/"radiance_summary.csv", index=False)
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
