"""Prospective synthetic experiment. See docs/journal/PROTOCOL.md before running."""
import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import resource
import sys
import tempfile
import time

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
import pvlib
import scipy
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from isefsim import baselines, lp, optimal, shading, solar, terrain

CLIMATES = {"greensboro": None, "phoenix": (33.45, -112.07), "seattle": (47.61, -122.33)}
CLASSES = {"rolling3": 3, "rolling8": 8, "rolling15": 15, "bumps": .01}
WIDTH, PITCH, HOURS = 2.1, 6., 1.
EL = "1p_halfcut"
GRID = np.arange(-60., 61.)
SITES = ROOT / "data/real_sites_1p.csv"
PIN = "cb36297ac9bdd0e1ff59a58aa002d2b265cc43f6"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def author_lp():
    # Kevin Anderson, satlib (BSD-3-Clause). External dependency, no vendored code.
    from satlib import _trigd
    from satlib.backtracking import linearprogramming as solver
    if (digest(solver.__file__) != "1ea5a840cefb8db5d998606360897fc79042e1eec87dca7c9a992db698396022"
            or digest(_trigd.__file__) != "e16548715e3b45d826c8f0733b53e7ee8aa24addb2b2ab6ef83a6a9e3e1b80cb"):
        raise RuntimeError(f"Use unmodified satlib at {PIN}")
    return solver.backtrack_lp2d


def synthetic(mode):
    if mode == "benchmark":
        kinds = [*CLASSES, "rolling15", "rolling8"]
        for i, kind in enumerate(kinds):
            seed = 831980 + i
            climate = list(CLIMATES)[i % 3]
            yield dict(key=f"{seed}-{climate}", unit=seed, kind=kind, climate=climate, smoke=False)
        return
    smoke = mode == "smoke"
    for j, kind in enumerate(CLASSES):
        for i in range(1 if smoke else 10):
            seed = 831970 + j if smoke else 913742600 + 10*j + i
            for climate in ([list(CLIMATES)[j % 3]] if smoke else CLIMATES):
                yield dict(key=f"{seed}-{climate}", unit=seed, kind=kind, climate=climate,
                           smoke=smoke)


def weather_path(name):
    if name == "greensboro":
        return Path(pvlib.__file__).parent / "data/723170TYA.CSV"
    return ROOT / f"data/pvgis_{name}.csv"


def inputs(case):
    name, kind = case["climate"], case["kind"]
    if kind == "plant":
        d = pd.read_csv(SITES)
        d = d[(d.case_id == case["unit"]) & (d.transect == case["transect"])].sort_values("row")
        if list(d.row) != list(range(10)):
            raise ValueError(case)
        field = terrain.Field(d.u_m, d.z_m - d.z_m.mean(), WIDTH)
        coords = d.lat.iloc[0], d.lon.iloc[0]
    else:
        make = terrain.as_built_roughness if kind == "bumps" else terrain.sinusoid
        field = make(10, PITCH, WIDTH, CLASSES[kind], rng=case["unit"])
        coords = CLIMATES[name]
    np.testing.assert_allclose(np.diff(field.u), PITCH, rtol=0, atol=1e-9)
    path = weather_path(name)
    if not path.is_file():
        raise FileNotFoundError(path)
    if coords is None:
        sun = solar.tmy_year(path)
    else:
        raw = pd.read_csv(path, index_col=0, parse_dates=True)
        if len(raw) != 8760 or not (raw.index.diff()[1:] == pd.Timedelta(hours=1)).all():
            raise ValueError(path)
        sun = solar.pvgis_year(*coords, name)
    if not (sun.index.is_unique and sun.index.is_monotonic_increasing and np.isfinite(sun).all().all()
            and (sun.apparent_zenith < 90).all() and 4000 < len(sun) < 5000):
        raise ValueError(path)
    if case["smoke"]:
        # Systematic sample across the year. No annual inference.
        sun = sun.iloc[np.linspace(0, len(sun)-1, 160, dtype=int)]
    return field, sun


def power(field, sun, angles):
    if (angles.shape != (len(sun), field.n) or not np.isfinite(angles).all()
            or np.abs(angles).max() > 60.0001):
        raise ValueError("Invalid schedule")
    f = shading.shaded_fraction_exact(field, angles, sun)
    beam, rest = shading.poa_parts(angles, sun)
    return (beam * shading.beam_multiplier(f, EL) + rest).sum(axis=1)


def uniform(field, sun):
    """All grid angles. For equal widths only the closest centre on either side can add shade."""
    beam, rest = shading.poa_parts(GRID[None, :], sun)
    psi = np.radians(sun.psza.to_numpy()[:, None])
    c = np.cos(psi)*field.u - np.sin(psi)*field.z
    w = field.width * np.abs(np.cos(np.radians(GRID) - psi))
    score = field.n * rest
    for i in range(field.n):
        d = c - c[:, [i]]
        upstream = psi * (field.u - field.u[i]) > 0
        a = np.where(upstream & (d < 0), -d, np.inf).min(1)[:, None]
        b = np.where(upstream & (d >= 0), d, np.inf).min(1)[:, None]
        covered = np.maximum(w-a, 0) + np.maximum(w-b, 0)
        f = np.divide(covered, w, out=np.zeros_like(w), where=w >= 1e-12)
        score += beam * shading.beam_multiplier(np.minimum(f, 1), EL)
    angles = np.repeat(GRID[score.argmax(1), None], field.n, axis=1)
    p = power(field, sun, angles)
    np.testing.assert_allclose(p, score.max(1), rtol=1e-9, atol=1e-7)
    return angles, p


def compare(field, sun):
    if shading.SKY != "isotropic" or shading.BIFACIAL is not None:
        raise ValueError("Unexpected scoring model")
    grid = np.arange(-90., 90.1, .5)
    tables = {
        "repo_lp": np.array([lp.solve_step(field, p, f_cap=0.) for p in grid]),
        "satlib": author_lp()(grid, -field.u[::-1], field.z[::-1], WIDTH, 60.,
                              gang_size=1, max_shaded_fraction=0)[:, ::-1],
    }
    angles = {"slope_aware": baselines.slope_aware(field, sun)}
    for name, table in tables.items():
        if not np.isfinite(table).all() or np.abs(table).max() > 60.0001:
            raise ValueError(name)
        angles[name] = np.column_stack([np.interp(sun.psza, grid, col) for col in table.T])
    scores = {k: power(field, sun, a) for k, a in angles.items()}
    angles["uniform"], scores["uniform"] = uniform(field, sun)
    switch = scores["uniform"] > scores["repo_lp"]
    angles["hybrid"] = np.where(switch[:, None], angles["uniform"], angles["repo_lp"])
    scores["hybrid"] = np.maximum(scores["uniform"], scores["repo_lp"])
    info = {"uniform_steps": int(switch.sum())}
    for name, reach, refine in [("full", 2, True), ("reach1", 1, False), ("reach2", 2, False)]:
        start = time.perf_counter()
        angles[name], diag = optimal.rowchain_dp_exact(field, sun, EL, grid=GRID, reach=reach,
                                                       refine=refine, eps=0.)
        info[name] = dict(diag, seconds=time.perf_counter()-start)
        scores[name] = power(field, sun, angles[name])
    for k in ("reach1", "reach2"):
        if np.any(scores[k] - scores["full"] > 1e-8*np.maximum(1., scores[k])):
            raise ValueError(f"Check refinement against {k}")
    energy = {k: float(p.sum()*HOURS) for k, p in scores.items()}
    if not all(np.isfinite(e) and e > 0 for e in energy.values()):
        raise ValueError(energy)
    return energy, info, angles


def write_json(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def run_case(job):
    case, out = job
    start = time.perf_counter()
    field, sun = inputs(case)
    energy, info, angles = compare(field, sun)
    key = case["key"]
    archive = out / f"{key}.npz"
    with archive.with_suffix(".partial").open("wb") as f:
        np.savez_compressed(f, u=field.u, z=field.z, time=sun.index.astype(str).to_numpy(dtype=str),
                            hours=HOURS, **angles, **{c: sun[c].to_numpy() for c in sun.columns})
    archive.with_suffix(".partial").replace(archive)
    sha = digest(archive)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    mib = rss / (1024**2 if sys.platform == "darwin" else 1024)
    elapsed = time.perf_counter()-start
    write_json(out / f"{key}.json", dict(case=case, energy=energy, info=info, samples=len(sun),
               seconds=elapsed, worker_peak_MiB=mib, archive_sha256=sha))
    print(f"{key}: {len(sun)} samples, {elapsed:.2f} s, {mib:.1f} MiB, {info}", flush=True)


def signed_rank(values):
    """Exact upper tail conditional on nonzero absolute ranks, including ties."""
    x = np.asarray(values)
    x = x[x != 0]
    ranks = np.rint(2*rankdata(np.abs(x))).astype(int)
    observed = int(ranks[x > 0].sum())
    counts = [1]
    for rank in ranks:
        # Each old subset either omits this rank or includes it once.
        counts += [0]*rank
        for j in range(len(counts)-1, rank-1, -1):
            counts[j] += counts[j-rank]
    return dict(n_nonzero=len(x), w_plus=observed/2, p_greater=sum(counts[observed:])/2**len(x))


def summarize(frame, synthetic_test):
    pairs = [("full", k) for k in ("hybrid", "repo_lp", "satlib", "slope_aware", "reach2")]
    pairs += [("reach2", "reach1"), ("reach1", "hybrid")]
    summary = {}
    units = {}
    for a, b in pairs:
        name = f"{a}_minus_{b}"
        delta = 100*(frame[a]-frame[b])/frame.slope_aware
        x = delta.groupby([frame.kind, frame.unit]).median()
        if len(x) != 40 or x.isna().any():
            raise ValueError("Incomplete clusters")
        units[name] = x
        rng = np.random.default_rng(60621)
        draws = np.column_stack([rng.choice(g.to_numpy(), size=(10000, len(g)))
                                 for _, g in x.groupby(level=0)])
        ci = np.percentile(np.median(draws, axis=1), [2.5, 97.5]).tolist()
        summary[name] = dict(median_pp=float(x.median()), ci95_pp=ci, case_wins=int((delta > 0).sum()),
                             cases=len(delta), unit_wins=int((x > 0).sum()), **signed_rank(x))
    if synthetic_test:
        summary["primary_pass"] = summary["full_minus_hybrid"]["ci95_pp"][0] > 0
    return pd.DataFrame(units), summary


def manifest(cases):
    author_lp()
    paths = [ROOT / "uv.lock", ROOT / "scripts/journal_replication.py",
             ROOT / "scripts/journal_real_2p.py", ROOT / "docs/journal/PROTOCOL.md",
             *sorted((ROOT / "src/isefsim").glob("*.py"))]
    if cases[0]["kind"] == "plant":
        paths.append(SITES)
    return dict(cases=cases, satlib=PIN, python=sys.version, platform=sys.platform,
                packages={m.__name__: m.__version__ for m in [np, pd, pvlib, scipy]},
                sources={str(p.relative_to(ROOT)): digest(p) for p in paths},
                weather={n: digest(weather_path(n)) for n in {c["climate"] for c in cases}})


def checkpoint(case, out):
    path = out / (case["key"] + ".json")
    if not path.exists():
        return None
    record = json.loads(path.read_text())
    archive = path.with_suffix(".npz")
    if record["case"] != case or record["archive_sha256"] != digest(archive):
        raise ValueError(f"Inconsistent checkpoint {path}")
    return {**case, **record["energy"], "samples": record["samples"],
            "seconds": record["seconds"], "worker_peak_MiB": record["worker_peak_MiB"]}


def main(real_cases=None):
    parser = argparse.ArgumentParser(description=__doc__)
    modes = ["check", "run", "report", "all"] if real_cases else ["check", "run", "report", "smoke", "benchmark"]
    parser.add_argument("mode", choices=modes)
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=6)
    args = parser.parse_args()
    smoke = args.mode in ("smoke", "benchmark")
    cases = list(real_cases() if real_cases else synthetic(args.mode))
    config = manifest(cases)
    if args.mode == "check":
        print(json.dumps(config, indent=2, sort_keys=True))
        return
    label = "plants" if real_cases else "replication"
    out = Path(tempfile.mkdtemp(prefix="jpv-")) if smoke else ROOT / "journal-runs" / label
    print(out, flush=True)
    out.mkdir(parents=True, exist_ok=True)
    path = out / "manifest.json"
    if path.exists():
        if json.loads(path.read_text()) != config:
            raise ValueError(f"Manifest mismatch. Preserve {out} separately before restarting.")
    elif args.mode == "report" or any(out.iterdir()):
        raise ValueError(f"No manifest in {out}")
    else:
        write_json(path, config)

    stages = [("smoke" if smoke else "synthetic", cases)]
    if real_cases:
        stages = [("transect0", [c for c in cases if c["transect"] == 0])]
        if args.mode in ("all", "report"):
            stages.append(("all", cases))
    for stage, batch in stages:
        todo = [(c, out) for c in batch if checkpoint(c, out) is None]
        print(f"{stage}: {len(todo)}/{len(batch)} remaining", flush=True)
        if todo:
            if args.mode == "report":
                if stage == "all" and len(todo) == 120:
                    return
                raise ValueError("No inference on incomplete batch")
            with ProcessPoolExecutor(args.workers) as pool:
                list(pool.map(run_case, todo))
        frame = pd.DataFrame(checkpoint(c, out) for c in batch)
        frame.to_csv(out / f"{stage}-cases.csv", index=False)
        if not smoke:
            units, stats = summarize(frame, real_cases is None)
            units.to_csv(out / f"{stage}-units.csv")
            write_json(out / f"{stage}-summary.json", stats)
            print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
