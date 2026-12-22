"""Independent recomputation of the preregistered primary result from per-case energies (standard library + numpy only)."""
import csv, json, sys
from pathlib import Path
import numpy as np
here = Path(__file__).parent
raw = Path(sys.argv[1]) if len(sys.argv) > 1 else None
table = here / "replication_cases.csv"
if raw:
    recs = [json.loads(p.read_text()) for p in sorted(raw.glob("9137426*.json"))]
    names = sorted(recs[0]["energy"])
    with table.open("w", newline="") as f:
        w = csv.writer(f); w.writerow(["unit", "kind", "climate", "archive_sha256", *names])
        for r in recs:
            c = r["case"]; w.writerow([c["unit"], c["kind"], c["climate"], r["archive_sha256"], *[repr(r["energy"][n]) for n in names]])
rows = list(csv.DictReader(table.open()))
assert len(rows) == 120 and len({(r["unit"], r["climate"]) for r in rows}) == 120
units = {}
for r in rows:
    d = 100 * (float(r["full"]) - float(r["hybrid"])) / float(r["slope_aware"])
    units.setdefault((int(r["unit"]) - 913742600) // 10, {}).setdefault(int(r["unit"]), []).append(d)
assert sorted(units) == [0, 1, 2, 3] and all(len(u) == 10 and all(len(v) == 3 for v in u.values()) for u in units.values())
order = ["bumps", "rolling15", "rolling3", "rolling8"]  # classes sorted by name
cls = {"rolling3": 0, "rolling8": 1, "rolling15": 2, "bumps": 3}
s = [np.array([np.median(units[cls[k]][u]) for u in sorted(units[cls[k]])]) for k in order]
rng = np.random.default_rng(60621)
boot = np.median(np.concatenate([x[rng.integers(0, 10, (10000, 10))] for x in s], axis=1), axis=1)
lo, hi = np.percentile(boot, [2.5, 97.5])
print(json.dumps({"median_pp": float(np.median(np.concatenate(s))), "ci95_pp": [float(lo), float(hi)], "primary_pass": bool(lo > 0),
                  "min_unit_pp": float(min(x.min() for x in s)), "median_by_class": {k: float(np.median(x)) for k, x in zip(order, s)}}, indent=1))
