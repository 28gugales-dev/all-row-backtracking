"""Third part of docs/journal/CLOCK_AMENDMENT.md. Run: python scripts/journal_offset.py [workers]"""
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np
import pandas as pd
import pvlib

import journal_inputs as ji
import journal_replication as jr
from isefsim import baselines, solar

PAIRS = (("full", "hybrid"), ("full", "satlib"), ("full", "slope_aware"), ("reach2", "reach1"), ("full", "reach2"))


def shifted(name, minutes):
    """solar.pvgis_year with another clock offset. That file stays untouched because the run manifests hold its hash."""
    lat, lon = jr.CLIMATES[name]
    data = pd.read_csv(jr.weather_path(name), index_col=0, parse_dates=True)
    times = pd.DatetimeIndex([t.replace(year=2023) for t in data.index]) + pd.Timedelta(minutes=minutes)
    loc = pvlib.location.Location(lat, lon)
    sp, data = loc.get_solarposition(times), data.set_axis(times)
    data["dni"] = pvlib.irradiance.dni(data.ghi, data.dhi, sp.apparent_zenith, dni_clear=loc.get_clearsky(times).dni,
                                       clearsky_tolerance=1.1).fillna(0.)
    df = pd.concat([sp[["apparent_zenith", "azimuth"]], data[["ghi", "dni", "dhi"]]], axis=1)
    df = df[df.apparent_zenith < 90].sort_index()
    df["psza"] = solar.psza(df.apparent_zenith, df.azimuth)
    if minutes == 30:
        pd.testing.assert_frame_equal(df, solar.pvgis_year(lat, lon, name), check_names=False, check_freq=False)
    return df


def job(case):
    field, _ = jr.inputs(case)
    rows = []
    for minutes in (25, 30, 35):
        sun = shifted(case["climate"], minutes).iloc[case["unit"] % 4::4]
        ours, theirs = ji.tables(field, sun)
        plan = dict(slope_aware=baselines.slope_aware(field, sun), satlib=theirs, hybrid=ji.hybrid(field, sun, ours),
                    reach1=ji.search(field, sun, reach=1, refine=False), reach2=ji.search(field, sun, reach=2, refine=False), full=ji.search(field, sun))
        rows.append(dict(key=case["key"], kind=case["kind"], unit=case["unit"], climate=case["climate"], minutes=minutes, hours=len(sun),
                         **{k: float(jr.power(field, sun, v).sum()) for k, v in plan.items()}))
    return rows


if __name__ == "__main__":
    cases = [c for c in jr.synthetic("run") if c["climate"] != "greensboro"]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as ex:
        d = pd.DataFrame(sum(ex.map(job, cases), []))
    assert len(d) == 240 and d.key.nunique() == 80
    d.to_csv(ji.OUT / "offset_cases.csv", index=False)
    t = pd.DataFrame([dict(minutes=m, contrast=f"{a} - {b}", **{k: v for k, v in ji.summary(g, a, b).items() if k != "contrast"})
                      for m, g in d.groupby("minutes") for a, b in PAIRS])
    t.to_csv(ji.OUT / "offset_summary.csv", index=False)
    print(t.round(4).to_string(index=False))
