"""Sun position, clear-sky weather, and the projected solar zenith angle (PSZA) for N-S axes."""
import pandas as pd
import pvlib

AXIS_AZIMUTH = 180.0


def clearsky_day(lat, lon, date, freq="10min", tz="UTC", altitude=0):
    """One clear-sky day (Ineichen): DataFrame with apparent_zenith, azimuth, ghi, dni, dhi, psza; sun above horizon only."""
    times = pd.date_range(f"{date} 00:00", f"{date} 23:59", freq=freq, tz=tz)
    loc = pvlib.location.Location(lat, lon, tz=tz, altitude=altitude)
    sp = loc.get_solarposition(times)
    cs = loc.get_clearsky(times, model="ineichen", solar_position=sp)
    df = pd.concat([sp[["apparent_zenith", "azimuth"]], cs], axis=1)
    df = df[df.apparent_zenith < 90].copy()
    df["psza"] = psza(df.apparent_zenith, df.azimuth)
    return df


def psza(zenith, azimuth):
    """Projected solar zenith angle for horizontal N-S axes; positive when the sun is west (afternoon)."""
    return pvlib.shading.projected_solar_zenith_angle(zenith, azimuth, axis_tilt=0, axis_azimuth=AXIS_AZIMUTH)


def tmy_year(path=None, year=2024):
    """A real-weather year: pvlib's bundled TMY3 (Greensboro NC, 723170TYA) unless `path` is given. Hourly, sun at
    mid-hour (TMY3 stamps the end of each hour), sun above horizon only; same columns as `clearsky_day`."""
    import os
    path = path or os.path.join(os.path.dirname(pvlib.__file__), "data", "723170TYA.CSV")
    # coerce_year breaks under pandas copy-on-write (pvlib 0.16.1), so set the year here (a leap year: some
    # TMY3 months come from leap source years)
    data, meta = pvlib.iotools.read_tmy3(path, map_variables=True)
    times = pd.DatetimeIndex([t.replace(year=year) for t in data.index - pd.Timedelta("30min")])
    loc = pvlib.location.Location(meta["latitude"], meta["longitude"], altitude=meta["altitude"])
    sp = loc.get_solarposition(times)
    df = pd.DataFrame({"apparent_zenith": sp.apparent_zenith.to_numpy(), "azimuth": sp.azimuth.to_numpy(),
                       "ghi": data.ghi.to_numpy(), "dni": data.dni.to_numpy(), "dhi": data.dhi.to_numpy()}, index=times)
    df = df[df.apparent_zenith < 90].sort_index()
    df["psza"] = psza(df.apparent_zenith, df.azimuth)
    return df


def pvgis_year(lat, lon, name, year=2023):
    """A typical-year for any site from PVGIS (EU JRC), fetched once and cached in data/pvgis_<name>.csv. The light
    belongs to 30 min after each stamp and the file's DNI was derived at the stamp, so the clock is shifted and DNI
    recomputed (docs/journal/CLOCK_AMENDMENT.md). Sun above horizon only; same columns as `clearsky_day`."""
    from pathlib import Path
    cache = Path(__file__).resolve().parents[2] / "data" / f"pvgis_{name}.csv"
    if cache.exists():
        data = pd.read_csv(cache, index_col=0, parse_dates=True)
    else:
        data = pvlib.iotools.get_pvgis_tmy(lat, lon, map_variables=True)[0][["ghi", "dni", "dhi"]]
        cache.parent.mkdir(exist_ok=True)
        data.to_csv(cache)
    times = pd.DatetimeIndex([t.replace(year=year) for t in data.index]) + pd.Timedelta("30min")   # 1990, non-leap
    loc = pvlib.location.Location(lat, lon)
    sp = loc.get_solarposition(times)
    data = data.set_axis(times)
    data["dni"] = pvlib.irradiance.dni(data.ghi, data.dhi, sp.apparent_zenith, dni_clear=loc.get_clearsky(times).dni,
                                       clearsky_tolerance=1.1).fillna(0.)
    df = pd.DataFrame({"apparent_zenith": sp.apparent_zenith.to_numpy(), "azimuth": sp.azimuth.to_numpy(),
                       "ghi": data.ghi.to_numpy(), "dni": data.dni.to_numpy(), "dhi": data.dhi.to_numpy()}, index=times)
    df = df[df.apparent_zenith < 90].sort_index()
    df["psza"] = psza(df.apparent_zenith, df.azimuth)
    return df
