"""PVGIS light must be as bright in clear mornings as in clear evenings (docs/journal/CLOCK_AMENDMENT.md)."""
import numpy as np
import pvlib
import pytest

from isefsim import solar


@pytest.mark.parametrize("name,lat,lon", [("phoenix", 33.45, -112.07), ("seattle", 47.61, -122.33)])
def test_morning_matches_evening(name, lat, lon):
    d = solar.pvgis_year(lat, lon, name)
    k = d.dni / pvlib.location.Location(lat, lon).get_clearsky(d.index, linke_turbidity=3).dni
    low = d.apparent_zenith.between(60, 82)
    am, pm = (k[low & side].quantile(.9) for side in (d.azimuth < 180, d.azimuth >= 180))
    assert abs(am / pm - 1) < .12
    closure = d.ghi - d.dhi - d.dni * np.cos(np.radians(d.apparent_zenith))
    assert closure.min() > -1 and closure.clip(lower=0).sum() < .005 * d.ghi.sum()
    assert np.isfinite(d).all().all() and (d.dni >= 0).all()
