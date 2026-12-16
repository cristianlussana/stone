import math

import netCDF4
import numpy as np
import pytest

from stone.config import GeoinfoSpec
from stone.geoinfo import GeoGrid, GeoinfoError, LambertConformal
from tests.helpers import NORA3_PROJ, NX, NY, SEA_COLUMNS, cell_latlon, make_geo


def spec(path, **over):
    s = GeoinfoSpec(file=path, variables=None, latitude="latitude", longitude="longitude",
                    sea_fraction="SFX.FRAC_SEA", sea_threshold=1.0, land_search_cells=10,
                    max_distance_km=5.0, elevation="SFX.ZS")
    for k, v in over.items():
        setattr(s, k, v)
    return s


def test_projection_round_trip():
    p = LambertConformal.from_attrs(NORA3_PROJ)
    lat = np.array([55.0, 60.0, 71.0, 66.3])
    lon = np.array([5.0, 10.0, 30.0, -42.0])
    x, y = p.forward(lat, lon)
    lat2, lon2 = p.inverse(x, y)
    np.testing.assert_allclose(lat2, lat, atol=1e-9)
    np.testing.assert_allclose(lon2, lon, atol=1e-9)
    assert abs(x[3]) < 1e-6 and abs(y[3]) < 1e-6  # origin


def test_two_standard_parallels_round_trip():
    p = LambertConformal(lat1=33.0, lat2=45.0, lat0=39.0, lon0=-96.0, radius=6371000.0,
                         false_easting=1000.0, false_northing=-500.0)
    x, y = p.forward(40.0, -90.0)
    lat, lon = p.inverse(x, y)
    assert lat == pytest.approx(40.0, abs=1e-9) and lon == pytest.approx(-90.0, abs=1e-9)


def test_fields_and_nearest_cell(tmp_path):
    g = GeoGrid(spec(make_geo(tmp_path / "geo.nc")))
    assert g.names == ["SFX.FRAC_SEA", "SFX.ZS", "SFX.ZS_STD_12500M", "FOREST"]
    lat, lon = cell_latlon(20, 30)
    m = g.match(lat + 0.004, lon + 0.004)  # ~0.5 km off the centre
    assert (m.iy, m.ix, m.moved_to_land) == (20, 30, False)
    assert m.distance_km < 1.0
    vals = g.values([m])
    assert vals["SFX.ZS"][0] == 300.0
    assert vals["SFX.ZS_STD_12500M"].dtype == np.float32 and vals["SFX.ZS_STD_12500M"][0] == 30
    assert g.elevation_at(m) == 300.0


def test_sea_cell_moves_to_land(tmp_path):
    g = GeoGrid(spec(make_geo(tmp_path / "geo.nc")))
    lat, lon = cell_latlon(5, SEA_COLUMNS - 2)  # sea cell, land 2 columns east (FRAC_SEA 0.4)
    m = g.match(lat, lon)
    assert m.moved_to_land and (m.iy, m.ix) == (5, SEA_COLUMNS)
    assert 4.5 < m.distance_km < 5.5
    g2 = GeoGrid(spec(tmp_path / "geo.nc", sea_fraction=None))
    m2 = g2.match(lat, lon)
    assert not m2.moved_to_land and (m2.iy, m2.ix) == (5, SEA_COLUMNS - 2)


def test_no_land_near(tmp_path):
    g = GeoGrid(spec(make_geo(tmp_path / "geo.nc"), land_search_cells=2))
    lat, lon = cell_latlon(5, 1)
    m = g.match(lat, lon)
    assert (m.iy, m.ix) == (5, 1) and m.warnings == ["sea_cell_no_land_near"]


def test_outside(tmp_path):
    g = GeoGrid(spec(make_geo(tmp_path / "geo.nc")))
    m = g.match(70.0, 25.0)
    assert m.iy == -1 and m.warnings == ["outside_grid"]
    lat, lon = cell_latlon(0, NX - 1)
    m = g.match(lat - 0.05, lon)  # ~5.6 km south of the last row: within 2 cells, > 5 km
    assert m.iy == -1 and m.warnings[0].startswith("outside_grid_")
    vals = g.values([m])
    assert math.isnan(vals["FOREST"][0])
    assert NY > 0


def test_variable_list_and_errors(tmp_path):
    path = make_geo(tmp_path / "geo.nc")
    g = GeoGrid(spec(path, variables=["SFX.ZS"]))
    assert g.names == ["SFX.ZS"]
    with pytest.raises(GeoinfoError):
        GeoGrid(spec(path, variables=["NOPE"]))
    with netCDF4.Dataset(path, "a") as nc:
        nc.variables["projection_lambert"].longitude_of_central_meridian = -40.0
    with pytest.raises(GeoinfoError, match="projection check failed"):
        GeoGrid(spec(path))
