import csv
import datetime as dt

import numpy as np
import pytest
import xarray as xr

from stone.build import BuildError, build_file
from stone.check import check
from stone.cli import main
from tests.helpers import cell_latlon, make_config, make_geo, write_day

D0 = dt.date(2020, 1, 1)


def d(i):
    return D0 + dt.timedelta(days=i)


def line(sid, iy, ix, value, prid=1, dqc=0, elev=150, dlat=0.0):
    lat, lon = cell_latlon(iy, ix)
    return f"{sid};{lat + dlat:.5f};{lon:.5f};{elev};{value};{prid};{dqc}"


@pytest.fixture
def setup(tmp_path):
    root = tmp_path / "in"
    geo = make_geo(tmp_path / "geo.nc")
    # day 0
    write_day(root, "TG", d(0), [line("METSN1:0", 20, 30, 1.0), line("FMI2:fmi", 10, 40, -2.0, prid=2),
                                 line("METSN3:0", 25, 35, 9.0, prid=4)])  # prid 4 filtered
    write_day(root, "RR", d(0), [line("METSN1:0", 20, 30, 0.0), line("METSN3:0", 25, 35, 5.5, prid=4)])
    # day 1: no TG file; RR with a rejected value
    write_day(root, "RR", d(1), [line("METSN1:0", 20, 30, 3.2, dqc=1), line("FMI2:fmi", 10, 40, 1.1)])
    # day 2: station 1 moved 2 km (warning), sea station
    write_day(root, "TG", d(2), [line("METSN1:0", 20, 30, 2.0, dlat=0.02),
                                 line("SMHI4", 7, 5, 3.0, prid=2)])
    write_day(root, "RR", d(2), [])
    # day 3: nothing at all
    cfg = make_config(tmp_path, geo, root)
    return tmp_path, cfg


def test_build_end_to_end(setup):
    tmp_path, cfg = setup
    out = build_file(cfg, cfg.files[0], d(0), d(3), command="test")
    assert out == tmp_path / "out" / "obs_0606.nc"
    assert not list((tmp_path / "out").glob("*.part"))

    with xr.open_dataset(out) as ds:
        # what DataReaderSynop does: every data variable as float64, period from time[1]-time[0]
        for ch in ds.keys():
            np.array(ds[ch], np.float64)
        assert "station_id" not in list(ds.keys()) and "station_id" in ds.coords
        assert list(ds.station_id.values) == ["FMI2:fmi", "METSN1:0", "METSN3:0", "SMHI4"]
        assert list(ds.time.values) == [np.datetime64(f"2020-01-0{i}T00:00") for i in range(1, 5)]
        assert ds.time.values[1] - ds.time.values[0] == np.timedelta64(1, "D")
        t2m = ds.t2m.values
        tp = ds.tp.values
        assert t2m.dtype == np.float32 and t2m.shape == (4, 4)
        np.testing.assert_allclose(t2m[0], [271.15, 274.15, np.nan, np.nan], rtol=0, atol=1e-4)
        assert np.isnan(t2m[1]).all() and np.isnan(t2m[3]).all()
        np.testing.assert_allclose(t2m[2], [np.nan, 275.15, np.nan, 276.15], atol=1e-4)
        np.testing.assert_allclose(tp[0], [np.nan, 0.0, 5.5, np.nan])
        np.testing.assert_allclose(tp[1], [1.1, np.nan, np.nan, np.nan], atol=1e-6)
        assert ds.t2m.attrs["units"] == "K" and ds.t2m.attrs["cell_methods"] == "time: mean"
        assert ds.attrs["day_definition"] == "0606"
        # positions: most frequent (station 1: day-0 position, also seen on RR day 0)
        lat1, lon1 = cell_latlon(20, 30)
        assert ds.latitude.values[1] == pytest.approx(round(lat1, 5))
        assert ds.altitude.values[1] == 150.0
        # geoinfo per location
        for name in ("SFX.FRAC_SEA", "SFX.ZS", "SFX.ZS_STD_12500M", "FOREST"):
            assert ds[name].dims == ("location",) and ds[name].dtype == np.float32
        assert ds["SFX.ZS"].values[1] == 300.0
        assert ds["SFX.FRAC_SEA"].values[3] == pytest.approx(0.4)  # SMHI4 moved to land

    rows = list(csv.DictReader(open(tmp_path / "out" / "obs_0606_stations.csv")))
    by = {r["station_id"]: r for r in rows}
    assert by["METSN1:0"]["warnings"] == "position_shift_2.2km"
    assert (by["METSN1:0"]["n_t2m"], by["METSN1:0"]["n_tp"]) == ("2", "1")
    assert by["METSN1:0"]["altitude_minus_grid"] == "-150.0"
    assert by["SMHI4"]["moved_to_land"] == "1"
    assert by["METSN3:0"]["first"] == "2020-01-01"

    assert check(out) == []


def test_refuses_overwrite_and_no_data(setup):
    tmp_path, cfg = setup
    build_file(cfg, cfg.files[0], d(0), d(1))
    with pytest.raises(BuildError, match="exists"):
        build_file(cfg, cfg.files[0], d(0), d(1))
    build_file(cfg, cfg.files[0], d(0), d(1), overwrite=True)
    with pytest.raises(BuildError, match="no accepted values"):
        build_file(cfg, cfg.files[0], d(3), d(4), overwrite=True)


def test_day_shift(setup):
    tmp_path, cfg = setup
    cfg.files[0].variables[1].input.day_shift = 1  # RR file of day F -> label F + 1
    out = build_file(cfg, cfg.files[0], d(1), d(3))
    with xr.open_dataset(out) as ds:
        np.testing.assert_allclose(ds.tp.values[0], [np.nan, 0.0, 5.5, np.nan])


def test_cli(setup, capsys):
    tmp_path, cfg = setup
    toml = tmp_path / "c.toml"
    toml.write_text(f'''
[period]
start = 2020-01-01
end = 2020-01-03
[input]
template = "{tmp_path}/in/%Y/%m/%d/ngcd_case_{{var}}_%Y%m%d.txt"
columns = {{ id = "sourceId", lat = "lat", lon = "lon", elev = "elev", value = "value", qc = "dqc" }}
qc_accept = [0]
[geoinfo]
file = "{tmp_path}/geo.nc"
sea_fraction = "SFX.FRAC_SEA"
[output]
dir = "{tmp_path}/cli"
[[file]]
name = "a"
filename = "a_{{start}}_{{end}}.nc"
  [[file.variable]]
  name = "tp"
  var = "RR"
[[file]]
name = "b"
filename = "b.nc"
  [[file.variable]]
  name = "t2m"
  var = "TG"
''')
    assert main(["build", "--config", str(toml), "--only", "a"]) == 0
    assert (tmp_path / "cli" / "a_20200101_20200103.nc").exists()
    assert not (tmp_path / "cli" / "b.nc").exists()
    assert main(["check", str(tmp_path / "cli" / "a_20200101_20200103.nc")]) == 0
    assert main(["build", "--config", str(toml), "--only", "zz"]) == 2


def test_locate(setup, capsys):
    tmp_path, cfg = setup
    toml = tmp_path / "g.toml"
    toml.write_text(f'''
[geoinfo]
file = "{tmp_path}/geo.nc"
sea_fraction = "SFX.FRAC_SEA"
elevation = "SFX.ZS"
[output]
dir = "{tmp_path}"
[input]
template = "x"
columns = {{ id = "a", lat = "b", lon = "c", elev = "d", value = "e" }}
[[file]]
name = "a"
filename = "a.nc"
  [[file.variable]]
  name = "v"
  var = "V"
''')
    lat, lon = cell_latlon(20, 30)
    assert main(["locate", "--config", str(toml), f"{lat},{lon}", "70,25"]) == 0
    out = capsys.readouterr().out
    assert "projection check OK" in out
    assert "cell (y=20, x=30), 0.00 km" in out and "elevation 300 m" in out
    assert "outside_grid" in out


def test_merge_priority_and_far_positions(tmp_path):
    from stone.stations import StationRules

    root = tmp_path / "in"
    geo = make_geo(tmp_path / "geo.nc")
    # same site under three ids; ECA TX/TN-like split ids; one station with a far position
    write_day(root, "RR", d(0), [line("ECA9", 20, 30, 7.0), line("FMI5:fmi", 20, 30, 2.0),
                                 line("METSN5:0", 20, 30, 1.0), line("METSN8:0", 30, 50, 4.0)])
    write_day(root, "RR", d(1), [line("ECA9", 20, 30, 7.0), line("FMI5:fmi", 20, 30, 2.0),
                                 line("METSN8:0", 30, 50, 4.5)])
    write_day(root, "RR", d(2), [line("ECA9", 20, 30, 7.0), line("METSN8:0", 30, 50, 5.0)])
    write_day(root, "RR", d(3), [line("METSN8:0", 30, 50, 9.9, dlat=0.3)])  # ~33 km away
    write_day(root, "TG", d(0), [line("ECA10", 20, 30, 1.5)])
    cfg = make_config(tmp_path, geo, root)
    cfg.stations = StationRules(warning_km=1.0, drop_km=5.0, merge_km=1.0, merge_elevation_m=50.0,
                                priority=["METSN", "FMI", "SMHI", "ECA"])
    cfg.files[0].variables[0].input.providers = None
    out = build_file(cfg, cfg.files[0], d(0), d(3))
    with xr.open_dataset(out) as ds:
        assert list(ds.station_id.values) == ["METSN5:0", "METSN8:0"]
        np.testing.assert_allclose(ds.tp.values[:, 0], [1.0, 2.0, 7.0, np.nan])
        np.testing.assert_allclose(ds.tp.values[:, 1], [4.0, 4.5, 5.0, np.nan])
        np.testing.assert_allclose(ds.t2m.values[0], [274.65, np.nan], atol=1e-4)
    rows = list(csv.DictReader(open(tmp_path / "out" / "obs_0606_stations.csv")))
    assert rows[0]["members"] == "METSN5:0=1 FMI5:fmi=1 ECA10=1 ECA9=1"
    assert (rows[0]["first"], rows[0]["last"], rows[0]["n_tp"], rows[0]["n_t2m"]) == (
        "2020-01-01", "2020-01-03", "3", "1")
    assert rows[1]["warnings"] == "position_shift_33.4km dropped_1_values_far_position"
    assert (rows[1]["last"], rows[1]["n_tp"]) == ("2020-01-03", "3")
