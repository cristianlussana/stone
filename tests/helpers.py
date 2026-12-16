"""Synthetic inputs: a small NORA3-like Lambert grid and NGCD-like daily text files."""

from __future__ import annotations

import datetime as dt
from pathlib import Path

import netCDF4
import numpy as np

from stone.config import parse
from stone.geoinfo import LambertConformal

NORA3_PROJ = dict(
    grid_mapping_name="lambert_conformal_conic",
    standard_parallel=[66.3, 66.3],
    longitude_of_central_meridian=-42.0,
    latitude_of_projection_origin=66.3,
    earth_radius=6371000.0,
)
DX = 2500.0
NY, NX = 40, 60
CENTRE = (60.0, 10.0)
SEA_COLUMNS = 10  # the first 10 columns (west) are sea


def grid_xy():
    proj = LambertConformal.from_attrs(NORA3_PROJ)
    xc, yc = proj.forward(*CENTRE)
    x = float(xc) + (np.arange(NX) - NX // 2) * DX
    y = float(yc) + (np.arange(NY) - NY // 2) * DX
    return proj, x, y


def cell_latlon(iy: int, ix: int) -> tuple[float, float]:
    proj, x, y = grid_xy()
    lat, lon = proj.inverse(x[ix], y[iy])
    return float(lat), float(lon)


def make_geo(path: Path) -> Path:
    proj, x, y = grid_xy()
    xx, yy = np.meshgrid(x, y)
    lat, lon = proj.inverse(xx, yy)
    with netCDF4.Dataset(path, "w") as nc:
        nc.createDimension("time", 1)
        nc.createDimension("y", NY)
        nc.createDimension("x", NX)
        v = nc.createVariable("x", "f8", ("x",))
        v[:] = x
        v = nc.createVariable("y", "f8", ("y",))
        v[:] = y
        v = nc.createVariable("time", "i8", ("time",))
        v.units = "days since 2025-12-15 00:00:00"
        v[:] = [0]
        p = nc.createVariable("projection_lambert", "f8", ("time",), fill_value=np.nan)
        for k, val in NORA3_PROJ.items():
            p.setncattr(k, val)
        for name, data in (("latitude", lat), ("longitude", lon)):
            v = nc.createVariable(name, "f8", ("time", "y", "x"), fill_value=np.nan)
            v.grid_mapping = "projection_lambert"
            v[0] = data
        sea = np.zeros((NY, NX))
        sea[:, :SEA_COLUMNS] = 1.0
        sea[:, SEA_COLUMNS] = 0.4
        v = nc.createVariable("SFX.FRAC_SEA", "f4", ("time", "y", "x"), fill_value=np.float32(np.nan))
        v.units = "1"
        v.long_name = "Sea fraction"
        v[0] = sea
        v = nc.createVariable("SFX.ZS", "f4", ("time", "y", "x"), fill_value=np.float32(np.nan))
        v.units = "m"
        v[0] = 100.0 + np.arange(NY)[:, None] * 10.0 + np.zeros((NY, NX))
        v = nc.createVariable("SFX.ZS_STD_12500M", "f8", ("time", "y", "x"), fill_value=np.nan)
        v.units = "m"
        v[0] = np.arange(NX)[None, :] + np.zeros((NY, NX))
        v = nc.createVariable("FOREST", "f4", ("time", "y", "x"), fill_value=np.float32(np.nan))
        v[0] = 0.5
    return path


HEADER = "sourceId;lat;lon;elev;value;prid;dqc"


def write_day(root: Path, var: str, day: dt.date, lines: list[str], header: str = HEADER) -> Path:
    d = root / f"{day:%Y}" / f"{day:%m}" / f"{day:%d}"
    d.mkdir(parents=True, exist_ok=True)
    p = d / f"ngcd_case_{var}_{day:%Y%m%d}.txt"
    p.write_text(header + "\n" + "\n".join(lines) + "\n")
    return p


def make_config(tmp: Path, geo: Path, root: Path, **over):
    raw = {
        "period": {"start": "2020-01-01", "end": "2020-01-04"},
        "input": {
            "template": str(root) + "/%Y/%m/%d/ngcd_case_{var}_%Y%m%d.txt",
            "separator": ";",
            "na_values": ["NA"],
            "columns": {"id": "sourceId", "lat": "lat", "lon": "lon", "elev": "elev",
                        "value": "value", "qc": "dqc", "provider": "prid"},
            "qc_accept": [0],
            "providers": "all",
        },
        "geoinfo": {"file": str(geo), "variables": "all", "sea_fraction": "SFX.FRAC_SEA",
                    "sea_threshold": 1.0, "land_search_cells": 10, "max_distance_km": 5.0,
                    "elevation": "SFX.ZS"},
        "output": {"dir": str(tmp / "out"), "position_warning_km": 1.0},
        "file": [
            {"name": "0606", "filename": "obs_0606.nc", "day_definition": "0606",
             "variable": [
                 {"name": "t2m", "var": "TG", "providers": [1, 2], "offset": 273.15,
                  "units": "K", "cell_methods": "time: mean"},
                 {"name": "tp", "var": "RR", "units": "kg m-2"},
             ]},
        ],
    }
    for k, v in over.items():
        raw[k] = v
    return parse(raw)
