"""Check a stone netCDF file the way WeatherGenerator's station reader (DataReaderSynop) opens it.

DataReaderSynop opens the file with xarray, takes every data variable as a channel, computes
mean/stdev of every channel as float64, takes the period from time[1] - time[0], and reads
latitude/longitude and the geoinfo channels per location.
"""

from __future__ import annotations

import numpy as np


def check(path, data_vars: list[str] | None = None) -> list[str]:
    """Return a list of problems (empty if the file is fine); print a short summary."""
    import xarray as xr

    problems = []
    with xr.open_dataset(path, engine="netcdf4") as ds:
        keys = list(ds.keys())
        for ch in keys:
            try:
                np.array(ds[ch], np.float64)
            except (TypeError, ValueError) as err:
                problems.append(f"data variable {ch!r} is not numeric ({err})")
        for name in ("latitude", "longitude"):
            if name not in ds:
                problems.append(f"{name} missing")
        if ds.sizes.get("time", 0) < 2:
            problems.append("fewer than 2 time steps")
        else:
            steps = np.diff(ds.time.values)
            if not np.all(steps == steps[0]):
                problems.append("time axis is not regular")
            print(f"time: {ds.time.values[0]} .. {ds.time.values[-1]}, {ds.sizes['time']} steps "
                  f"of {steps[0].astype('timedelta64[h]')}")
        print(f"locations: {ds.sizes.get('location', 0)}")
        if data_vars is None:
            data_vars = [k for k in keys if ds[k].dims == ("time", "location")]
        for name in data_vars:
            a = np.array(ds[name], np.float64)
            n = int(np.isfinite(a).sum())
            stations = int(np.isfinite(a).any(axis=0).sum())
            mean = np.nanmean(a) if n else float("nan")
            sd = np.nanstd(a) if n else float("nan")
            print(f"{name}: {n} values, {stations} stations, mean {mean:.3f}, sd {sd:.3f} "
                  f"{ds[name].attrs.get('units', '')}")
        geo = [k for k in keys if ds[k].dims == ("location",)]
        nan_geo = sum(int(np.isnan(np.array(ds[k], np.float64)).any()) for k in geo)
        print(f"per-location variables: {len(geo)} ({nan_geo} with a NaN somewhere)")
    for p in problems:
        print(f"PROBLEM: {p}")
    return problems
