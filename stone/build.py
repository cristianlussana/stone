"""Build one netCDF file (time × location) from daily station text files.

Pass 1 reads every input file of the period and builds the station table (stations with at
least one accepted value). Pass 2 reads them again, year by year, and writes the values.
The file is written as <name>.part and renamed at the end.
"""

from __future__ import annotations

import csv
import datetime as dt
import logging
import math
import os
import sys
from collections import Counter
from pathlib import Path

import netCDF4
import numpy as np

import stone
from stone.config import Config, FileSpec
from stone.geoinfo import CellMatch, GeoGrid
from stone.reader import read_file
from stone.stations import Location, StationTable

_log = logging.getLogger(__name__)

EPOCH = dt.datetime(1970, 1, 1)
TIME_UNITS = "seconds since 1970-01-01 00:00:00"
MAX_MISSING_LISTED = 20


class BuildError(RuntimeError):
    pass


def days_between(start: dt.date, end: dt.date) -> list[dt.date]:
    if end < start:
        raise BuildError(f"end {end} is before start {start}")
    return [start + dt.timedelta(days=i) for i in range((end - start).days + 1)]


def output_name(fspec: FileSpec, start: dt.date, end: dt.date) -> str:
    return fspec.filename.format(start=start.strftime("%Y%m%d"), end=end.strftime("%Y%m%d"))


def build_file(
    cfg: Config,
    fspec: FileSpec,
    start: dt.date,
    end: dt.date,
    output_dir: Path | None = None,
    overwrite: bool = False,
    command: str | None = None,
) -> Path:
    outdir = Path(output_dir or cfg.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    final = outdir / output_name(fspec, start, end)
    if final.exists() and not overwrite:
        raise BuildError(f"{final} exists (use --overwrite)")
    report = final.with_name(final.stem + "_stations.csv")
    days = days_between(start, end)
    _log.info("[%s] %s: %s .. %s (%d days), variables %s", fspec.name, final.name, start, end,
              len(days), [v.name for v in fspec.variables])

    # ---- pass 1: station table
    table = StationTable()
    counts = {v.name: Counter() for v in fspec.variables}
    missing = {v.name: [] for v in fspec.variables}
    year = None
    for day in days:
        if day.year != year:
            year = day.year
            _log.info("[%s] pass 1: %d", fspec.name, year)
        for var in fspec.variables:
            path = var.input.path(day - dt.timedelta(days=var.input.day_shift))
            if not path.exists():
                missing[var.name].append(str(path))
                continue
            counts[var.name]["files"] += 1
            for rec in read_file(path, var.input, counts[var.name]):
                table.add(rec.id, (rec.lat, rec.lon, rec.elev), day, var.name)
    for var in fspec.variables:
        c = counts[var.name]
        _log.info(
            "[%s] %s (%s): files %d, missing %d, lines %d, accepted %d, NA %d, qc rejected %d, "
            "provider rejected %d, bad %d, duplicates %d",
            fspec.name, var.name, var.input.var, c["files"], len(missing[var.name]), c["lines"],
            c["accepted"], c["na"], c["qc_rejected"], c["provider_rejected"], c["bad_lines"],
            c["duplicates"],
        )
        for p in missing[var.name][:MAX_MISSING_LISTED]:
            _log.warning("[%s] missing input: %s", fspec.name, p)
        if len(missing[var.name]) > MAX_MISSING_LISTED:
            _log.warning("[%s] ... %d more missing %s files", fspec.name,
                         len(missing[var.name]) - MAX_MISSING_LISTED, var.input.var)
    if not table.stations:
        raise BuildError(f"[{fspec.name}] no accepted values in {start} .. {end}")
    locations = table.locations(cfg.position_warning_km)
    index = {loc.id: loc.index for loc in locations}
    n_shift = sum(1 for loc in locations if loc.warnings)
    _log.info("[%s] %d stations (%d moved more than %.1f km)", fspec.name, len(locations),
              n_shift, cfg.position_warning_km)

    # ---- geoinfo
    grid = GeoGrid(cfg.geoinfo)
    matches = [grid.match(loc.lat, loc.lon) for loc in locations]
    geo = grid.values(matches)
    n_out = sum(1 for m in matches if m.iy < 0)
    n_land = sum(1 for m in matches if m.moved_to_land)
    _log.info("[%s] geoinfo: %d fields, %d stations outside the grid, %d moved sea -> land",
              fspec.name, len(geo), n_out, n_land)

    # ---- pass 2: write
    part = final.with_name(final.name + ".part")
    if part.exists():
        part.unlink()
    nc = _create(part, cfg, fspec, locations, grid, geo, len(days), start, end, command)
    try:
        written = Counter()
        years = sorted({d.year for d in days})
        i0 = 0
        for y in years:
            ydays = [d for d in days if d.year == y]
            _log.info("[%s] pass 2: %d", fspec.name, y)
            for var in fspec.variables:
                arr = np.full((len(ydays), len(locations)), np.nan, dtype=np.float32)
                for k, day in enumerate(ydays):
                    path = var.input.path(day - dt.timedelta(days=var.input.day_shift))
                    if not path.exists():
                        continue
                    for rec in read_file(path, var.input):
                        arr[k, index[rec.id]] = rec.value
                nc.variables[var.name][i0:i0 + len(ydays), :] = arr
                written[var.name] += int(np.isfinite(arr).sum())
            i0 += len(ydays)
        nc.close()
    except BaseException:
        nc.close()
        part.unlink(missing_ok=True)
        raise
    for var in fspec.variables:
        if written[var.name] != counts[var.name]["accepted"]:
            raise BuildError(
                f"[{fspec.name}] {var.name}: {written[var.name]} values written in pass 2, "
                f"{counts[var.name]['accepted']} accepted in pass 1 (input changed?)"
            )
    os.replace(part, final)
    _write_report(report, fspec, locations, matches, grid)
    _log.info("[%s] written %s and %s", fspec.name, final, report.name)
    return final


def _create(path, cfg, fspec, locations, grid, geo, ndays, start, end, command):
    nloc = len(locations)
    nc = netCDF4.Dataset(path, "w", format="NETCDF4")
    nc.createDimension("time", None)
    nc.createDimension("location", nloc)

    t = nc.createVariable("time", "f8", ("time",), chunksizes=(min(ndays, 4096),))
    t.units = TIME_UNITS
    t.calendar = "standard"
    t.standard_name = "time"
    t.axis = "T"
    t.long_name = "label day D, stamped at D 00:00 UTC"
    t[:] = [
        (dt.datetime(d.year, d.month, d.day) - EPOCH).total_seconds()
        for d in days_between(start, end)
    ]

    v = nc.createVariable("location", "i4", ("location",))
    v.long_name = "location index"
    v[:] = np.arange(nloc, dtype=np.int32)

    v = nc.createVariable("station_id", str, ("location",))
    v.long_name = "station identifier in the input files"
    v.cf_role = "timeseries_id"
    for i, loc in enumerate(locations):
        v[i] = loc.id

    for name, vals, units, std in (
        ("latitude", [loc.lat for loc in locations], "degrees_north", "latitude"),
        ("longitude", [loc.lon for loc in locations], "degrees_east", "longitude"),
    ):
        v = nc.createVariable(name, "f8", ("location",), fill_value=np.nan)
        v.units = units
        v.standard_name = std
        v[:] = np.array(vals, dtype=np.float64)
    v = nc.createVariable("altitude", "f4", ("location",), fill_value=np.float32(np.nan))
    v.units = "m"
    v.standard_name = "surface_altitude"
    v.long_name = "station elevation (from the input files)"
    v[:] = np.array([loc.elev for loc in locations], dtype=np.float32)

    for name, vals in geo.items():
        v = nc.createVariable(name, "f4", ("location",), fill_value=np.float32(np.nan))
        if grid.units.get(name):
            v.units = grid.units[name]
        if grid.long_names.get(name):
            v.long_name = grid.long_names[name]
        v.comment = f"value of the nearest grid cell of {cfg.geoinfo.file.name}"
        v[:] = vals

    tchunk = min(ndays, 365)
    for var in fspec.variables:
        v = nc.createVariable(
            var.name, "f4", ("time", "location"), fill_value=np.float32(np.nan),
            zlib=True, complevel=4, chunksizes=(tchunk, nloc),
        )
        v.set_var_chunk_cache(size=1024 * 1024, nelems=1)
        for k, val in var.attrs.items():
            v.setncattr(k, val)
        v.coordinates = "station_id"
        v.source = (
            f"{var.input.template.replace('{var}', var.input.var)}; "
            f"qc_accept={var.input.qc_accept}; providers={var.input.providers}; "
            f"day_shift={var.input.day_shift}; value*{var.input.scale}+{var.input.offset}"
        )

    attrs = {
        "Conventions": "CF-1.8",
        "featureType": "timeSeries",
        "title": f"Daily station observations, {fspec.name}",
    }
    attrs.update(cfg.global_attrs)
    attrs.update(fspec.attrs)
    attrs.update({
        "period": f"{start} .. {end} (label days)",
        "geoinfo_source": str(cfg.geoinfo.file),
        "stone_version": stone.__version__,
        "config": str(cfg.source) if cfg.source else "",
        "history": f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ}: "
                   f"{command or ' '.join(sys.argv)}",
    })
    for k, val in attrs.items():
        nc.setncattr(k, val)
    return nc


def _write_report(path: Path, fspec: FileSpec, locations: list[Location],
                  matches: list[CellMatch], grid: GeoGrid) -> None:
    names = [v.name for v in fspec.variables]
    tmp = path.with_name(path.name + ".part")
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ["location", "station_id", "latitude", "longitude", "altitude", "first", "last"]
            + [f"n_{n}" for n in names]
            + ["n_positions", "max_shift_km", "grid_iy", "grid_ix", "grid_distance_km",
               "moved_to_land", "altitude_minus_grid", "warnings"]
        )
        for loc, m in zip(locations, matches):
            zgrid = grid.elevation_at(m)
            dz = loc.elev - zgrid if math.isfinite(loc.elev) and math.isfinite(zgrid) else math.nan
            w.writerow(
                [loc.index, loc.id, loc.lat, loc.lon, _fmt(loc.elev), loc.first, loc.last]
                + [loc.counts.get(n, 0) for n in names]
                + [loc.n_positions, f"{loc.max_shift_km:.3f}", m.iy, m.ix,
                   _fmt(m.distance_km, 3), int(m.moved_to_land), _fmt(dz, 1),
                   " ".join(loc.warnings + m.warnings)]
            )
    os.replace(tmp, path)


def _fmt(x: float, nd: int | None = None) -> str:
    if x is None or not math.isfinite(x):
        return ""
    return f"{x:.{nd}f}" if nd is not None else f"{x:g}"
