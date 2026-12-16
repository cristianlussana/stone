"""Command line: python3 -m stone build | check."""

from __future__ import annotations

import argparse
import datetime as dt
import logging
import sys

from stone import __version__
from stone.config import ConfigError, load


def _date(text: str) -> dt.date:
    try:
        return dt.date.fromisoformat(text)
    except ValueError as err:
        raise argparse.ArgumentTypeError(f"not a date (YYYY-MM-DD): {text}") from err


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="stone", description="STation Observations to NetCDF Export")
    p.add_argument("--version", action="version", version=f"stone {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="build the netCDF files of a config")
    b.add_argument("--config", required=True)
    b.add_argument("--from", dest="start", type=_date, help="first label day (default: config)")
    b.add_argument("--to", dest="end", type=_date, help="last label day (default: config)")
    b.add_argument("--only", nargs="+", metavar="NAME", help="build only these [[file]] names")
    b.add_argument("--outdir", help="output folder (default: config [output] dir)")
    b.add_argument("--overwrite", action="store_true", help="replace existing output files")

    c = sub.add_parser("check", help="check files as WeatherGenerator's station reader opens them")
    c.add_argument("files", nargs="+")

    loc = sub.add_parser("locate", help="show the geoinfo cell chosen for given positions")
    loc.add_argument("--config", required=True)
    loc.add_argument("points", nargs="+", metavar="LAT,LON")

    args = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        stream=sys.stdout)

    if args.cmd == "check":
        from stone.check import check

        bad = 0
        for f in args.files:
            print(f"== {f}")
            bad += len(check(f))
        return 1 if bad else 0

    if args.cmd == "locate":
        return _locate(args)

    from stone.build import BuildError, build_file

    try:
        cfg = load(args.config)
    except (ConfigError, OSError) as err:
        print(f"config error: {err}", file=sys.stderr)
        return 2
    start = args.start or cfg.start
    end = args.end or cfg.end
    if start is None or end is None:
        print("period missing: give --from/--to or [period] start/end", file=sys.stderr)
        return 2
    files = cfg.files
    if args.only:
        unknown = set(args.only) - {f.name for f in files}
        if unknown:
            print(f"unknown file names: {sorted(unknown)}", file=sys.stderr)
            return 2
        files = [f for f in files if f.name in args.only]
    command = "python3 -m stone " + " ".join(argv if argv is not None else sys.argv[1:])
    try:
        for fspec in files:
            build_file(cfg, fspec, start, end, args.outdir, args.overwrite, command)
    except BuildError as err:
        logging.error("%s", err)
        return 1
    return 0


def _locate(args) -> int:
    from stone.geoinfo import GeoGrid, GeoinfoError

    try:
        cfg = load(args.config)
        grid = GeoGrid(cfg.geoinfo)
    except (ConfigError, GeoinfoError, OSError) as err:
        print(f"error: {err}", file=sys.stderr)
        return 2
    print(f"{cfg.geoinfo.file}: {grid.ny} x {grid.nx} cells, {len(grid.names)} geoinfo fields, "
          "projection check OK")
    for text in args.points:
        try:
            lat, lon = (float(v) for v in text.split(","))
        except ValueError:
            print(f"bad point {text!r} (LAT,LON)", file=sys.stderr)
            return 2
        m = grid.match(lat, lon)
        line = f"{lat},{lon}: cell (y={m.iy}, x={m.ix}), {m.distance_km:.2f} km"
        if m.iy >= 0:
            line += (f", cell centre {grid.lat[m.iy, m.ix]:.4f},{grid.lon[m.iy, m.ix]:.4f}"
                     f", elevation {grid.elevation_at(m):.0f} m")
        if m.moved_to_land:
            line += ", moved sea -> land"
        if m.warnings:
            line += ", " + " ".join(m.warnings)
        print(line)
    return 0
