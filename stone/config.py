"""Read and check the TOML configuration.

Layout (see config/ngcd_v2609_daily.toml for a full example):

    [period]                 default label days, inclusive (CLI --from/--to override)
    [input]                  defaults for every input: template, separator, columns, QC
    [geoinfo]                gridded file with the geoinfo fields
    [output]                 output folder
    [stations]               position rules and merging of duplicate stations
    [[file]]                 one netCDF file per entry
      [[file.variable]]      one output variable per entry, from one input variable
"""

from __future__ import annotations

import datetime as dt
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from stone.stations import StationRules

COLUMN_KEYS = ("id", "lat", "lon", "elev", "value")
OPTIONAL_COLUMN_KEYS = ("qc", "provider")


class ConfigError(ValueError):
    pass


@dataclass
class InputSpec:
    """How to read one input variable (e.g. NGCD TG files)."""

    var: str  # replaces {var} in the template
    template: str  # strftime template with {var}
    separator: str
    na_values: list[str]
    columns: dict[str, str]  # key (id, lat, lon, elev, value, qc, provider) -> column name
    qc_accept: list[str] | None  # accepted QC values (as text); None = no QC filter
    providers: list[str] | None  # accepted provider ids (as text); None = all
    day_shift: int  # label day = input file day + day_shift
    scale: float
    offset: float

    def path(self, file_day: dt.date) -> Path:
        return Path(file_day.strftime(self.template.replace("{var}", self.var)))


@dataclass
class VariableSpec:
    name: str
    input: InputSpec
    attrs: dict[str, str]


@dataclass
class FileSpec:
    name: str
    filename: str
    attrs: dict[str, str]
    variables: list[VariableSpec]


@dataclass
class GeoinfoSpec:
    file: Path
    variables: list[str] | None  # None = every (time, y, x) / (y, x) field except lat/lon
    latitude: str
    longitude: str
    sea_fraction: str | None  # variable used for the sea -> land move; None = off
    sea_threshold: float  # cell is "sea" if sea_fraction >= threshold
    land_search_cells: int  # search radius (cells) for the nearest land cell
    max_distance_km: float  # stations farther than this from any cell centre are outside
    elevation: str | None = None  # grid elevation field, for the report (station elev - field)


@dataclass
class Config:
    start: dt.date | None
    end: dt.date | None
    output_dir: Path
    stations: StationRules
    geoinfo: GeoinfoSpec
    files: list[FileSpec]
    source: Path | None = None
    global_attrs: dict[str, str] = field(default_factory=dict)


def _date(value, key: str) -> dt.date:
    if isinstance(value, dt.date) and not isinstance(value, dt.datetime):
        return value
    try:
        return dt.date.fromisoformat(str(value))
    except ValueError as err:
        raise ConfigError(f"{key}: not a date (YYYY-MM-DD): {value!r}") from err


def _str_list(value, key: str) -> list[str] | None:
    if value is None or value == "all":
        return None
    if not isinstance(value, list):
        raise ConfigError(f"{key}: expected a list or \"all\", got {value!r}")
    return [str(v) for v in value]


def _attrs(table: dict, skip: set[str]) -> dict[str, str]:
    return {k: str(v) for k, v in table.items() if k not in skip and not isinstance(v, (dict, list))}


_INPUT_KEYS = {
    "var", "template", "separator", "na_values", "columns", "qc_accept", "providers",
    "day_shift", "scale", "offset",
}


def _input_spec(defaults: dict, var_table: dict, where: str) -> InputSpec:
    merged = dict(defaults)
    for k in _INPUT_KEYS:
        if k in var_table:
            merged[k] = var_table[k]
    if "var" not in merged:
        raise ConfigError(f"{where}: 'var' (input variable, e.g. TG) is missing")
    if "template" not in merged:
        raise ConfigError(f"{where}: 'template' is missing (in [input] or in the variable)")
    columns = dict(merged.get("columns", {}))
    for key in COLUMN_KEYS:
        if key not in columns:
            raise ConfigError(f"{where}: columns.{key} is missing")
    unknown = set(columns) - set(COLUMN_KEYS) - set(OPTIONAL_COLUMN_KEYS)
    if unknown:
        raise ConfigError(f"{where}: unknown column keys {sorted(unknown)}")
    qc_accept = _str_list(merged.get("qc_accept"), f"{where}.qc_accept")
    if qc_accept is not None and "qc" not in columns:
        raise ConfigError(f"{where}: qc_accept is set but columns.qc is missing")
    providers = _str_list(merged.get("providers"), f"{where}.providers")
    if providers is not None and "provider" not in columns:
        raise ConfigError(f"{where}: providers is set but columns.provider is missing")
    return InputSpec(
        var=str(merged["var"]),
        template=str(merged["template"]),
        separator=str(merged.get("separator", ";")),
        na_values=[str(v) for v in merged.get("na_values", ["NA"])],
        columns={k: str(v) for k, v in columns.items()},
        qc_accept=qc_accept,
        providers=providers,
        day_shift=int(merged.get("day_shift", 0)),
        scale=float(merged.get("scale", 1.0)),
        offset=float(merged.get("offset", 0.0)),
    )


def load(path: str | Path) -> Config:
    path = Path(path)
    with open(path, "rb") as f:
        raw = tomllib.load(f)
    return parse(raw, source=path)


def parse(raw: dict, source: Path | None = None) -> Config:
    period = raw.get("period", {})
    start = _date(period["start"], "period.start") if "start" in period else None
    end = _date(period["end"], "period.end") if "end" in period else None

    defaults = raw.get("input", {})

    geo = raw.get("geoinfo")
    if geo is None or "file" not in geo:
        raise ConfigError("[geoinfo] file is missing")
    geoinfo = GeoinfoSpec(
        file=Path(geo["file"]),
        variables=_str_list(geo.get("variables", "all"), "geoinfo.variables"),
        latitude=str(geo.get("latitude", "latitude")),
        longitude=str(geo.get("longitude", "longitude")),
        sea_fraction=(str(geo["sea_fraction"]) if geo.get("sea_fraction") else None),
        sea_threshold=float(geo.get("sea_threshold", 1.0)),
        land_search_cells=int(geo.get("land_search_cells", 10)),
        max_distance_km=float(geo.get("max_distance_km", 5.0)),
        elevation=(str(geo["elevation"]) if geo.get("elevation") else None),
    )

    out = raw.get("output", {})
    if "dir" not in out:
        raise ConfigError("[output] dir is missing")

    files = []
    names = set()
    for i, ftab in enumerate(raw.get("file", [])):
        where = f"file[{i}]"
        if "name" not in ftab or "filename" not in ftab:
            raise ConfigError(f"{where}: 'name' and 'filename' are required")
        if ftab["name"] in names:
            raise ConfigError(f"{where}: duplicate file name {ftab['name']!r}")
        names.add(ftab["name"])
        variables = []
        vnames = set()
        for j, vtab in enumerate(ftab.get("variable", [])):
            vwhere = f"{where}.variable[{j}]"
            if "name" not in vtab:
                raise ConfigError(f"{vwhere}: 'name' is missing")
            if vtab["name"] in vnames:
                raise ConfigError(f"{vwhere}: duplicate variable {vtab['name']!r}")
            vnames.add(vtab["name"])
            variables.append(
                VariableSpec(
                    name=str(vtab["name"]),
                    input=_input_spec(defaults, vtab, vwhere),
                    attrs=_attrs(vtab, _INPUT_KEYS | {"name"}),
                )
            )
        if not variables:
            raise ConfigError(f"{where}: no [[file.variable]] entries")
        files.append(
            FileSpec(
                name=str(ftab["name"]),
                filename=str(ftab["filename"]),
                attrs=_attrs(ftab, {"name", "filename"}),
                variables=variables,
            )
        )
    if not files:
        raise ConfigError("no [[file]] entries")

    st = raw.get("stations", {})
    prio = st.get("priority", [])
    if not isinstance(prio, list):
        raise ConfigError("stations.priority: expected a list of id prefixes")

    def _opt(key):
        return float(st[key]) if st.get(key) is not None else None

    rules = StationRules(
        warning_km=float(st.get("position_warning_km", out.get("position_warning_km", 1.0))),
        drop_km=_opt("position_drop_km"),
        merge_km=_opt("merge_distance_km"),
        merge_elevation_m=_opt("merge_elevation_m"),
        priority=[str(p) for p in prio],
    )

    return Config(
        start=start,
        end=end,
        output_dir=Path(out["dir"]),
        stations=rules,
        geoinfo=geoinfo,
        files=files,
        source=source,
        global_attrs=_attrs(raw.get("global_attributes", {}), set()),
    )
