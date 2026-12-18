# stone — STation Observations to NetCDF Export

`stone` turns daily station files (text, one file per variable and day) into netCDF files
(time × location) for training the [WeatherGenerator](https://github.com/ecmwf/WeatherGenerator)
with its station reader (`type: station`, `DataReaderSynop`). Each station gets a fixed
position and geoinfo values from a gridded file (nearest cell).

Everything about the input and the output is in a TOML config, so the same code reads
CASE v2 / NGCD files today and other layouts (CASE v3, …) later.

## Quick start (PPI, user klinogrid)

```bash
source ~/etc/profile_anemoi.sh          # Python 3.13 venv with numpy, netCDF4, xarray, pytest
cd ~/projects/stone
python3 -m pytest -q                    # tests (temporary files on Lustre, see tests/conftest.py)

# check the geoinfo grid and a few positions (Blindern, Kautokeino)
python3 -m stone locate --config config/ngcd_v2609_daily.toml 59.9423,10.72 69.0128,23.0412

# build both files for the label days 2015-12-31 .. 2023-01-02
python3 -m stone build --config config/ngcd_v2609_daily.toml --from 2015-12-31 --to 2023-01-02

# check them the way WeatherGenerator opens them
python3 -m stone check /lustre/storeB/project/metkl/klinogrid/wg_daily_observations/metno_ngcd_daily_*_v1.nc
```

Long builds (the whole period: ~25 min per file) go to SGE, one array task per file:

```bash
cd ~/projects/stone
qsub -t 1-2 sge/build.sh 1961-01-01 2026-07-31      # 0606 and 1818
qsub -t 1   sge/build.sh 1961-01-01 2026-07-31      # 0606 only
grep "exit code" /lustre/storeB/project/metkl/klinogrid/wg_daily_observations/logs/build_*.log
```

No installation step: `python3 -m stone` runs from the repo folder. stone needs Python ≥ 3.11
(`tomllib`), numpy and netCDF4; `check` and the tests also need xarray and pytest. The anemoi
venv (`~/venvs/anemoi`) has all of them, and stone installs nothing into it.

Commands:

| command | what it does |
|---|---|
| `build --config C [--from D] [--to D] [--only NAME …] [--outdir DIR] [--overwrite]` | build the `[[file]]` entries of the config (period from the config unless given) |
| `check FILE …` | open each file with xarray as `DataReaderSynop` does; print time axis, station and value counts, mean/sd; exit 1 on problems |
| `locate --config C LAT,LON …` | load the geoinfo grid (with its projection check) and show the cell chosen for each position |

## What `build` does

For each `[[file]]` of the config and each label day D in the period:

1. **Read** every input file once (`template` with `{var}` and the date of D − `day_shift`).
   A line is accepted if its value is not NA, its QC value is in `qc_accept` and its provider
   is in `providers`. Only the first line of a station id in a file is kept. Missing files are
   logged (the day stays empty). Accepted values are kept in memory as compact arrays
   (12 bytes per value: about 0.5 GB for 40 million values).
2. **Positions** (`[stations]`): each station id gets one main position, the (lat, lon, elev)
   written on most days (ties: the latest). Another position more than `position_warning_km`
   away is reported; more than `position_drop_km` away, its values are dropped (a station
   number reused for another site, or a coordinate error).
3. **Duplicates** (`[stations]`): station ids whose main positions are within
   `merge_distance_km` and `merge_elevation_m` of each other are one location (also chains of
   such pairs). The ids are ordered by `priority` (id prefixes, here METSN > FMI > SMHI > ECA;
   other prefixes last, then by id). The first id gives the location's id and position; on
   each day the value comes from the highest-priority id that has one, so lower-priority ids
   fill the days the others lack. This also joins the ECA&D source ids of one station (ECA&D
   gives TX and TN of the same station different ids).
4. **Geoinfo**: nearest cell of the geoinfo grid. The station is projected with the grid's own
   Lambert conformal parameters (checked against the file's latitude/longitude at five cells;
   the build stops if the check fails), then the nearest cell by great-circle distance is
   searched around it. If that cell is all sea (`sea_fraction` ≥ `sea_threshold`), the nearest
   cell with less sea within `land_search_cells` is used; with none that close, the sea cell is
   kept (lighthouses and skerries far from the coast). Stations farther than `max_distance_km`
   from every cell are outside: NaN geoinfo (WeatherGenerator drops them). No interpolation.
5. **Write** the values year by year (`value * scale + offset`).
6. The file is written as `<name>.part` and renamed when complete; the stations report
   `<name>_stations.csv` is written next to it.

## Output

`metno_ngcd_daily_0606_v1.nc` (and `…_1818_v1.nc`):

```
dimensions: time = UNLIMITED (one per label day), location = number of stations
time(time)                double  seconds since 1970-01-01, day D stamped D 00:00 UTC
location(location)        int     0 … n−1
station_id(location)      string  id in the input files (e.g. METSN18700:0, FMI100907:fmi)
latitude, longitude       double  (location)
altitude                  float   (location)  station elevation from the input files
SFX.*, FOREST, subgrid_*  float   (location)  geoinfo, nearest NORA3 cell
t2m, tp (0606)            float   (time, location)  _FillValue NaN, zlib
mx2t, mn2t (1818)         float   (time, location)
```

- Every day of the period is a time step (also days without values), so the time axis is regular.
- `station_id` is a coordinate (listed in the data variables' `coordinates` attribute): the
  reader takes every *data* variable as a channel and a text variable would break its mean/sd.
- Missing values are NaN (`_FillValue = NaN`), whether or not the reader masks fill values.
- Variable attributes: `units`, `standard_name`, `long_name`, `cell_methods`, `comment` (the
  period), and `source` (template, QC and provider filters, shift, conversion).

`metno_ngcd_daily_0606_v1_stations.csv`: one row per location: id, position, altitude, first
and last day with a value, number of values per variable, number of different positions,
largest position shift, chosen cell, distance to it, `moved_to_land`, altitude minus `SFX.ZS`
of the cell, `members` (the merged ids, highest priority first, each with the number of values
it gave, e.g. `METSN249800:0=1520 SMHI99280=980 ECA138960=0`), warnings
(`position_shift_…km`, `dropped_…_values_far_position`, `outside_grid…`,
`sea_cell_no_land_near`; a warning of a merged lower-priority id starts with that id).

## The NGCD config (`config/ngcd_v2609_daily.toml`)

Input: NGCD station files (TITAN quality control, all providers merged and deduplicated),
`/lustre/storeB/project/metkl/senorge2/case/case_real_v2/case_20260812/ngcd_v2609/%Y/%m/%d/ngcd_case_{RR,TG,TN,TX}_%Y%m%d.txt`,
header `sourceId;lat;lon;elev;value;prid;dqc`. Only `dqc = 0`.

| file | NORA3 day definition | variables (NORA3 Zarr names) | NGCD input |
|---|---|---|---|
| `metno_ngcd_daily_0606_v1.nc` | D−1 06 → D 06 UTC, label D | `t2m` (K), `tp` (kg m-2) | TG and RR, all prids |
| `metno_ngcd_daily_1818_v1.nc` | D−1 18 → D 18 UTC, label D | `mx2t`, `mn2t` (K) | TX, TN, all prids |

Temperatures are converted from °C to K (`offset = 273.15`). Only `dqc = 0` filters the values;
every provider (prid) is used. NGCD TG of day D is the 06→06 mean where one exists (prids 1, 2,
11, 21: Frost TAMRR and the TAMRR_06to06 means, ~30 % of the values over 1961–2026) and otherwise
the calendar-day mean of D−1 (prids 4, 5, 12, 13, 22, 31–34: Frost/FMI TAM, TAM_00to00, ECA&D TG),
NGCD's own approximation of the 06→06 day (6 h shift). The `t2m` comment says so.

Geoinfo: `/lustre/storeB/project/nwp/weathergen/geoinfos/NORA3_forcings_with_topo_descriptors.nc`,
all (time, y, x) fields except latitude/longitude; sea → land within 3 cells.

Stations: positions more than 1 km from the main one reported, more than 5 km dropped;
duplicates within 1 km and 50 m merged with priority METSN > FMI > SMHI > ECA (the same site
can come as METSN from Frost, as FMI/SMHI from the national services, and as ECA&D).

Output: `/lustre/storeB/project/metkl/klinogrid/wg_daily_observations`.

## Config reference

```toml
[period]                # label days, inclusive (--from/--to override)
start = 2015-12-31
end = 2023-01-02

[input]                 # defaults for every [[file.variable]] (each key can be overridden there)
template = ".../%Y/%m/%d/ngcd_case_{var}_%Y%m%d.txt"
separator = ";"
na_values = ["NA"]
columns = { id = "sourceId", lat = "lat", lon = "lon", elev = "elev", value = "value",
            qc = "dqc", provider = "prid" }   # qc and provider are optional
qc_accept = [0]         # omit = no QC filter
providers = "all"       # or a list of provider ids
day_shift = 0           # label day = file day + day_shift
scale = 1.0             # value * scale + offset
offset = 0.0

[geoinfo]
file = ".../NORA3_forcings_with_topo_descriptors.nc"
variables = "all"       # or a list of names
latitude = "latitude"   # 2-D, with a grid_mapping attribute (lambert_conformal_conic)
longitude = "longitude"
sea_fraction = "SFX.FRAC_SEA"   # omit to switch the sea -> land move off
sea_threshold = 1.0
land_search_cells = 3   # ~9 km on the NORA3 grid
max_distance_km = 5.0
elevation = "SFX.ZS"    # report only

[output]
dir = "..."

[stations]              # every key optional
position_warning_km = 1.0
position_drop_km = 5.0  # omit: keep values at every position
merge_distance_km = 1.0 # omit: no merging
merge_elevation_m = 50.0
priority = ["METSN", "FMI", "SMHI", "ECA"]

[global_attributes]     # copied into every file
source = "..."

[[file]]
name = "0606"           # for --only
filename = "metno_ngcd_daily_0606_v1.nc"   # may contain {start} and {end} (YYYYMMDD)
day_definition = "..."  # any other key: a global attribute of this file
  [[file.variable]]
  name = "t2m"          # netCDF variable name
  var = "TG"            # {var} in the template
  providers = [1, 2, 11, 21]
  offset = 273.15
  units = "K"           # any other key: a variable attribute
  cell_methods = "time: mean"
```

## WeatherGenerator

Stream type `station` (`DataReaderSynop`). Keys read by the reader, for example the 0606 file
as a target next to the NORA3 0606 stream:

```yaml
stations_0606:
  type: station
  filenames: [/lustre/storeB/project/metkl/klinogrid/wg_daily_observations/metno_ngcd_daily_0606_v1.nc]
  source: []                      # or [t2m, tp] if the stations are also an input
  target: [t2m, tp]
  geoinfos: [SFX.ZS, SFX.FRAC_SEA, SFX.FRAC_WATER, FOREST]   # any per-location fields of the file
  drop_empty_rows: true           # drop station × day rows with no value (most rows over long periods)
  # stats_file: <file>            # mean / sd from another file (e.g. the training-period file)
  # other stream keys (tokenizer, embedding, …) as in your existing station streams
```

Time windows: day D is stamped D 00:00 UTC, as the NORA3 daily Zarr stores, so with 24 h
windows starting at 00:00 each window holds the station values and the NORA3 field of the same
label day. The WeatherGenerator never uses the first and the last days of a file (window
checks); build the file from one day before to two days after the training period, and set
`start_date`/`end_date` the same way (e.g. 2015-12-31T00:00 → 2023-01-02T00:00 for 2016–2022).

The reader computes mean/sd of every data variable over the whole file (unless `stats_file`):
each variable is loaded once as float64 (days × stations × 8 bytes, e.g. 20 000 × 5000 → 0.8 GB).

## Tests

`python3 -m pytest -q`: synthetic NGCD-like files and a small NORA3-like Lambert grid (filters,
positions, far positions, merging by priority, projection, nearest cell, sea → land, outside cells, the full build, the reader's
view with xarray, the CLI). Temporary files go to `$STONE_PYTEST_BASETEMP`, else
`/lustre/storeB/project/metkl/klinogrid/tmp/pytest_stone` if that folder exists, never /tmp on PPI.
