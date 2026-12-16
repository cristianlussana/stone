"""Geoinfo for stations: the nearest cell of a gridded file (Lambert conformal conic).

The station is projected with the grid's own projection parameters (spherical Lambert
conformal conic, from the CF grid_mapping variable) to get a first cell; the nearest cell is
then found by great-circle distance to the file's own latitude/longitude in a small window
around it. If that cell is sea (sea fraction >= threshold), the nearest cell with less sea
within `land_search_cells` is used instead. No interpolation.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass

import netCDF4
import numpy as np

from stone.config import GeoinfoSpec
from stone.stations import great_circle_km

_log = logging.getLogger(__name__)

SEARCH_RADIUS = 2  # cells around the projected cell searched for the nearest one


class GeoinfoError(ValueError):
    pass


@dataclass
class LambertConformal:
    """Spherical Lambert conformal conic (CF lambert_conformal_conic)."""

    lat1: float
    lat2: float
    lat0: float
    lon0: float
    radius: float
    false_easting: float = 0.0
    false_northing: float = 0.0

    def __post_init__(self) -> None:
        p1, p2 = math.radians(self.lat1), math.radians(self.lat2)
        if abs(p1 - p2) < 1e-10:
            n = math.sin(p1)
        else:
            n = math.log(math.cos(p1) / math.cos(p2)) / math.log(
                math.tan(math.pi / 4 + p2 / 2) / math.tan(math.pi / 4 + p1 / 2)
            )
        self.n = n
        self.F = math.cos(p1) * math.tan(math.pi / 4 + p1 / 2) ** n / n
        self.rho0 = self._rho(np.radians(self.lat0))

    def _rho(self, phi):
        return self.radius * self.F / np.tan(np.pi / 4 + phi / 2) ** self.n

    def forward(self, lat, lon):
        phi = np.radians(np.asarray(lat, dtype=np.float64))
        dlam = np.radians((np.asarray(lon, dtype=np.float64) - self.lon0 + 180.0) % 360.0 - 180.0)
        rho = self._rho(phi)
        theta = self.n * dlam
        x = rho * np.sin(theta) + self.false_easting
        y = self.rho0 - rho * np.cos(theta) + self.false_northing
        return x, y

    def inverse(self, x, y):
        x = np.asarray(x, dtype=np.float64) - self.false_easting
        y = self.rho0 - (np.asarray(y, dtype=np.float64) - self.false_northing)
        rho = np.sign(self.n) * np.hypot(x, y)
        if self.n < 0:
            x, y = -x, -y
        theta = np.arctan2(x, y)
        phi = 2 * np.arctan((self.radius * self.F / rho) ** (1 / self.n)) - np.pi / 2
        lon = np.degrees(theta / self.n) + self.lon0
        return np.degrees(phi), (lon + 180.0) % 360.0 - 180.0

    @classmethod
    def from_attrs(cls, attrs: dict) -> LambertConformal:
        if attrs.get("grid_mapping_name") != "lambert_conformal_conic":
            raise GeoinfoError(f"grid mapping {attrs.get('grid_mapping_name')!r} is not supported")
        sp = np.atleast_1d(np.asarray(attrs["standard_parallel"], dtype=np.float64))
        lat1 = float(sp[0])
        lat2 = float(sp[1]) if sp.size > 1 else lat1
        return cls(
            lat1=lat1,
            lat2=lat2,
            lat0=float(attrs.get("latitude_of_projection_origin", lat1)),
            lon0=float(attrs["longitude_of_central_meridian"]),
            radius=float(attrs.get("earth_radius", 6371000.0)),
            false_easting=float(attrs.get("false_easting", 0.0)),
            false_northing=float(attrs.get("false_northing", 0.0)),
        )


@dataclass
class CellMatch:
    iy: int  # -1 if outside
    ix: int
    distance_km: float
    moved_to_land: bool
    warnings: list[str]


class GeoGrid:
    def __init__(self, spec: GeoinfoSpec) -> None:
        self.spec = spec
        with netCDF4.Dataset(spec.file) as nc:
            nc.set_auto_mask(True)
            latv = nc.variables[spec.latitude]
            self.lat = _field2d(latv)
            self.lon = _field2d(nc.variables[spec.longitude])
            ydim, xdim = latv.dimensions[-2:]
            self.ydim, self.xdim = ydim, xdim
            gm_name = getattr(latv, "grid_mapping", None)
            if gm_name is None or gm_name not in nc.variables:
                raise GeoinfoError(f"{spec.file}: {spec.latitude} has no grid_mapping variable")
            gm = nc.variables[gm_name]
            self.proj = LambertConformal.from_attrs({k: gm.getncattr(k) for k in gm.ncattrs()})
            self.x = np.asarray(nc.variables[xdim][:], dtype=np.float64)
            self.y = np.asarray(nc.variables[ydim][:], dtype=np.float64)
            self.names = self._select_fields(nc, gm_name)
            self.units = {
                name: getattr(nc.variables[name], "units", None) for name in self.names
            }
            self.long_names = {
                name: getattr(nc.variables[name], "long_name", None) for name in self.names
            }
            self.sea = None
            if spec.sea_fraction:
                if spec.sea_fraction not in nc.variables:
                    raise GeoinfoError(f"{spec.file}: sea fraction {spec.sea_fraction!r} not found")
                self.sea = _field2d(nc.variables[spec.sea_fraction])
            self.elevation = None
            if spec.elevation:
                if spec.elevation not in nc.variables:
                    raise GeoinfoError(f"{spec.file}: elevation {spec.elevation!r} not found")
                self.elevation = _field2d(nc.variables[spec.elevation])
        self.ny, self.nx = self.lat.shape
        self.dx = self.x[1] - self.x[0]
        self.dy = self.y[1] - self.y[0]
        self._check_projection()

    def _select_fields(self, nc, gm_name: str) -> list[str]:
        skip = {self.spec.latitude, self.spec.longitude, gm_name, self.xdim, self.ydim}
        if self.spec.variables is not None:
            missing = [v for v in self.spec.variables if v not in nc.variables]
            if missing:
                raise GeoinfoError(f"{self.spec.file}: geoinfo variables not found: {missing}")
            return list(self.spec.variables)
        names = []
        for name, var in nc.variables.items():
            if name in skip or var.dimensions[-2:] != (self.ydim, self.xdim):
                continue
            if any(nc.dimensions[d].size != 1 for d in var.dimensions[:-2]):
                _log.warning("geoinfo %s skipped: extra dimensions %s", name, var.dimensions)
                continue
            names.append(name)
        return names

    def _check_projection(self) -> None:
        """The projection must give the file's x/y at its own lat/lon (corners and centre)."""
        pts = [(0, 0), (0, self.nx - 1), (self.ny - 1, 0), (self.ny - 1, self.nx - 1),
               (self.ny // 2, self.nx // 2)]
        for iy, ix in pts:
            x, y = self.proj.forward(self.lat[iy, ix], self.lon[iy, ix])
            err = max(abs(x - self.x[ix]), abs(y - self.y[iy]))
            if err > 0.05 * abs(self.dx):
                raise GeoinfoError(
                    f"{self.spec.file}: projection check failed at cell ({iy}, {ix}): "
                    f"error {err:.1f} m (grid spacing {abs(self.dx):.0f} m)"
                )

    def match(self, lat: float, lon: float) -> CellMatch:
        x, y = self.proj.forward(lat, lon)
        fx = (float(x) - self.x[0]) / self.dx
        fy = (float(y) - self.y[0]) / self.dy
        r = SEARCH_RADIUS
        if not (-r <= fx <= self.nx - 1 + r and -r <= fy <= self.ny - 1 + r):
            return CellMatch(-1, -1, math.nan, False, ["outside_grid"])
        ix0, iy0 = int(round(fx)), int(round(fy))
        iy, ix, dist = self._nearest(lat, lon, iy0, ix0, r, None)
        if dist > self.spec.max_distance_km:
            return CellMatch(-1, -1, dist, False, [f"outside_grid_{dist:.1f}km"])
        warnings = []
        moved = False
        if self.sea is not None:
            s = self.sea[iy, ix]
            if not np.isfinite(s) or s >= self.spec.sea_threshold:
                land = self.sea < self.spec.sea_threshold  # NaN compares False
                jy, jx, jd = self._nearest(lat, lon, iy, ix, self.spec.land_search_cells, land)
                if jy >= 0:
                    iy, ix, dist, moved = jy, jx, jd, True
                else:
                    warnings.append("sea_cell_no_land_near")
        return CellMatch(iy, ix, dist, moved, warnings)

    def _nearest(self, lat, lon, iy0, ix0, r, mask):
        y0, y1 = max(0, iy0 - r), min(self.ny, iy0 + r + 1)
        x0, x1 = max(0, ix0 - r), min(self.nx, ix0 + r + 1)
        if y0 >= y1 or x0 >= x1:
            return -1, -1, math.inf
        d = great_circle_km(lat, lon, self.lat[y0:y1, x0:x1], self.lon[y0:y1, x0:x1])
        d = np.where(np.isfinite(d), d, np.inf)
        if mask is not None:
            d = np.where(mask[y0:y1, x0:x1], d, np.inf)
        k = int(np.argmin(d))
        dist = float(d.flat[k])
        if not np.isfinite(dist):
            return -1, -1, math.inf
        jy, jx = np.unravel_index(k, d.shape)
        return int(jy) + y0, int(jx) + x0, dist

    def values(self, matches: list[CellMatch]) -> dict[str, np.ndarray]:
        """Geoinfo values per station (float32, NaN outside the grid)."""
        iy = np.array([m.iy for m in matches], dtype=np.int64)
        ix = np.array([m.ix for m in matches], dtype=np.int64)
        inside = iy >= 0
        out = {}
        with netCDF4.Dataset(self.spec.file) as nc:  # one field in memory at a time
            for name in self.names:
                fld = _field2d(nc.variables[name])
                v = np.full(len(matches), np.nan, dtype=np.float32)
                v[inside] = fld[iy[inside], ix[inside]]
                out[name] = v
        return out

    def elevation_at(self, m: CellMatch) -> float:
        if self.elevation is None or m.iy < 0:
            return math.nan
        return float(self.elevation[m.iy, m.ix])


def _field2d(var) -> np.ndarray:
    """A (…, y, x) variable with size-1 leading dimensions as a 2-D float64 array, NaN for fill."""
    data = var[:]
    data = np.ma.filled(np.ma.asarray(data, dtype=np.float64), np.nan)
    while data.ndim > 2:
        if data.shape[0] != 1:
            raise GeoinfoError(f"{var.name}: leading dimension of size {data.shape[0]}")
        data = data[0]
    return data
