"""Station table: one fixed position per station, from the positions written in the input files."""

from __future__ import annotations

import datetime as dt
import math
from collections import Counter
from dataclasses import dataclass, field

EARTH_RADIUS_KM = 6371.0


def great_circle_km(lat1, lon1, lat2, lon2):
    """Haversine distance in km (scalars or numpy arrays)."""
    import numpy as np

    p1, p2 = np.radians(lat1), np.radians(lat2)
    dphi = p2 - p1
    dlam = np.radians(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin(dphi / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dlam / 2) ** 2
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def _elev(text: str) -> float:
    try:
        v = float(text)
    except ValueError:
        return math.nan
    return v


@dataclass
class StationInfo:
    id: str
    positions: Counter = field(default_factory=Counter)  # (lat, lon, elev) text -> days
    last_seen: dict = field(default_factory=dict)  # (lat, lon, elev) -> last label day
    first: dt.date | None = None
    last: dt.date | None = None
    counts: Counter = field(default_factory=Counter)  # output variable -> values

    def add(self, pos: tuple[str, str, str], day: dt.date, variable: str) -> None:
        self.positions[pos] += 1
        if pos not in self.last_seen or day > self.last_seen[pos]:
            self.last_seen[pos] = day
        if self.first is None or day < self.first:
            self.first = day
        if self.last is None or day > self.last:
            self.last = day
        self.counts[variable] += 1

    def position(self) -> tuple[str, str, str]:
        """Most frequent position; ties broken by the latest day it was seen."""
        return max(self.positions, key=lambda p: (self.positions[p], self.last_seen[p]))


@dataclass
class Location:
    index: int
    id: str
    lat: float
    lon: float
    elev: float
    first: dt.date
    last: dt.date
    counts: Counter
    n_positions: int
    max_shift_km: float
    warnings: list[str] = field(default_factory=list)


class StationTable:
    def __init__(self) -> None:
        self.stations: dict[str, StationInfo] = {}

    def add(self, sid: str, pos: tuple[str, str, str], day: dt.date, variable: str) -> None:
        st = self.stations.get(sid)
        if st is None:
            st = self.stations[sid] = StationInfo(sid)
        st.add(pos, day, variable)

    def locations(self, warning_km: float) -> list[Location]:
        """Locations sorted by station id, with the chosen position and move warnings."""
        out = []
        for i, sid in enumerate(sorted(self.stations)):
            st = self.stations[sid]
            lat_s, lon_s, elev_s = st.position()
            lat, lon = float(lat_s), float(lon_s)
            shift = 0.0
            for plat, plon, _ in st.positions:
                d = float(great_circle_km(lat, lon, float(plat), float(plon)))
                shift = max(shift, d)
            loc = Location(
                index=i,
                id=sid,
                lat=lat,
                lon=lon,
                elev=_elev(elev_s),
                first=st.first,
                last=st.last,
                counts=Counter(st.counts),
                n_positions=len(st.positions),
                max_shift_km=shift,
            )
            if shift > warning_km:
                loc.warnings.append(f"position_shift_{shift:.1f}km")
            out.append(loc)
        return out
