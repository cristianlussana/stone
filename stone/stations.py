"""Stations: fixed positions, dropped far positions, and merging of duplicate stations.

Input lines are collected per (station id, position) key. Then:
1. each station id gets its main position: the one written on most days (ties: the latest);
   another position more than `drop_km` away is "far": its values are dropped; more than
   `warning_km` away: reported;
2. stations whose main positions are within `merge_km` (and `merge_elevation_m`) of each other
   are one location (single-linkage groups). The members are ordered by `priority` (id prefixes);
   the first member gives the location's id and position, and on each day the value of the
   highest-priority member with a value is used.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

EARTH_RADIUS_KM = 6371.0


def great_circle_km(lat1, lon1, lat2, lon2):
    """Haversine distance in km (scalars or numpy arrays)."""
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dphi = p2 - p1
    dlam = np.radians(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin(dphi / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dlam / 2) ** 2
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def _float(text: str) -> float:
    try:
        return float(text)
    except ValueError:
        return math.nan


@dataclass
class StationRules:
    warning_km: float = 1.0
    drop_km: float | None = None  # None: keep values at every position
    merge_km: float | None = None  # None: no merging
    merge_elevation_m: float | None = None  # None: elevation not checked
    priority: list[str] = field(default_factory=list)  # id prefixes, highest first

    def rank(self, sid: str) -> int:
        for i, prefix in enumerate(self.priority):
            if sid.startswith(prefix):
                return i
        return len(self.priority)


class KeyTable:
    """(station id, lat, lon, elev) text -> integer key, with days per key and last day seen."""

    def __init__(self) -> None:
        self.index: dict[tuple[str, str, str, str], int] = {}
        self.keys: list[tuple[str, str, str, str]] = []
        self.days: list[int] = []
        self.last: list[int] = []

    def key(self, sid: str, lat: str, lon: str, elev: str, day: int) -> int:
        k = (sid, lat, lon, elev)
        i = self.index.get(k)
        if i is None:
            i = self.index[k] = len(self.keys)
            self.keys.append(k)
            self.days.append(0)
            self.last.append(day)
        self.days[i] += 1
        if day > self.last[i]:
            self.last[i] = day
        return i


@dataclass
class Location:
    index: int
    id: str  # id of the highest-priority member
    members: list[str]  # station ids, highest priority first
    lat: float
    lon: float
    elev: float
    n_positions: int  # positions of all members
    max_shift_km: float  # largest distance of a member's position from its main position
    warnings: list[str] = field(default_factory=list)


@dataclass
class Resolved:
    locations: list[Location]
    key_location: np.ndarray  # key -> location index (-1: dropped, far position)
    key_rank: np.ndarray  # key -> member rank within its location (0 = highest priority)
    key_member: list[str]  # key -> station id


def resolve(table: KeyTable, rules: StationRules) -> Resolved:
    # ---- main position per station id
    by_id: dict[str, list[int]] = {}
    for i, (sid, _, _, _) in enumerate(table.keys):
        by_id.setdefault(sid, []).append(i)
    ids = sorted(by_id)
    main: dict[str, int] = {}
    shift: dict[str, float] = {}
    far_keys: set[int] = set()
    warn: dict[str, list[str]] = {}
    for sid in ids:
        ks = by_id[sid]
        m = max(ks, key=lambda k: (table.days[k], table.last[k]))
        main[sid] = m
        lat0, lon0 = float(table.keys[m][1]), float(table.keys[m][2])
        smax = 0.0
        for k in ks:
            if k == m:
                continue
            d = float(great_circle_km(lat0, lon0, float(table.keys[k][1]), float(table.keys[k][2])))
            smax = max(smax, d)
            if rules.drop_km is not None and d > rules.drop_km:
                far_keys.add(k)
        shift[sid] = smax
        w = []
        if smax > rules.warning_km:
            w.append(f"position_shift_{smax:.1f}km")
        nfar = sum(table.days[k] for k in ks if k in far_keys)
        if nfar:
            w.append(f"dropped_{nfar}_values_far_position")
        warn[sid] = w

    # ---- groups of duplicate stations (single linkage on main positions)
    n = len(ids)
    lat = np.array([float(table.keys[main[s]][1]) for s in ids])
    lon = np.array([float(table.keys[main[s]][2]) for s in ids])
    elev = np.array([_float(table.keys[main[s]][3]) for s in ids])
    parent = list(range(n))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    if rules.merge_km is not None and n > 1:
        for i in range(n - 1):
            d = great_circle_km(lat[i], lon[i], lat[i + 1:], lon[i + 1:])
            close = d <= rules.merge_km
            if rules.merge_elevation_m is not None:
                dz = np.abs(elev[i + 1:] - elev[i])
                close &= ~(dz > rules.merge_elevation_m)  # NaN elevation: not checked
            for j in np.nonzero(close)[0]:
                a, b = find(i), find(i + 1 + int(j))
                if a != b:
                    parent[b] = a
    groups: dict[int, list[int]] = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)

    ordered = [sorted(g, key=lambda i: (rules.rank(ids[i]), ids[i])) for g in groups.values()]
    ordered.sort(key=lambda g: ids[g[0]])

    key_location = np.full(len(table.keys), -1, dtype=np.int32)
    key_rank = np.zeros(len(table.keys), dtype=np.int16)
    locations = []
    for li, g in enumerate(ordered):
        members = [ids[i] for i in g]
        first = members[0]
        mk = table.keys[main[first]]
        npos = sum(len(by_id[s]) for s in members)
        loc = Location(
            index=li, id=first, members=members, lat=float(mk[1]), lon=float(mk[2]),
            elev=_float(mk[3]), n_positions=npos, max_shift_km=max(shift[s] for s in members),
        )
        for s in members:
            loc.warnings += [w if s == first else f"{s}:{w}" for w in warn[s]]
        locations.append(loc)
        for r, s in enumerate(members):
            for k in by_id[s]:
                if k not in far_keys:
                    key_location[k] = li
                    key_rank[k] = r
    return Resolved(locations, key_location, key_rank, [k[0] for k in table.keys])
