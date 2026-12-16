"""Read one daily station text file (header line + one line per station)."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from stone.config import InputSpec


@dataclass
class Record:
    id: str
    lat: str  # kept as text: positions are compared exactly as written in the files
    lon: str
    elev: str
    value: float  # converted (scale, offset)


class InputFormatError(ValueError):
    pass


def read_file(path: Path, spec: InputSpec, counts: Counter | None = None) -> list[Record]:
    """Return the accepted records of one file.

    A line is accepted if its value is not NA, its QC value is in qc_accept (if set) and its
    provider is in providers (if set). Only the first line of a station id is kept.
    `counts` (if given) is increased by: lines, accepted, na, qc_rejected,
    provider_rejected, bad_lines, duplicates.
    """
    if counts is None:
        counts = Counter()
    sep = spec.separator
    na = set(spec.na_values)
    with open(path, encoding="utf-8") as f:
        header = f.readline().rstrip("\r\n").split(sep)
        header = [h.strip() for h in header]
        try:
            idx = {key: header.index(col) for key, col in spec.columns.items()}
        except ValueError as err:
            raise InputFormatError(
                f"{path}: header {header} lacks a configured column ({spec.columns})"
            ) from err
        ncol = len(header)
        i_id, i_lat, i_lon, i_elev, i_val = (idx[k] for k in ("id", "lat", "lon", "elev", "value"))
        i_qc = idx.get("qc")
        i_prov = idx.get("provider")
        qc_ok = set(spec.qc_accept) if spec.qc_accept is not None else None
        prov_ok = set(spec.providers) if spec.providers is not None else None
        seen: set[str] = set()
        out: list[Record] = []
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            counts["lines"] += 1
            parts = line.split(sep)
            if len(parts) != ncol:
                counts["bad_lines"] += 1
                continue
            sval = parts[i_val].strip()
            if sval in na or sval == "":
                counts["na"] += 1
                continue
            if qc_ok is not None and parts[i_qc].strip() not in qc_ok:
                counts["qc_rejected"] += 1
                continue
            if prov_ok is not None and parts[i_prov].strip() not in prov_ok:
                counts["provider_rejected"] += 1
                continue
            sid = parts[i_id].strip()
            try:
                value = float(sval) * spec.scale + spec.offset
                lat, lon, elev = parts[i_lat].strip(), parts[i_lon].strip(), parts[i_elev].strip()
                float(lat), float(lon)
            except ValueError:
                counts["bad_lines"] += 1
                continue
            if sid in seen:
                counts["duplicates"] += 1
                continue
            seen.add(sid)
            out.append(Record(sid, lat, lon, elev, value))
            counts["accepted"] += 1
    return out
