import datetime as dt
from collections import Counter

import pytest

from stone.reader import InputFormatError, read_file
from tests.helpers import make_config, write_day

DAY = dt.date(2020, 1, 1)


def spec(tmp_path, var="TG", **over):
    cfg = make_config(tmp_path, tmp_path / "geo.nc", tmp_path / "in")
    s = next(v.input for v in cfg.files[0].variables if v.input.var == var)
    for k, v in over.items():
        setattr(s, k, v)
    return s


def test_filters_and_conversion(tmp_path):
    p = write_day(tmp_path / "in", "TG", DAY, [
        "METSN1:0;60.0;10.0;100;1.5;1;0",
        "METSN2:0;60.1;10.1;200;NA;1;901",   # NA
        "METSN3:0;60.2;10.2;300;2.0;1;3",    # dqc 3
        "METSN4:0;60.3;10.3;400;2.5;4;0",    # prid 4 not accepted
        "METSN1:0;60.0;10.0;100;9.9;2;0",    # duplicate id
        "METSN5:0;60.4;10.4;500",            # bad line
        "FMI6:fmi;61;20;5;-3;2;0",
    ])
    counts = Counter()
    recs = read_file(p, spec(tmp_path), counts)
    assert [r.id for r in recs] == ["METSN1:0", "FMI6:fmi"]
    assert recs[0].value == pytest.approx(274.65)
    assert recs[1].value == pytest.approx(270.15)
    assert (recs[0].lat, recs[0].lon, recs[0].elev) == ("60.0", "10.0", "100")
    assert counts == Counter(lines=7, accepted=2, na=1, qc_rejected=1, provider_rejected=1,
                             duplicates=1, bad_lines=1)


def test_columns_by_header_name(tmp_path):
    p = write_day(tmp_path / "in", "RR", DAY, ["0;12;5.5;7;61.5;FMI1:fmi;21.0"],
                  header="dqc;prid;value;elev;lat;sourceId;lon")
    recs = read_file(p, spec(tmp_path, "RR"))
    assert len(recs) == 1
    r = recs[0]
    assert (r.id, r.lat, r.lon, r.elev, r.value) == ("FMI1:fmi", "61.5", "21.0", "7", 5.5)


def test_missing_column(tmp_path):
    p = write_day(tmp_path / "in", "RR", DAY, ["a;1;2;3;4"], header="sourceId;lat;lon;elev;value")
    with pytest.raises(InputFormatError):
        read_file(p, spec(tmp_path, "RR"))
