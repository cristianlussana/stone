import datetime as dt
from pathlib import Path

import pytest

from stone.config import ConfigError, load, parse

REPO = Path(__file__).resolve().parents[1]


def test_ngcd_config():
    cfg = load(REPO / "config" / "ngcd_v2609_daily.toml")
    assert (cfg.start, cfg.end) == (dt.date(2015, 12, 31), dt.date(2023, 1, 2))
    assert [f.name for f in cfg.files] == ["0606", "1818"]
    f0606, f1818 = cfg.files
    assert [v.name for v in f0606.variables] == ["t2m", "tp"]
    assert [v.name for v in f1818.variables] == ["mx2t", "mn2t"]
    t2m, tp = f0606.variables
    assert t2m.input.providers == ["1", "2", "11", "21"] and t2m.input.offset == 273.15
    assert tp.input.providers is None and tp.input.offset == 0.0
    assert t2m.input.qc_accept == ["0"]
    assert t2m.attrs["units"] == "K" and "providers" not in t2m.attrs
    assert str(t2m.input.path(dt.date(1961, 1, 2))).endswith(
        "ngcd_v2609/1961/01/02/ngcd_case_TG_19610102.txt")
    assert all(v.attrs["units"] == "K" for v in f1818.variables)
    assert cfg.geoinfo.sea_fraction == "SFX.FRAC_SEA" and cfg.geoinfo.elevation == "SFX.ZS"
    assert cfg.geoinfo.land_search_cells == 3
    st = cfg.stations
    assert (st.warning_km, st.drop_km, st.merge_km, st.merge_elevation_m) == (1.0, 5.0, 1.0, 50.0)
    assert st.priority == ["METSN", "FMI", "SMHI", "ECA"]
    assert cfg.output_dir == Path("/lustre/storeB/project/metkl/klinogrid/wg_daily_observations")


def test_errors():
    base = {"geoinfo": {"file": "g.nc"}, "output": {"dir": "o"},
            "input": {"template": "x/{var}", "columns": {"id": "a", "lat": "b", "lon": "c",
                                                         "elev": "d", "value": "e"}}}
    with pytest.raises(ConfigError, match="no \\[\\[file\\]\\]"):
        parse(base)
    with pytest.raises(ConfigError, match="qc_accept"):
        parse({**base, "file": [{"name": "a", "filename": "a.nc",
                                 "variable": [{"name": "v", "var": "V", "qc_accept": [0]}]}]})
    with pytest.raises(ConfigError, match="'var'"):
        parse({**base, "file": [{"name": "a", "filename": "a.nc", "variable": [{"name": "v"}]}]})
