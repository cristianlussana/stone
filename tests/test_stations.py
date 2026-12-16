import numpy as np

from stone.stations import KeyTable, StationRules, great_circle_km, resolve


def add(t, sid, pos, days):
    return [t.key(sid, *pos, d) for d in days]


def test_main_position_shift_warning_and_drop():
    t = KeyTable()
    a = ("60.0", "10.0", "100")
    near = ("60.02", "10.0", "110")  # ~2.2 km
    far = ("60.3", "10.0", "100")  # ~33 km
    ka = add(t, "S1", a, [0, 1, 2])
    kn = add(t, "S1", near, [5])[0]
    kf = add(t, "S1", far, [6, 7])[0]
    add(t, "S0", ("59.0", "9.0", "5"), [1])
    r = resolve(t, StationRules(warning_km=1.0, drop_km=5.0))
    assert [loc.id for loc in r.locations] == ["S0", "S1"]
    s1 = r.locations[1]
    assert (s1.lat, s1.lon, s1.elev) == (60.0, 10.0, 100.0)
    assert s1.n_positions == 3 and 33 < s1.max_shift_km < 34
    assert s1.warnings == ["position_shift_33.4km", "dropped_2_values_far_position"]
    assert r.key_location[ka[0]] == 1 and r.key_location[kn] == 1 and r.key_location[kf] == -1
    # no drop distance: every position kept
    r2 = resolve(t, StationRules(warning_km=1.0))
    assert r2.key_location[kf] == 1 and r2.locations[1].warnings == ["position_shift_33.4km"]


def test_tie_goes_to_latest_position():
    t = KeyTable()
    add(t, "S", ("60.0", "10.0", "1"), [0])
    add(t, "S", ("60.001", "10.0", "2"), [3])
    loc = resolve(t, StationRules()).locations[0]
    assert loc.lat == 60.001 and loc.elev == 2.0 and loc.warnings == []


def test_merge_by_priority():
    t = KeyTable()
    k_eca_tx = add(t, "ECA2", ("59.4420", "19.5020", "10"), [0])[0]
    k_eca_tn = add(t, "ECA1", ("59.4420", "19.5020", "10"), [0])[0]
    k_smhi = add(t, "SMHI99280", ("59.4423", "19.5022", "12"), [0])[0]
    k_met = add(t, "METSN249800:0", ("59.44222", "19.50222", "11"), [0])[0]
    k_fmi = add(t, "FMI7:fmi", ("59.4410", "19.5030", "15"), [0])[0]
    add(t, "METSN1:0", ("59.4500", "19.5020", "10"), [0])  # ~0.9 km but 300 m higher: separate
    t.keys[-1] = ("METSN1:0", "59.4500", "19.5020", "310")
    add(t, "METSN2:0", ("59.4600", "19.5020", "10"), [0])  # ~2 km: separate
    rules = StationRules(merge_km=1.0, merge_elevation_m=50.0,
                         priority=["METSN", "FMI", "SMHI", "ECA"])
    r = resolve(t, rules)
    ids = [loc.id for loc in r.locations]
    assert ids == ["METSN1:0", "METSN249800:0", "METSN2:0"]  # sorted as text
    g = r.locations[1]
    assert g.members == ["METSN249800:0", "FMI7:fmi", "SMHI99280", "ECA1", "ECA2"]
    assert (g.lat, g.lon, g.elev) == (59.44222, 19.50222, 11.0)
    for k in (k_eca_tx, k_eca_tn, k_smhi, k_met, k_fmi):
        assert r.key_location[k] == 1
    assert [int(r.key_rank[k]) for k in (k_met, k_fmi, k_smhi, k_eca_tn, k_eca_tx)] == [0, 1, 2, 3, 4]
    # no merging
    r0 = resolve(t, StationRules())
    assert len(r0.locations) == 7


def test_rank_unknown_prefix_last():
    rules = StationRules(priority=["METSN", "FMI"])
    assert rules.rank("METSN1:0") == 0 and rules.rank("FMI1:fmi") == 1 and rules.rank("X") == 2


def test_great_circle():
    assert abs(float(great_circle_km(60, 10, 61, 10)) - 111.19) < 0.01
    assert np.allclose(great_circle_km(60, 10, np.array([60, 61]), np.array([10, 10])), [0, 111.19],
                       atol=0.01)
