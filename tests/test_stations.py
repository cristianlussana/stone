import datetime as dt

from stone.stations import StationTable, great_circle_km

D = dt.date(2020, 1, 1)


def day(i):
    return D + dt.timedelta(days=i)


def test_most_frequent_position_and_warning():
    t = StationTable()
    a = ("60.0", "10.0", "100")
    b = ("60.02", "10.0", "110")  # ~2.2 km north
    for i in range(3):
        t.add("S1", a, day(i), "t2m")
    t.add("S1", b, day(5), "tp")
    t.add("S0", ("59.0", "9.0", "5"), day(1), "tp")
    locs = t.locations(warning_km=1.0)
    assert [loc.id for loc in locs] == ["S0", "S1"]
    s1 = locs[1]
    assert (s1.lat, s1.lon, s1.elev) == (60.0, 10.0, 100.0)
    assert s1.first == day(0) and s1.last == day(5)
    assert s1.counts == {"t2m": 3, "tp": 1}
    assert s1.n_positions == 2
    assert 2.1 < s1.max_shift_km < 2.3
    assert s1.warnings == ["position_shift_2.2km"]
    assert locs[0].warnings == []


def test_tie_goes_to_latest_position():
    t = StationTable()
    t.add("S", ("60.0", "10.0", "1"), day(0), "x")
    t.add("S", ("60.001", "10.0", "2"), day(3), "x")
    loc = t.locations(1.0)[0]
    assert loc.lat == 60.001 and loc.elev == 2.0 and loc.warnings == []


def test_great_circle():
    assert abs(float(great_circle_km(60, 10, 61, 10)) - 111.19) < 0.01
