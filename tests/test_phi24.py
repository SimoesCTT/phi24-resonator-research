import sys; sys.path.insert(0, "src")
from phi24 import fib_word, simulate, layout, drc

def test_fibonacci_layers():
    assert [len(fib_word(g)) for g in (5,6,7,8,9)] == [13,21,34,55,89]

def test_spectra_physical():
    _, r = simulate()
    for v in r.values():
        assert 0 <= v["mean_R_1000_2200"] <= 1 and 0 <= v["R_1550"] <= 1
    assert r["fibonacci_S10"]["mean_R_1000_2200"] > r["periodic_ABx44"]["mean_R_1000_2200"]

def test_layout_non_degenerate():
    layout("layout/phi24.gds"); d = drc()
    assert d["zero_area"] == 0 and d["polygons"] > 20
    assert d["die_um"][0] >= 4900 and d["die_um"][1] >= 4900
    assert d["min_feature_um"] >= 0.4
