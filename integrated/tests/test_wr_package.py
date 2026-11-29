import json, pathlib, numpy as np, pytest
from hypothesis import given, settings, strategies as st
W = pathlib.Path(__file__).resolve().parent.parent
from consistent_model import Model, hessian_det_check
TH = [-5207.96, -22.1609, 5.0, -1.78094e-3, 1.72972e-3, 8.8007e-4, 1.93e-6, 1.8043e-4, -4.1e-7]   # shape of Fit-B solution, dCp0 set >=0

@settings(max_examples=60, deadline=None)
@given(T=st.floats(230, 320), P=st.floats(0.1, 100))
def test_hessian_identity_and_fraction_bounds(T, P):
    m = Model(TH); x = float(m.x(T, P)); assert 0.0 <= x <= 1.0
    lhs, rhs = hessian_det_check(m, T, P)
    assert abs(lhs - rhs) <= 1e-6 * max(abs(lhs), abs(rhs), 1e-30)       # det H(G) = V Cp kappa_S / T  (Maxwell-consistent model)

def test_certified_extrema_all_20():
    r = json.load(open(W / "results" / "certify_baseline.json")); assert len(r) == 20
    for e in r:
        assert e["status"] in ("CERTIFIED", "CERTIFIED_LOCAL") and e["exist"] and e["unique_and_max_in_bracket"] and e["width"] <= 0.01
    ref = {("TMD", 0.1): 275.9, ("kT", 0.1): 224.4, ("Cp", 0.1): 228.2, ("c", 0.1): 206.7, ("TMD", 100): 252.7, ("c", 100): 196.0}
    for e in r:
        k = (e["line"], e["P"])
        if k in ref: assert abs(np.mean(e["bracket"]) - ref[k]) < 0.06

def test_fisher_rank_one():
    r = json.load(open(W / "results" / "wr02_05.json")); assert r["WR05_symbolic_rank"] == 1 and r["WR05_symbolic_det_3x3"] == "0"
    for d in r["WR05_numeric"]: assert abs(d["det_over_trace2"]) < 1e-12

def test_implicit_slopes_match_tracking():
    r = json.load(open(W / "results" / "wr02_05.json"))["WR02"]
    for e in r:
        if e["P"] >= 25: assert e["abs_diff"] < 2e-4
        assert e["dTdP_implicit"] < 0                       # all four baseline lines have negative slope

def test_baseline_kappaS_negative_only_at_high_P():
    import model_final as b
    assert b.kappa_S(300.0, 100.0) < 0 and b.kappa_S(280.0, 0.1) > 0 and b.kappa_S(280.0, 50.0) > 0

# ---- Model C (non-ideal mixing) ----
import json as _json
from model_c import ModelC, all_roots, NAMES as NC, R as _R
_C = _json.load(open(W / "results" / "abc_C_S.json")); _TC = [min(_C, key=lambda e: e["J"])["theta"][n] for n in NC]

@settings(max_examples=40, deadline=None)
@given(T=st.floats(180, 320), P=st.floats(0.1, 100), J=st.floats(-2500, 2900))
def test_modelC_hessian_identity_and_unique_root(T, P, J):
    th = list(_TC[:9]) + [J]; m = ModelC(th)
    l, r_ = m.hessian_check(np.array([T]), np.array([P])); assert abs(l[0] - r_[0]) <= 1e-6 * abs(r_[0])
    roots, xg, G, Gxx = all_roots(T, P, tuple(th), n=4001)
    assert len(roots) == 1 and abs(xg - float(m.x(T, P))) < 2e-3 and Gxx[0] > 0       # J < 2RT: unique, stable root

def test_modelC_fit_properties():
    th = _TC; assert th[-1] < 2 * _R * 180.0                                          # convexity bound
    m = ModelC(th); T, P = np.meshgrid(np.linspace(200, 320, 25), np.linspace(0, 100, 11), indexing="ij")
    assert np.all(m.kT(T, P) > 0) and np.all(m.Cp(T, P) > 0) and np.all(m.kS(T, P) > 0)   # no death line in the consistent model

def test_model_comparison_headline_numbers():
    r = _json.load(open(W / "results" / "eval_abc.json")); c = min(r["C_S"], key=lambda e: e["J_obj"]); b = min(r["B_S"], key=lambda e: e["J_obj"])
    assert all(np.isnan(x) for x in b["widom_diff"])                                    # ideal mixing: no Widom maximum
    assert max(abs(x) for x in c["widom_diff"]) < 4.0 and c["J_obj"] < b["J_obj"]
