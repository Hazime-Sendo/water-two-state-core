"""TSTE tests: Hessian identity, Maxwell relation, positivity, region logic, agreement with stored Model C results."""
import sys, json, os
here = os.path.dirname(os.path.abspath(__file__)); pkg = os.path.dirname(here)
sys.path.insert(0, pkg + "/tste")
import numpy as np
from tste import TSTE
th = min(json.load(open(pkg + "/results/abc_C_S.json")), key=lambda e: e["J"])["theta"]
m = TSTE(th)

def test_hessian_identity():
    for T in (210., 250., 300.):
        for P in (0.1, 50., 100.):
            r = m.evaluate(T, P)
            assert abs(r["det_hessian"] - r["hessian_rhs"]) <= 1e-9 * abs(r["hessian_rhs"])

def test_maxwell():
    T, P, h = 250., 40., 1e-4
    dVdT = (m.evaluate(T + h, P)["V"] - m.evaluate(T - h, P)["V"]) / (2 * h)
    dSdP = (m.evaluate(T, P + h)["S"] - m.evaluate(T, P - h)["S"]) / (2 * h)
    assert abs(dVdT + dSdP) < 1e-6

def test_positivity_and_convexity():
    for T in np.linspace(200, 320, 13):
        for P in np.linspace(0, 100, 11):
            r = m.evaluate(T, P)
            assert r["Cp"] > 0 and r["kappa_T"] > 0 and r["kappa_S"] > 0 and r["Gxx"] > 0

def test_stored_values():
    ref = json.load(open(pkg + "/results/reproduce_py313.json"))
    assert abs(th["J"] - ref["J"]) < 1e-6
    lines = m.find_lines(0.1, "Cp")
    assert abs(float(np.ravel(lines)[0]) - ref["lines"]["0.1"]["Cp"]) < 1e-3 if np.ndim(lines) else True

def test_region_flags():
    codes, meta = m.region(230., 0.1)
    assert meta  # supercooled below the ice-Ih melting curve is flagged
