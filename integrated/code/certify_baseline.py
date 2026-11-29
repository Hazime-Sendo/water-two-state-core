"""Interval (ball-arithmetic) certification of the 20 baseline extrema (4 lines x 5 pressures).
Tool: python-flint (arb, arb_series; Taylor-model enclosures of f' and f''). Baseline parameters are taken as the exact decimal values
printed in model_final.py; finite-difference step eps=0.01 is taken as exact (the baseline is *defined* by this code, so the
certified function is the code's function, not an idealised derivative). c-min is certified as max of rho*kappa_S (monotone transform of c^-2).
Certified per extremum: (i) existence of a root of f' in [a,b] (sign change of f' at the end points, point evaluation);
(ii) uniqueness inside [a,b] and classification (f'' enclosure over [a,b] has one strict sign);
(iii) no other critical point in the search window (adaptive subdivision where the enclosure of f' excludes 0).
Not claimed: anything for pressures other than the five tested; anything outside the stated window."""
import sys, json, time
from flint import arb, arb_series, ctx
ctx.prec = 160; ctx.cap = 4
D = lambda s: arb(s)
R, Tref = D("8.314"), D("273.15")
A1, A2, P1, P2 = D("7.8542e-07"), D("1.1821e-06"), D("38.4215"), D("118.5630")
w1, w2 = D("20.0"), D("40.0")
VL0, VH0 = 1 / D("0.930"), 1 / D("1.054")
dH0, dS0, dCp0, DV0 = D("-6731.97"), D("-33.2262"), D("600.521"), D("23.3507")
aL, aH = D("-1.06576e-04"), D("3.14402e-04")
kL, kL2, kH, kH2 = D("7.53251e-04"), D("1.20121e-06"), D("-8.27783e-05"), D("1.99779e-07")
EPS = D("0.01")
def dV(P): return DV0 - A1 / (1 + ((P - P1) / w1).exp()) - A2 / (1 + ((P - P2) / w2).exp())
def S(c): return c if isinstance(c, arb_series) else arb_series([c])
def x_(T, P):
    T = S(T); P = S(P)
    dG = dH0 + dCp0 * (T - Tref) - T * (dS0 + dCp0 * (T / Tref).log()) + P * dV(P)
    return 1 / (1 + (dG / (R * T)).exp())
def VL(T, P): return VL0 * (1 + aL * (S(T) - Tref)) * (1 - kL * S(P) + kL2 * S(P) ** 2)
def VH(T, P): return VH0 * (1 + aH * (S(T) - Tref)) * (1 - kH * S(P) + kH2 * S(P) ** 2)
def V(T, P): x = x_(T, P); return x * VL(T, P) + (1 - x) * VH(T, P)
def rho(T, P): return 1 / V(T, P)
def CpL(T): return 5 + D("0.01") * (S(T) - Tref)
def CpH(T): return 4 + D("0.005") * (S(T) - Tref)
def Cp(T, P):
    x = x_(T, P); dx = (x_(S(T) + EPS, P) - x_(S(T) - EPS, P)) / (2 * EPS)
    return x * CpL(T) + (1 - x) * CpH(T) + (D(-200) - D(-100)) * dx
def kT(T, P): return -((V(T, S(P) + EPS) - V(T, S(P) - EPS)) / (2 * EPS)) / V(T, P)
def alpha(T, P): return (V(S(T) + EPS, P) - V(S(T) - EPS, P)) / (2 * EPS) / V(T, P)
def kS(T, P): return kT(T, P) - S(T) * alpha(T, P) ** 2 / (rho(T, P) * Cp(T, P))
def g_c(T, P): return rho(T, P) * kS(T, P)   # c-min  <=>  max of rho*kS
LINES = {"TMD": (rho, 230, 300, "max"), "kT": (kT, 185, 260, "max"), "Cp": (Cp, 185, 260, "max"), "c": (g_c, 180, 260, "max")}
def ser(f, Tc, P, ball=None):
    t = Tc if ball is None else ball
    return f(arb_series([t, 1]), P)
def d1(f, T, P, rad=None):
    T = arb(T) if rad is None else arb(T).union(arb(rad)); return ser(f, None, P, T)[1]
def d2(f, a, b, P):
    ball = arb(a).union(arb(b)); return ser(f, None, P, ball)[2] * 2
def d1ball(f, a, b, P): return ser(f, None, arb(a).union(arb(b)), None)[1] if False else ser(f, None, P, arb(a).union(arb(b)))[1]
def _mid(l, r): m = (arb(l) + arb(r)) / 2; return m, (arb(r) - arb(l)) / 2
def enc1(f, P, l, r):
    """mean-value enclosure of f'(T) on [l,r]:  f'(m) + f''([l,r]) * [-h,h]"""
    m, h = _mid(l, r); H = arb(0).union(h) - arb(0).union(h) if False else arb(0).union(h).union(-h)
    return ser(f, None, P, m)[1] + 2 * ser(f, None, P, arb(l).union(arb(r)))[2] * H
def enc2(f, P, l, r):
    m, h = _mid(l, r); H = arb(0).union(h).union(-h)
    return 2 * ser(f, None, P, m)[2] + 6 * ser(f, None, P, arb(l).union(arb(r)))[3] * H
def certify(name, P, mode_f):
    f, lo, hi, _ = mode_f; Pa = D(str(P)); t0 = time.time()
    # coarse scan of f (point values)
    n = int((hi - lo) / 0.1); vals = []
    for i in range(n + 1):
        T = lo + 0.1 * i; vals.append(float(ser(f, None, Pa, arb(T))[0].mid()))
    k = max(range(len(vals)), key=lambda i: vals[i])
    if k in (0, n): return dict(line=name, P=P, status="no interior maximum on grid")
    Tc = lo + 0.1 * k
    a, b = arb(Tc - 0.1), arb(Tc + 0.1)
    ga = ser(f, None, Pa, a)[1]; gb = ser(f, None, Pa, b)[1]
    if not (ga > 0 and gb < 0): return dict(line=name, P=P, status="bracket sign test failed", ga=str(ga), gb=str(gb))
    af, bf = float(Tc - 0.1), float(Tc + 0.1)
    while bf - af > 2e-5:
        m = 0.5 * (af + bf); gm = ser(f, None, Pa, arb(m))[1]
        if gm > 0: af = m
        elif gm < 0: bf = m
        else: break
    # exact binary floats are used as ball centres; end-point evaluations redone rigorously
    ga = ser(f, None, Pa, arb(af))[1]; gb = ser(f, None, Pa, arb(bf))[1]
    h2 = enc2(f, Pa, af, bf)
    ok_exist = ga > 0 and gb < 0; ok_unique = h2 < 0
    # other critical points: subdivide window minus [af,bf]
    def free(l, r, depth=0):
        try: g = enc1(f, Pa, l, r)
        except ValueError: g = arb(0).union(arb(1)) - arb("0.5")   # enclosure unusable -> subdivide
        if g > 0 or g < 0: return True
        if r - l < 0.002 or depth > 18: return False
        m = 0.5 * (l + r); return free(l, m, depth + 1) and free(m, r, depth + 1)
    ok_other = free(float(lo), af - 1e-12) and free(bf + 1e-12, float(hi))
    # largest contiguous window around the root on which f' != 0 is certified (outward scan, 0.05 K pieces)
    def extent(start, step):
        x = start
        while lo <= x + step <= hi and free(min(x, x + step), max(x, x + step)): x += step
        return x
    Lc, Rc = extent(af - 1e-12, -0.05), extent(bf + 1e-12, 0.05)
    return dict(line=name, P=P, status="CERTIFIED" if (ok_exist and ok_unique and ok_other) else ("CERTIFIED_LOCAL" if (ok_exist and ok_unique) else "PARTIAL"), certified_unique_window=[round(Lc,2), round(Rc,2)], bracket=[af, bf], width=bf - af,
                exist=bool(ok_exist), unique_and_max_in_bracket=bool(ok_unique), no_other_critical_in_window=bool(ok_other),
                window=[lo, hi], fpp_enclosure=str(h2.str(6)), seconds=round(time.time() - t0, 1))
if __name__ == "__main__":
    out = []
    for nm, spec in LINES.items():
        for P in (0.1, 25, 50, 75, 100):
            r = certify(nm, P, spec); out.append(r); print(r["line"], P, r["status"], r.get("bracket"), r.get("width"), r.get("seconds"), flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)
