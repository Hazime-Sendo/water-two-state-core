"""ball-arithmetic certification for Model C (python-flint; arb / arb_series, 160 bit). usage: certify_modelC.py <pkg> <out.json> [P_extra,...]
ANALYTIC part (no numerics): G_xx = RT/[x(1-x)] - 2J >= 4RT - 2J > 0 when J < 2RT  =>  G(x) strictly convex on (0,1); G_x -> -inf (x->0+), +inf (x->1-)  =>  exactly ONE stationary point x*(T,P) in (0,1),
the global minimum; no metastable branch, no spinodal. The condition J < 2 R T_low is checked in exact ball arithmetic for the temperature range used.
RIGOROUS NUMERICAL part, per designated extremum: an enclosure [xl,xu] of x* over the T-ball (signs of G_x at xl, xu over the whole ball); x*(T) as a Taylor series in T by Newton iteration with ball start;
f = rho, kappa_T, Cp, rho*kappa_S as Taylor series; bracket of width <= 2e-5 K with f' of opposite sign at the end points, f'' of one strict sign over the bracket (mean-value form);
positivity of kappa_T, Cp, kappa_S on the bracket. Guarantee: inside the designated brackets only. Window-wide uniqueness: NOT certified."""
import sys, json, time
from flint import arb, arb_series, ctx
ctx.prec = 160; ctx.cap = 4
pkg = sys.argv[1]; sys.path.insert(0, pkg + "/tste"); sys.path.insert(0, pkg + "/code")
th = min(json.load(open(pkg + "/results/abc_C_S.json")), key=lambda e: e["J"])["theta"]
A = {k: arb(float(v)) for k, v in th.items()}                      # exact binary values of the stored parameters
Rg, M, T0, Tref = arb("8.314"), arb("18.01528"), arb("273.15"), arb("273.15")
VL0, VH0, CPH0, CPH1 = M / arb("0.930"), M / arb("1.054"), M * 4, M * arb("0.005")
def S(c): return c if isinstance(c, arb_series) else arb_series([c])
def parts(T, P):
    T = S(T); P = S(P); lnT = (T / Tref).log(); a = A
    qL = 1 - a["kL1"] * P + a["kL2"] * P ** 2; qH = 1 - a["kH1"] * P + a["kH2"] * P ** 2
    pL = P - a["kL1"] * P ** 2 / 2 + a["kL2"] * P ** 3 / 3; pH = P - a["kH1"] * P ** 2 / 2 + a["kH2"] * P ** 3 / 3
    fL = VL0 * (1 + a["aL"] * (T - T0)); fH = VH0 * (1 + a["aH"] * (T - T0)); CpH = CPH0 + CPH1 * (T - Tref)
    HH = CPH0 * (T - Tref) + CPH1 * (T - Tref) ** 2 / 2; SH = CPH0 * lnT + CPH1 * ((T - Tref) - Tref * lnT)
    d = dict(GH=HH - T * SH + fH * pH, dG=a["dH0"] + a["dCp0"] * (T - Tref) - T * (a["dS0"] + a["dCp0"] * lnT) + fL * pL - fH * pH)
    d.update(GH_T=-SH + VH0 * a["aH"] * pH, GH_TT=-CpH / T, GH_P=fH * qH, GH_PP=fH * (-a["kH1"] + 2 * a["kH2"] * P), GH_TP=VH0 * a["aH"] * qH,
             dG_T=-a["dS0"] - a["dCp0"] * lnT + VL0 * a["aL"] * pL - VH0 * a["aH"] * pH, dG_TT=-a["dCp0"] / T, dG_P=fL * qL - fH * qH,
             dG_PP=fL * (-a["kL1"] + 2 * a["kL2"] * P) - fH * (-a["kH1"] + 2 * a["kH2"] * P), dG_TP=VL0 * a["aL"] * qL - VH0 * a["aH"] * qH)
    return d
def enclose_x(Tb, P):
    """enclosure of x*(T), T in the ball Tb: [xl,xu] with G_x(T,xl)<0<G_x(T,xu) for every T in Tb (G_x increasing in x since G_xx>0)"""
    d = parts(arb_series([Tb]), arb_series([P])); dG = d["dG"][0]; J = A["J"]
    h = lambda x: dG + J * (1 - 2 * x) + Rg * Tb * (x / (1 - x)).log()
    lo, hi = arb(0), arb(1)                                         # float bisection on midpoints (P, T replaced by their midpoints; verification below uses the balls)
    Tm_, Pm_ = arb(float(Tb.mid())), arb(float(P.mid())); dGm = parts(arb_series([Tm_]), arb_series([Pm_]))["dG"][0]
    hm = lambda x: dGm + J * (1 - 2 * x) + Rg * Tm_ * (x / (1 - x)).log()
    for _ in range(60):
        mid = (lo + hi) / 2; mid = arb(float(mid.mid())); v = hm(mid)
        if v > 0: hi = mid
        elif v < 0: lo = mid
        else: break
    x0 = float(((lo + hi) / 2).mid()); dlt = 1e-12
    for _ in range(40):
        xl, xu = arb(x0 - dlt), arb(x0 + dlt)
        if h(xl) < 0 and h(xu) > 0: return xl.union(xu)
        dlt *= 2
    raise ValueError("no x enclosure")
def xseries(Tser, P):
    Tb = Tser[0]; enc0 = enclose_x(Tb, P); X = S(enc0); d = parts(Tser, S(P)); J = A["J"]
    for _ in range(3):
        h = d["dG"] + J * (1 - 2 * X) + Rg * Tser * (X / (1 - X)).log(); hx = Rg * Tser / (X * (1 - X)) - 2 * J; X = X - h / hx
        c0 = X[0].intersection(enc0) if X[0].overlaps(enc0) else enc0      # valid: x*(T,P) lies in enc0 for every T in Tb, P in the P-ball; keeps wide balls from inflating
        X = arb_series([c0] + [X[i] for i in range(1, 4)]) if len(X) >= 4 else arb_series([c0] + [X[i] for i in range(1, len(X))])
    return X, d
def responses(Tser, P):
    x, d = xseries(Tser, P); J = A["J"]; lg = (x / (1 - x)).log()
    Gxx = Rg * Tser / (x * (1 - x)) - 2 * J; GxT = d["dG_T"] + Rg * lg; GxP = d["dG_P"]
    GTT = d["GH_TT"] + x * d["dG_TT"] - GxT ** 2 / Gxx; GPP = d["GH_PP"] + x * d["dG_PP"] - GxP ** 2 / Gxx; GTP = d["GH_TP"] + x * d["dG_TP"] - GxT * GxP / Gxx
    V = d["GH_P"] + x * d["dG_P"]; Cp = -Tser * GTT; kT = -GPP / V; al = GTP / V; kS = kT - Tser * V * al ** 2 / Cp
    return dict(V=V, rho=M / V, Cp=Cp, kT=kT, kS=kS, g_c=M * kS / V, Gxx=Gxx)
def mk(key): return lambda T, P: responses(S(T), P)[key]
def ser(f, P, t): return f(arb_series([t, 1]), P)
_f = lambda key: (lambda T, P: responses(T, P)[key])
LINES = {"TMD": ("rho", 230, 300), "kT": ("kT", 185, 260), "Cp": ("Cp", 185, 260), "c": ("g_c", 180, 260)}   # all are maxima (c: of rho*kappa_S = minimum of c)
def enc(f, P, l, r, order):
    m = (arb(l) + arb(r)) / 2; h = (arb(r) - arb(l)) / 2; H = arb(0).union(h).union(-h)
    if order == 1: return ser(f, P, m)[1] + 2 * ser(f, P, arb(l).union(arb(r)))[2] * H
    return 2 * ser(f, P, m)[2] + 6 * ser(f, P, arb(l).union(arb(r)))[3] * H
def certify(name, P):
    key, lo, hi = LINES[name]; f = _f(key); Pa = arb(str(P)); t0 = time.time()
    n = int((hi - lo) / 0.1); vals = [float(ser(f, Pa, arb(lo + 0.1 * i))[0].mid()) for i in range(n + 1)]; k = max(range(len(vals)), key=lambda i: vals[i])
    if k in (0, n): return dict(line=name, P=P, status="FAIL: no interior maximum in window")
    Tc = lo + 0.1 * k; af, bf = Tc - 0.1, Tc + 0.1
    if not (ser(f, Pa, arb(af))[1] > 0 and ser(f, Pa, arb(bf))[1] < 0): return dict(line=name, P=P, status="FAIL: bracket sign test")
    while bf - af > 2e-5:
        m = 0.5 * (af + bf); g = ser(f, Pa, arb(m))[1]
        if g > 0: af = m
        elif g < 0: bf = m
        else: break
    ga, gb = ser(f, Pa, arb(af))[1], ser(f, Pa, arb(bf))[1]; h2 = enc(f, Pa, af, bf, 2); br = arb(af).union(arb(bf)); R_ = responses(arb_series([br, 1]), Pa)
    pos = dict(kappa_T=bool(R_["kT"][0] > 0), Cp=bool(R_["Cp"][0] > 0), kappa_S=bool(R_["kS"][0] > 0), Gxx=bool(R_["Gxx"][0] > 0))
    ok = bool(ga > 0 and gb < 0 and h2 < 0 and all(pos.values()))
    return dict(line=name, P=P, status="CERTIFIED_LOCAL" if ok else "PARTIAL", bracket=[af, bf], width=bf - af, exist=bool(ga > 0 and gb < 0), unique_and_max_in_bracket=bool(h2 < 0), positivity_on_bracket=pos, x_enclosure_width=float(enclose_x(br, Pa).rad()) * 2, seconds=round(time.time() - t0, 1))
if __name__ == "__main__":
    Tlow = arb(180); print("analytic convexity condition J < 2 R T_low (T_low=180 K):", A["J"] < 2 * Rg * Tlow, "| J=%.3f, 2RT_low=%.3f" % (float(A["J"].mid()), float((2 * Rg * Tlow).mid())))
    out = dict(convexity_J_lt_2RT_at_180K=bool(A["J"] < 2 * Rg * Tlow), results=[])
    Ps = [0.1, 25, 50, 75, 100] + [float(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else [])]
    for nm in LINES:
        for P in Ps:
            if P not in (0.1, 25, 50, 75, 100) and nm not in ("Cp", "c"): continue
            r = certify(nm, P); out["results"].append(r); print(nm, P, r["status"], r.get("bracket"), r.get("width"), r.get("seconds"), flush=True)
    json.dump(out, open(sys.argv[2], "w"), indent=1)
