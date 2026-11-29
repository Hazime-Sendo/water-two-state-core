"""continuity of the local extremum branches T_Cp(P), T_c(P) on P in [46,55] MPa (python-flint).
For each 0.05-MPa sub-interval [Pa,Pb] with P as a ball: a T-box [Tlo,Thi] with f'(Tlo,P)>0>f'(Thi,P) for all P in the ball, f''<0 on the box (all T in box, P in ball),
positivity of kT,Cp,kS,Gxx => unique extremum in the box for every P (implicit function theorem; the branch is a continuous C^1 function). Neighbouring boxes are stitched by
requiring the certified point bracket at the shared pressure to lie in both boxes. Then F=T_Cp-T_c is continuous on [46,55]; F(46)>0>F(55) => a root exists (IVT).
UNIQUENESS (monotonic F) is NOT certified here. usage: wa03_continuity.py <pkg> <out.json>"""
import sys, json
from flint import arb
import certify_modelC as C
sys.argv = [sys.argv[0]] + sys.argv[1:]
Ps = [46 + 0.05 * i for i in range(181)]; res = {}
for name in ("Cp", "c"):
    key, lo, hi = C.LINES[name]; f = C._f(key)
    pts = {P: C.certify(name, float(P)) for P in Ps}
    assert all(r["status"] == "CERTIFIED_LOCAL" for r in pts.values())
    boxes = []
    for k in range(len(Ps) - 1):
        Pa, Pb = Ps[k], Ps[k + 1]; Pball = arb(Pa).union(arb(Pb))
        Tm = 0.5 * (sum(pts[Pa]["bracket"]) / 2 + sum(pts[Pb]["bracket"]) / 2); d = 0.05
        Tlo, Thi = Tm - d, Tm + d
        ga = C.ser(f, Pball, arb(Tlo))[1]; gb = C.ser(f, Pball, arb(Thi))[1]; h2 = C.enc(f, Pball, Tlo, Thi, 2)
        R_ = C.responses(C.arb_series([arb(Tlo).union(arb(Thi)), 1]), Pball)
        pos = all(bool(R_[q][0] > 0) for q in ("kT", "Cp", "kS", "Gxx"))
        boxes.append(dict(P=[Pa, Pb], T_box=[Tlo, Thi], f_prime_lo_pos=bool(ga > 0), f_prime_hi_neg=bool(gb < 0), f2_neg=bool(h2 < 0), positivity=pos,
                          ok=bool(ga > 0 and gb < 0 and h2 < 0 and pos)))
    stitch = []
    for k in range(1, len(Ps) - 1):
        P = Ps[k]; b = pts[P]["bracket"]; L, R = boxes[k - 1]["T_box"], boxes[k]["T_box"]
        stitch.append(dict(P=P, in_both=bool(L[0] < b[0] and b[1] < L[1] and R[0] < b[0] and b[1] < R[1])))
    res[name] = dict(boxes=boxes, stitch=stitch, ok=all(b["ok"] for b in boxes) and all(s["in_both"] for s in stitch))
    print(name, res[name]["ok"], [b["ok"] for b in boxes], [s["in_both"] for s in stitch], flush=True)
F46 = pts_Cp = None
cp = {P: C.certify("Cp", float(P)) for P in (Ps[0], Ps[-1])}; cc = {P: C.certify("c", float(P)) for P in (Ps[0], Ps[-1])}
res["F_sign"] = dict(F46_lower=cp[Ps[0]]["bracket"][0] - cc[Ps[0]]["bracket"][1], F55_upper=cp[Ps[-1]]["bracket"][1] - cc[Ps[-1]]["bracket"][0])
res["existence_of_crossing"] = bool(res["Cp"]["ok"] and res["c"]["ok"] and res["F_sign"]["F46_lower"] > 0 and res["F_sign"]["F55_upper"] < 0)
res["uniqueness"] = "NOT certified"
print(res["F_sign"], res["existence_of_crossing"])
json.dump(res, open(sys.argv[2], "w"), indent=1)
