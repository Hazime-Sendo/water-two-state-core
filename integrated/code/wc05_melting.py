"""/6: relation of the calibration data and the stability grids to the ice-Ih melting curve (IAPWS R14-08 via tste.melting_pressure_Ih)."""
import sys, json, numpy as np
pkg = sys.argv[1]; sys.path.insert(0, pkg + "/tste"); sys.path.insert(0, pkg + "/baseline_frozen/validation")
from tste import melting_pressure_Ih; import common
from scipy.optimize import brentq
Tm = lambda P: brentq(lambda T: float(melting_pressure_Ih(T)) - P, 251.2, 273.16)
Ps = [0.1, 25, 50, 75, 100]; out = {"Tm_K": {str(P): Tm(P) for P in Ps}}
Tf = np.arange(255.0, 300.1, 5.0); below = {str(P): [float(T) for T in Tf if T < Tm(P)] for P in Ps}
out["fit_grid_below_melting"] = below; out["fit_grid_below_count"] = int(sum(len(v) for v in below.values())); out["fit_grid_total"] = int(len(Tf) * len(Ps))
Pt = np.array(common.PRESSURES_TMD); tm = np.array([Tm(max(p, 0.1)) for p in Pt]); tmd = np.array([common.iapws_tmd(p) for p in Pt])
out["tmd_points_below_melting"] = int(np.sum(tmd < tm)); out["tmd_total"] = int(len(Pt)); out["tmd_minus_Tm_K"] = {str(p): float(a - b) for p, a, b in zip(Pt, tmd, tm)}
Tg, Pg = np.meshgrid(np.linspace(200, 320, 241), np.linspace(0, 100, 101), indexing="ij"); Tmg = np.array([Tm(max(p, 0.1)) for p in Pg[0]])
sup = Tg < Tmg[None, :]; out["stability_grid_total"] = int(Tg.size); out["stability_grid_supercooled_fraction"] = float(np.mean(sup))
out["stability_grid_stable_liquid_points"] = int(np.sum(~sup))
for ref_T, P in ((229.0, 0.1), (227.0, 13.0), (223.0, 50.0)): out.setdefault("reference_temps_vs_Tm", []).append(dict(P=P, T_ref=ref_T, Tm=Tm(P), depth_K=Tm(P) - ref_T))
json.dump(out, open(sys.argv[2], "w"), indent=1); print(json.dumps({k: out[k] for k in ("Tm_K", "fit_grid_below_count", "fit_grid_total", "tmd_points_below_melting", "tmd_total", "stability_grid_supercooled_fraction", "stability_grid_stable_liquid_points")}, indent=1)); print(below)
