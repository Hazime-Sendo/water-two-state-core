import sys, json, numpy as np, warnings; warnings.filterwarnings("ignore")
W, BF = sys.argv[1], sys.argv[2]; sys.path.insert(0, W + "/code"); sys.path.insert(0, BF + "/validation"); sys.path.insert(0, BF + "/src")
import evaluate_models as ev
from model_c import ModelC, NAMES
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
e = min(json.load(open(W + "/results/abc_C_S.json")), key=lambda x: x["J"]); mC = ModelC([e["theta"][n] for n in NAMES]); mA = ev.Base()
Ps = np.arange(0.1, 100.01, 4.0); Ps[0] = 0.1
col = {"TMD": "#1f4e79", "kT": "#c0392b", "Cp": "#2e8b57", "c": "#8e44ad", "W": "#7f7f7f"}; lab = {"TMD": "density max", "kT": r"$\kappa_T$ max", "Cp": r"$C_p$ max", "c": "sound-speed min", "W": r"max $|\partial x/\partial T|$"}
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3), sharey=True); rows = []
for a, (m, t) in zip(ax, ((mA, "(a) Model A (phenomenological)"), (mC, "(b) Model C (consistent, +$J$); reference points out-of-sample"))):
    L = np.array([list(ev.lines(m, P)) + [ev.widom(m, P)] for P in Ps])
    for i, k in enumerate(["TMD", "kT", "Cp", "c", "W"]): a.plot(Ps, L[:, i], "-" if k != "W" else ":", color=col[k], label=lab[k], lw=1.4)
    a.plot([0.1, 13, 50], [229, 227, 223], "ko", ms=4, label="reference temperatures"); a.set_xlabel("P (MPa)"); a.set_title(t, fontsize=8)
    if m is mC: rows = L
ax[0].set_ylabel("T (K)"); ax[0].legend(frameon=False, fontsize=6.5, loc="lower left"); fig.tight_layout(); fig.savefig(W + "/figures/fig5_models.pdf"); fig.savefig(W + "/figures/fig5_models.png", dpi=200)
np.savetxt(W + "/results/lines_modelC_S.csv", np.column_stack([Ps, rows]), delimiter=",", header="P_MPa,T_MD,kT_max,Cp_max,c_min,widom_max", fmt="%.4f")
print(np.round(np.column_stack([Ps, rows])[::4], 2))
