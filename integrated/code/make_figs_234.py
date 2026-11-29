import sys, json, numpy as np, warnings; warnings.filterwarnings("ignore")
W = sys.argv[1]; sys.path.insert(0, W + "/baseline_frozen/src")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import model_final as b
from iapws import IAPWS95
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})
d = json.load(open(W + "/results/wr02_05.json")); rows = d["WR02"]; C = {"TMD": "#1f4e79", "kT": "#c0392b", "Cp": "#2e8b57", "c": "#8e44ad"}; LAB = {"TMD": "density max", "kT": r"$\kappa_T$ max", "Cp": r"$C_p$ max", "c": "sound-speed min"}
# Fig 2 geometry
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
for k in C:
    r = [x for x in rows if x["line"] == k]; P = [x["P"] for x in r]
    ax[0].plot(P, [x["dTdP_implicit"] for x in r], "o-", color=C[k], label=LAB[k], ms=4); ax[1].plot(P[1:], [x["d2TdP2_implicit"] * 1e3 for x in r][1:], "o-", color=C[k], ms=4)
    ax[0].plot(P, [x["dTdP_tracked"] for x in r], "x", color=C[k], ms=5)
ax[0].set_xlabel("P (MPa)"); ax[0].set_ylabel(r"$dT_i/dP$ (K MPa$^{-1}$)"); ax[0].legend(frameon=False, fontsize=7); ax[0].set_title("(a) slope: implicit (line), root-tracked (x)", fontsize=8)
ax[1].axhline(0, color="gray", lw=.6); ax[1].set_xlabel("P (MPa)"); ax[1].set_ylabel(r"$d^2T_i/dP^2$ ($10^{-3}$ K MPa$^{-2}$)"); ax[1].set_title("(b) curvature (implicit-function formula)", fontsize=8)
fig.tight_layout(); fig.savefig(W + "/figures/fig2_geometry.pdf"); fig.savefig(W + "/figures/fig2_geometry.png", dpi=200); plt.close(fig)
# Fig 3 death line
Ts = np.arange(260, 300.1, 2.0); fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
kSb = [b.kappa_S(T, 100.0) for T in Ts]; kSh = []; kSi = []
for T in Ts:
    s = IAPWS95(T=T, P=100.0); kSi.append(s.kappa - T * s.alfav ** 2 / (s.rho / 1000 * s.cp)); kSh.append(b.kappa_T(T, 100.0) - T * b.alpha(T, 100.0) ** 2 / (b.rho(T, 100.0) * s.cp))
ax[0].plot(Ts, np.array(kSb) * 1e6, "-", color="#c0392b", label="baseline"); ax[0].plot(Ts, np.array(kSh) * 1e6, "--", color="#e67e22", label="baseline $\\kappa_T$,$\\alpha$ + IAPWS-95 $C_p$"); ax[0].plot(Ts, np.array(kSi) * 1e6, "-", color="#1f4e79", label="IAPWS-95")
ax[0].axhline(0, color="gray", lw=.6); ax[0].set_xlabel("T (K)"); ax[0].set_ylabel(r"$\kappa_S$ at 100 MPa ($10^{-6}$ MPa$^{-1}$)"); ax[0].legend(frameon=False, fontsize=6.5); ax[0].set_title("(a) replacing $C_p$ does not remove $\\kappa_S<0$", fontsize=8)
Ps = np.array([0.1, 10, 25, 50, 75, 90, 100.0])
for T, ls in ((260, ":"), (280, "-"), (300, "--")):
    ax[1].plot(Ps, [b.kappa_T(T, P) / IAPWS95(T=T, P=P).kappa for P in Ps], ls, color="#2e8b57", label="%d K" % T)
ax[1].set_yscale("log"); ax[1].set_xlabel("P (MPa)"); ax[1].set_ylabel(r"$\kappa_T$(baseline) / $\kappa_T$(IAPWS-95)"); ax[1].legend(frameon=False, fontsize=7); ax[1].set_title("(b) high-pressure $\\kappa_T$ deficit", fontsize=8)
fig.tight_layout(); fig.savefig(W + "/figures/fig3_deathline.pdf"); fig.savefig(W + "/figures/fig3_deathline.png", dpi=200); plt.close(fig)
# Fig 4 sensitivity SVD
sv = d["WR04_svd"]; fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9)); mk = ["o", "s", "^", "D"]
for (k, s), m_ in zip(sv.items(), mk): ax[0].semilogy(range(1, len(s) + 1), s, m_ + "-", ms=4, label=k)
ax[0].axhline(1e-3 * max(sv["all four lines (20)"]), color="gray", ls="--", lw=.7); ax[0].text(1.1, 1e-3 * max(sv["all four lines (20)"]) * 1.3, "threshold 10$^{-3}$ s$_{max}$", fontsize=6.5)
ax[0].set_xlabel("index"); ax[0].set_ylabel("singular value (K per unit relative change)"); ax[0].legend(frameon=False, fontsize=6.5); ax[0].set_title("(a) normalised sensitivity SVD (10 fitted parameters)", fontsize=8)
n = d["WR04_col_norm_K"]; names = list(n); ax[1].bar(range(len(names)), [n[k] for k in names], color=["#1f4e79"] * 10 + ["#aaaaaa"] * 4); ax[1].set_yscale("log"); ax[1].set_xticks(range(len(names))); ax[1].set_xticklabels(names, rotation=70, fontsize=6.5); ax[1].set_ylabel("column norm (K)"); ax[1].set_title("(b) parameter sensitivity; grey = inert terms", fontsize=8)
fig.tight_layout(); fig.savefig(W + "/figures/fig4_sensitivity.pdf"); fig.savefig(W + "/figures/fig4_sensitivity.png", dpi=200); plt.close(fig)
print("ok")
