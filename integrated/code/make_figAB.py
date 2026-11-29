"""Figures A (J profile) and B (line crossing/approach structure with crossing sensitivity) from stored results only (no new optimisation)."""
import sys, json, numpy as np
W = sys.argv[1]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False})
q = json.load(open(W + "/results/wc02_profile.json")); r = json.load(open(W + "/results/wc03_crossings.json")); m = r["model_C_S"]; rb = r["robustness_0p5pct_param_perturbation"]
# ---- Fig A
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw=dict(width_ratios=[1.5, 1]))
a = ax[0]
fB = q["J_only_sweep_from_B"]; fC = q["J_only_sweep_from_C"]; pr = q["profile"]
a.semilogy([e["J"] for e in fB], [e["objective"] for e in fB], "s-", color="#c0392b", ms=3, label="from Model B, others fixed")
okC = [e for e in fC if e["objective"] < 1e8]; badC = [e for e in fC if e["objective"] >= 1e8]
a.semilogy([e["J"] for e in okC], [e["objective"] for e in okC], "^-", color="#8e44ad", ms=3, label="from Model C, others fixed")
a.semilogy([e["J"] for e in badC], [3e6] * len(badC), "x", color="#8e44ad", ms=5, label="  positivity violated (plotted at top)")
a.semilogy([e["J"] for e in pr], [e["objective"] for e in pr], "o-", color="#1f4e79", ms=3, label="others re-optimised at each $J$")
a.axvline(2844.8, color="0.6", lw=0.8, ls=":"); a.set_xlabel(r"$J$ (J mol$^{-1}$)"); a.set_ylabel("objective"); a.set_ylim(40, 8e6); a.legend(frameon=False, fontsize=6, loc="lower left", bbox_to_anchor=(0.0, 0.0)); a.set_title("(a) objective vs $J$", fontsize=8)
b = ax[1]; b.plot([e["J"] for e in pr], [e["n_lines_found_0p1"] for e in pr], "o-", color="#1f4e79", ms=3, label="re-optimised")
b.plot([e["J"] for e in fB], [e["n_lines_found_0p1"] for e in fB], "s--", color="#c0392b", ms=3, label="from B")
b.plot([e["J"] for e in fC], [e["n_lines_found_0p1"] for e in fC], "^:", color="#8e44ad", ms=3, label="from C")
b.set_xlabel(r"$J$ (J mol$^{-1}$)"); b.set_ylabel("non-density lines found at 0.1 MPa (max 4)"); b.legend(frameon=False, fontsize=6.5); b.set_title("(b) line generation", fontsize=8)
fig.tight_layout(); fig.savefig(W + "/figures/figA_Jprofile.pdf")
# ---- Fig B
P = np.array(m["P"]); Tcp = np.array(m["T_Cp"]); Tc = np.array(m["T_c"]); Tk = np.array(m["T_kT"])
fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.0), gridspec_kw=dict(width_ratios=[1.35, 1, 0.75]))
a = ax[0]; a.plot(P, Tk, color="#c0392b", label=r"$\kappa_T$ max"); a.plot(P, Tcp, color="#2e8b57", label=r"$C_p$ max"); a.plot(P, Tc, color="#8e44ad", label=r"$c$ min")
a.plot([50.625], [221.504], "ko", ms=4); a.annotate("crossing\n50.6 MPa, 221.5 K\nslopes −0.231 / −0.135 K/MPa", (50.6, 221.5), (58, 226), fontsize=6.5, arrowprops=dict(arrowstyle="-", lw=0.6))
a.set_xlabel("P (MPa)"); a.set_ylabel("T (K)"); a.legend(frameon=False, fontsize=6.5, loc="lower left"); a.set_title("(a) Model C lines", fontsize=8)
b = ax[1]; b.plot(P, Tcp - Tk, color="#2e8b57"); b.set_xlabel("P (MPa)"); b.set_ylabel(r"$T_{C_p}-T_{\kappa_T}$ (K)"); b.set_title("(b) approach: 12.9 → 1.0 K", fontsize=8); b.set_ylim(0, None)
c = ax[2]; c.errorbar([0], [rb["crossing_P_mean"]], yerr=[rb["crossing_P_sd"]], fmt="o", color="k", capsize=3, label="mean ± sd"); c.plot([0, 0], [rb["crossing_P_min"], rb["crossing_P_max"]], "-", color="0.6", lw=3, alpha=0.5, label="range"); c.axhline(50.625, color="#2e8b57", ls=":", lw=0.8)
c.set_xlim(-1, 1); c.set_xticks([]); c.set_ylabel("crossing P (MPa)"); c.set_title("(c) 60 perturbations\n(0.5 %, not refits)", fontsize=8); c.legend(frameon=False, fontsize=6, loc="lower right")
fig.tight_layout(); fig.savefig(W + "/figures/figB_crossing.pdf")
print("ok")
