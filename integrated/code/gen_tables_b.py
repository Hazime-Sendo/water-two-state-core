import sys, json, numpy as np
W, EV = sys.argv[1], sys.argv[2]; P = W + "/manuscript_integrated/parts/"
r = json.load(open(EV)); best = {k: min(v, key=lambda e: e["J_obj"]) for k, v in r.items() if k != "A_baseline"}; A = r["A_baseline"]
cols = [("A", A, None), ("B (S)", best.get("B_S"), "B_S"), ("C (S)", best.get("C_S"), "C_S"), ("B (SR)", best.get("B_SR"), "B_SR"), ("C (SR)", best.get("C_SR"), "C_SR")]
f = lambda v, d=2: "--" if v is None or (isinstance(v, float) and not np.isfinite(v)) else ("%.*f" % (d, v))
def row(label, fn): return label + " & " + " & ".join(fn(n, d) for n, d, _ in cols) + r" \\"
def sr(d, k): return f(d["stable_rms_pct"][k], 2) if d and d.get("stable_rms_pct") else "--"
rows = [
 row("Free parameters", lambda n, d: {"A": "10 (+4 inert)", "B (S)": "9", "C (S)": "10", "B (SR)": "9", "C (SR)": "10"}[n]),
 row("Maxwell / Hessian identity", lambda n, d: "no" if n == "A" else "yes"),
 row(r"Fitted $J$ (J\,mol$^{-1}$)", lambda n, d: "--" if n == "A" or "B" in n else f(d["theta"]["J"], 0)),
 row(r"Objective value (own configuration)", lambda n, d: "--" if n == "A" else f(d["J_obj"], 1)),
 row(r"Stable-region RMS: $\rho$ (\%)", lambda n, d: sr(d, "rho")),
 row(r"\phantom{Stable-region RMS: }$C_p$ (\%)", lambda n, d: sr(d, "cp")),
 row(r"\phantom{Stable-region RMS: }$\kappa_T$ (\%)", lambda n, d: sr(d, "kT")),
 row(r"\phantom{Stable-region RMS: }$w$ (\%)", lambda n, d: sr(d, "w")),
 row(r"TMD RMS (K)", lambda n, d: f(d["tmd_rms"], 3)),
 row(r"Widom diff.\ 0.1 / 13 / 50 MPa (K)", lambda n, d: "/".join(f(x, 1) for x in d["widom_diff"])),
 row(r"$\kappa_T$ max at 0.1 / 100 MPa (K)", lambda n, d: f(d["lines"]["0.1"][1], 1) + " / " + f(d["lines"]["100"][1], 1)),
 row(r"$C_p$ max at 0.1 / 100 MPa (K)", lambda n, d: f(d["lines"]["0.1"][2], 1) + " / " + f(d["lines"]["100"][2], 1)),
 row(r"$c$ min at 0.1 / 100 MPa (K)", lambda n, d: f(d["lines"]["0.1"][3], 1) + " / " + f(d["lines"]["100"][3], 1)),
 row(r"Non-positive $\kappa_T$, $C_p$, $\kappa_S$ (grid points)", lambda n, d: "/".join(str(int(x)) for x in d["nonpos_kT_Cp_kS_N"][:3])),
 row(r"Stationary points of $G(x)$ (max.\ on grid)", lambda n, d: "--" if n == "A" else str(d["convexity"]["max_stationary_points"])),
 row(r"Reference temperatures", lambda n, d: {"A": "in-sample", "B (S)": "out-of-sample", "C (S)": "out-of-sample", "B (SR)": "in-sample", "C (SR)": "in-sample"}[n]),
]
open(P + "tab_compare.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Three-model comparison. A: phenomenological model (published parameters). B: ideal-mixing consistent model. C: consistent model with the single added term $Jx(1-x)$. (S): fitted to IAPWS-95 stable-region data (255--300~K, 0.1--100~MPa; $\rho$, $C_p$, $\kappa_T$, $w$) and the density-maximum line; the anomaly lines and the reference temperatures are then out-of-sample. (SR): additionally fitted to the three reference temperatures (in-sample). The reference temperatures were also used in the optimisation of Model~A (Sec.~\ref{sec:params}). `--' means not defined (no interior maximum found in the search window or not applicable). The sound-speed deviation of A excludes points with $\kappa_S\le0$. Best of the listed optimiser starts is shown (Sec.~\ref{sec:compare}).}
\label{tab:compare}
\small
\resizebox{\textwidth}{!}{\begin{tabular}{lccccc}
\toprule
 & A & B (S) & C (S) & B (SR) & C (SR) \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}}
\end{table}
""")
print("\n".join(rows))
