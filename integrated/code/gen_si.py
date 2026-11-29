import sys, json, numpy as np
W = sys.argv[1]; r = json.load(open(W + "/results/eval_abc.json")); g = json.load(open(W + "/results/wr02_05.json")); c = json.load(open(W + "/results/certify_baseline.json"))
best = {k: min(v, key=lambda e: e["J_obj"]) for k, v in r.items() if k != "A_baseline"}
NAMES = ["dH0", "dS0", "dCp0", "aL", "aH", "kL1", "kL2", "kH1", "kH2", "J"]; sym = {"dH0": r"$\Delta H_0$ (J/mol)", "dS0": r"$\Delta S_0$ (J/mol/K)", "dCp0": r"$\Delta C_{p0}$ (J/mol/K)", "aL": "$a_L$ (1/K)", "aH": "$a_H$ (1/K)", "kL1": r"$\kappa_{T,L}$ (1/MPa)", "kL2": r"$\kappa_{T2,L}$ (1/MPa$^2$)", "kH1": r"$\kappa_{T,H}$ (1/MPa)", "kH2": r"$\kappa_{T2,H}$ (1/MPa$^2$)", "J": "$J$ (J/mol)"}
par = "\n".join("%s & %s \\\\" % (sym[n], " & ".join(("%.5g" % best[k]["theta"][n]) for k in ("B_S", "C_S", "B_SR", "C_SR"))) for n in NAMES)
# run records
rec = []
for k in ("B_S", "C_S", "B_SR", "C_SR"):
    for e in r[k]: rec.append("%s & %d & %.2f & %.0f & %s \\\\" % (k.replace("_", " "), e["seed"], e["J_obj"], e["theta"]["J"], "/".join("--" if not np.isfinite(x) else "%.1f" % x for x in e["widom_diff"])))
lines = []
for P in ("0.1", "25", "50", "75", "100"):
    a = r["A_baseline"]["lines"][P]; cc = best["C_S"]["lines"][P]
    lines.append("%s & %s & %s \\\\" % (P, " / ".join("%.1f" % x for x in a), " / ".join("%.1f" % x for x in cc)))
sv = "\n".join("%s & %s \\\\" % (k, ", ".join("%.3g" % x for x in v)) for k, v in g["WR04_svd"].items())
tex = r"""\documentclass[11pt]{article}
\usepackage[margin=2.2cm]{geometry}\usepackage{amsmath,amssymb,booktabs,graphicx,url}\usepackage[hidelinks]{hyperref}
\title{Supplementary Information\\ Water Anomalies Across 0--100~MPa: Phenomenological Unification, Thermodynamic Structure, and Model Limits}
\author{Hazime Sendo}\date{Submission-preparation copy (publication on hold)}
\begin{document}\maketitle
\section*{S1. Derivations}
\paragraph{Stability identity.} For a Gibbs energy $G(T,P)$: $G_{TT}=-C_p/T$, $G_{PP}=-V\kappa_T$, $G_{TP}=V\alpha_p$. Hence $G_{TT}G_{PP}-G_{TP}^2=(VC_p\kappa_T)/T-V^2\alpha_p^2=\dfrac{VC_p}{T}\left(\kappa_T-\dfrac{TV\alpha_p^2}{C_p}\right)=\dfrac{VC_p\kappa_S}{T}$. For $V>0,C_p>0$: $\kappa_S=0\Leftrightarrow\det H=0$.
\paragraph{Envelope formulas.} With $G_{\mathrm{eq}}(T,P)=G(T,P,x^\ast)$, $G_x(x^\ast)=0$: $\partial_a G_{\mathrm{eq}}=G_a$, and differentiating $G_x(T,P,x^\ast(T,P))=0$ gives $\partial_a x^\ast=-G_{xa}/G_{xx}$, so $\partial_a\partial_b G_{\mathrm{eq}}=G_{ab}-G_{xa}G_{xb}/G_{xx}$ (main text Eq.~(G2)).
\paragraph{Convexity.} $G_{xx}=RT/[x(1-x)]-2J\ge4RT-2J$ because $x(1-x)\le1/4$; thus $G(x)$ is strictly convex for $J<2RT$.
\paragraph{Anomaly-line geometry.} $F(T_i(P),P)=0\Rightarrow F_TT_i'+F_P=0$; differentiating again, $F_TT_i''+F_{TT}T_i'^2+2F_{TP}T_i'+F_{PP}=0$ (main text Eq.~(Tpp)).
\paragraph{Fisher metric.} $g_{\mu\nu}=\partial_\mu x\,\partial_\nu x/[x(1-x)]=v_\mu v_\nu$ with $v=\nabla_\theta x/\sqrt{x(1-x)}$: an outer product, rank $\le1$, $\det=0$ for any dimension $\ge2$. Scope: a metric built from the scalar state variable $x(T,P)$ only.
\section*{S2. Fitted parameters of Models B and C (best optimiser start of each configuration)}
\begin{tabular}{lcccc}\toprule & B (S) & C (S) & B (SR) & C (SR)\\\midrule """ + par + r""" \\\bottomrule\end{tabular}
\section*{S3. Optimiser starts and seed correspondence}
\small Earlier stages (separate experiments): Model~B, density-maximum line only: 10 runs, seeds 100--109 (\texttt{results/consistent\_fits\_TMDonly.json}); Model~B, stable-region data + TMD: 6 runs, seeds 200--205, all objective 348.5 (\texttt{consistent\_fits\_stable.json}); Model~B joint fit with reference temperatures: 4 runs, seeds 300--303, unconverged (objective $5\times10^4$--$1.7\times10^5$; \texttt{consistent\_fits\_joint.json}). Present comparison (\texttt{abc\_*.json}); ``seed'' is the index of the start within a configuration. Widom differences in K (0.1/13/50~MPa).\\[2pt]
\begin{tabular}{lcccc}\toprule Config. & start index & objective & $J$ & Widom diff.\\\midrule """ + "\n".join(rec) + r"""\\\bottomrule\end{tabular}
Starts: B(S) one (the earlier optimum re-polished); C(S) $J_0=-1500,0,800,1800,2600$; B(SR) and C(SR) as stated in the main text (index 0 of C(SR) is the (S) optimum). A one-start entry with objective $10^9$ means an infeasible start (no interior Widom maximum).
\section*{S4. Line temperatures (K) at five pressures: sound-speed min is last}
\begin{tabular}{lcc}\toprule $P$ (MPa) & Model A: $T_{\mathrm{MD}}$ / $\kappa_T$ / $C_p$ / $c$ & Model C (S): same order\\\midrule """ + "\n".join(lines) + r"""\\\bottomrule\end{tabular}
\section*{S5. Singular values of the sensitivity matrix (K per unit relative change)}
\small\begin{tabular}{ll}\toprule Set & singular values\\\midrule """ + sv + r"""\\\bottomrule\end{tabular}
\section*{S6. Interval-certification record}
\small Tool: python-flint (arb/arb\_series), 160-bit precision, mean-value enclosures of $f'$ and $f''$; scripts \texttt{code/certify\_baseline.py}; results \texttt{results/certify\_baseline.json} (20 entries: bracket, width $1.2\times10^{-5}$~K, flags). Scope: the 20 brackets only.
\section*{S7. Execution record}
\small New runs in this environment (Python 3.13.18, Linux 6.18, packages in \texttt{ENVIRONMENT.txt}); no rerun in a different environment and no independent implementation. All files with SHA-256 are listed in \texttt{SHA256SUMS.txt} of the package.
\end{document}
"""
open(W + "/manuscript_integrated/supplementary_information.tex", "w").write(tex); print("ok")
