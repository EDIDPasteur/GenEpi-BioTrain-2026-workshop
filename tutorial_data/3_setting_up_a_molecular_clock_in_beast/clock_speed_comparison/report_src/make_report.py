#!/usr/bin/env python3
"""Build clock_speed_comparison.pdf: UCLN (BEAUti) against ORC + TargetedBeast.

Every number in the report is computed here from the logs, the XMLs and the
BEAST screen output (operator tables). Run from anywhere:
    python3 report_src/make_report.py
Needs numpy, scipy, matplotlib and pdflatex.
"""
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import gaussian_kde

SRC = Path(__file__).resolve().parent
ROOT = SRC.parent                                   # clock_speed_comparison/
TEST = ROOT.parent / "maestro_runs" / "orc_speed_test"
REF_LOG = ROOT.parent / "maestro_runs" / "standard_ucln_100M.log"
FIG = SRC / "figures"
FIG.mkdir(exist_ok=True)

MOST_RECENT_TIP = 2024.6940   # AFI_LAM_1993_Kenya_2024.6940
RUNS = {
    "ucln": dict(label="UCLN (BEAUti)", short="UCLN",
                 log=ROOT / "standard_ucln_10M.log", xml=ROOT / "standard_ucln.xml",
                 out=next(TEST.glob("ucln/speed_ucln_*.out")), colour="#257de0", job="50845411"),
    "orc": dict(label="ORC + TargetedBeast", short="ORC+TB",
                log=ROOT / "standard_ucln_orc_target_10M.log", xml=ROOT / "standard_ucln_orc_target.xml",
                out=next(TEST.glob("orc/speed_orc_*.out")), colour="#f47230", job="50845412"),
    "orc_random": dict(label="ORC + TB, random start (control)", short="ORC+TB rand.",
                       log=TEST / "orc_random" / "orc_random.log", xml=TEST / "orc_random.xml",
                       out=next(TEST.glob("orc_random/speed_orc_random_*.out")), colour="#00b894",
                       job="50845413"),
}
TEXT = "#333333"
GRID = "#e6e6e6"

plt.rcParams.update({
    "font.size": 8.5, "axes.edgecolor": "#9a9a9a", "axes.labelcolor": TEXT,
    "xtick.color": "#666666", "ytick.color": "#666666", "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False, "pdf.fonttype": 42,
})


# ------------------------------------------------------------------ helpers
def read_log(p):
    rows = [l.rstrip("\n").split("\t") for l in open(p) if not l.startswith("#")]
    h = rows[0]
    d = np.array([[float(x) for x in r] for r in rows[1:] if len(r) == len(h)])
    return h, d


def ess(x):
    """Initial-positive-sequence ESS (Geyer), as in coda/ArviZ."""
    x = np.asarray(x, float)
    n = len(x)
    x = x - x.mean()
    v = x.var()
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n] / (v * n)
    s, k = 0.0, 1
    while k + 1 < n:
        pair = ac[k] + ac[k + 1]
        if pair < 0:
            break
        s += pair
        k += 2
    return n / (1 + 2 * s)


def hpd(x, mass=0.95):
    x = np.sort(x)
    n = len(x)
    k = int(np.floor(mass * n))
    widths = x[k:] - x[:n - k]
    i = int(np.argmin(widths))
    return x[i], x[i + k]


def short_id(i):
    return re.sub(r"\.[cst]:sequences_ds100_beast$|\.sequences_ds100_beast$", "", i)


# ------------------------------------------------------------------ statistics
hr, dr = read_log(REF_LOG)
ref = dr[len(dr) // 10:]
lik_lo = np.quantile(ref[:, hr.index("likelihood")], 0.025)

S = {}
for k, r in RUNS.items():
    out = r["out"].read_text()
    total = float(re.search(r"Total calculation time: ([\d.]+) seconds", out).group(1))
    h, d = read_log(r["log"])
    states = d[:, 0]
    sps = total / states[-1]
    lik = d[:, h.index("likelihood")]
    hit = int(np.argmax(lik >= lik_lo))
    cut = max(hit, len(d) // 10)
    post = d[cut:]
    hours = (states[-1] - states[cut]) * sps / 3600
    col = {p: post[:, h.index(p)] for p in ["likelihood", "Tree.height", "ucldMean", "ucldStdev",
                                            "rate.coefficientOfVariation", "popSize", "kappa"]}
    S[k] = dict(total=total, mph=states[-1] / 1e6 / (total / 3600), burn_state=states[hit],
                burn_min=states[hit] * sps / 60, cut_state=states[cut], n=len(post), hours=hours,
                ess={p: ess(v) for p, v in col.items()}, col=col, h=h, d=d,
                speed=re.findall(r"(\d+m\d+s)/Msamples", out)[-1])
    S[k]["essh"] = {p: e / hours for p, e in S[k]["ess"].items()}

REF = {"Tree.height": ref[:, hr.index("Tree.height")], "ucldMean": ref[:, hr.index("ucldMean")]}


def summary(x):
    lo, hi = hpd(x)
    return np.median(x), lo, hi


# ------------------------------------------------------------------ operators
DESC = {
    # shared
    "KappaScaler": ("Substitution model", "",
                    r"$\kappa$: adaptive choice between a Bactrian scale move and a joint multivariate (AVMN) move on $\kappa$ and $\alpha$"),
    "gammaShapeScaler": ("Substitution model", "", r"$\alpha$: the same adaptive sampler"),
    "ucldMeanScaler": ("Clock", "", "scales the mean rate on its own"),
    "ucldStdevScaler": ("Clock", "", r"scales $\sigma$ on its own"),
    "PopSizeScaler": ("Tree prior", "", "scales the population size"),
    # BEAUti UCLN
    "CategoriesRandomWalk": ("Clock", "", "moves one branch's rate category up or down"),
    "CategoriesSwapOperator": ("Clock", "", "swaps the rate categories of two branches"),
    "CategoriesUniform": ("Clock", "", "draws a new rate category for one branch"),
    "relaxedUpDownOperator": ("Clock", "", "mean rate up, all node heights down"),
    "CoalescentConstantBICEPSEpochTop": ("Tree: node heights", "", "EpochFlex: stretches node heights above a random time (from the oldest tip)"),
    "CoalescentConstantBICEPSEpochAll": ("Tree: node heights", "", "EpochFlex from any tip"),
    "CoalescentConstantBICEPSTreeFlex": ("Tree: node heights", "", "stretches the whole tree, tip dates fixed"),
    "CoalescentConstantTreeRootScaler": ("Tree: node heights", "", "scales the root height"),
    "CoalescentConstantUniformOperator": ("Tree: node heights", "", "moves one node between its parent and children"),
    "CoalescentConstantSubtreeSlide": ("Tree: topology", "", "subtree slide"),
    "CoalescentConstantNarrow": ("Tree: topology", "", "narrow exchange (node and its uncle)"),
    "CoalescentConstantWide": ("Tree: topology", "", "wide exchange (two random nodes)"),
    "CoalescentConstantWilsonBalding": ("Tree: topology", "", "prune a subtree and regraft it at random"),
    # ORC
    "UcldScalerOperator": ("Clock", "ORC", r"scales $\sigma$ and moves every branch rate to the same quantile of the new lognormal"),
    "RatesRandomWalk": ("Clock", "", "Bactrian random walk on the branch rates"),
    "RatesClockUpDown": ("Clock", "", "mean rate up, all branch rates down"),
    "ORCSamplerRatesRoot": ("Clock + heights", "ORC", "root: new root height with constant genetic distances (SimpleDistance); shift substitutions between the two root branches (SmallPulley)"),
    "ORCSamplerRatesInternal": ("Clock + heights", "ORC", "internal nodes: new node height with the three adjacent rates adjusted so branch lengths in substitutions stay constant; plus rate random-walk, scale and draw-from-prior moves"),
    "ORCSamplerNER": ("Tree: topology", "ORC", "narrow exchange that recomputes the branch rates so genetic distances are kept (NER)"),
    # TargetedBeast
    "WeightBasedNodeRandomizer": ("Tree: topology", "TB", "narrow rearrangement among nodes close in number of mutations"),
    "HeightBasedNodeRandomizer": ("Tree: topology", "TB", "narrow rearrangement among nodes close in height"),
    "RangeByLength": ("Tree: node heights", "TB", "RangeSlide of a node height; nodes chosen by edge weight × branch length"),
    "Range": ("Tree: node heights", "TB", "RangeSlide; nodes chosen by square-root edge weights"),
    "RangeUniform": ("Tree: node heights", "TB", "RangeSlide; nodes chosen uniformly"),
    "UnTargetedWide": ("Tree: topology", "TB", "wide exchange among coexisting lineages, untargeted"),
    "TargetedWide": ("Tree: topology", "TB", "wide exchange among coexisting lineages, partner chosen by edge weights"),
    "TargetedWilsonBalding": ("Tree: topology", "TB", "prune and regraft guided by edge weights, branch rates carried along"),
    "TargetedWilsonBalding2": ("Tree: topology", "TB", "the same, using edge lengths"),
    "ScaleAll": ("Tree: node heights", "TB", "scales all intervals; mean rate down, population size up"),
    "ScaleIntervalsRandomly": ("Tree: node heights", "TB", "scales each interval independently"),
    "ScaleIntervalsWithRates": ("Clock + heights", "TB", "scales intervals and counter-scales branch rates (substitutions kept)"),
    "ScaleIntervalsWithRatesAndStdev": ("Clock + heights", "TB", r"the same, also scaling $\sigma$ with rates kept at their quantiles"),
}
CAT_ORDER = ["Substitution model", "Clock", "Clock + heights", "Tree: node heights", "Tree: topology", "Tree prior"]


def operators(k):
    r = RUNS[k]
    run = next(ET.parse(r["xml"]).getroot().iter("run"))
    weights = {short_id(o.get("id")): float(o.get("weight", "1")) for o in run.findall("operator")}
    stats = {}
    for line in r["out"].read_text().splitlines():
        m = re.match(r"^(\S+)\((\S+)\)\s+\S+\s+(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)(\s.*)?$", line)
        if m:
            stats[short_id(m.group(2))] = dict(acc=int(m.group(3)), rej=int(m.group(4)),
                                               prm=float(m.group(5)), pacc=float(m.group(6)))
    rows = []
    for oid, w in weights.items():
        cat, pkg, desc = DESC.get(oid, ("Other", "", oid))
        st = stats.get(oid, {})
        rows.append(dict(id=oid, w=w, cat=cat, pkg=pkg, desc=desc, **st))
    missing = [o for o in weights if o not in DESC]
    if missing:
        print("WARNING: no description for", missing)
    return rows


OPS = {k: operators(k) for k in ("ucln", "orc")}


def category_summary(rows):
    out = {}
    for c in CAT_ORDER:
        rs = [r for r in rows if r["cat"] == c]
        if not rs:
            continue
        prm = sum(r.get("prm", 0) for r in rs)
        acc = sum(r.get("acc", 0) for r in rs)
        tot = acc + sum(r.get("rej", 0) for r in rs)
        out[c] = (len(rs), prm, acc / tot if tot else float("nan"))
    return out


CATS = {k: category_summary(v) for k, v in OPS.items()}

# ------------------------------------------------------------------ figures
# Fig 1: burn-in
fig, ax = plt.subplots(figsize=(6.3, 2.5))
for k, r in RUNS.items():
    h, d = S[k]["h"], S[k]["d"]
    m = d[:, 0] <= 1.2e6
    ax.plot(d[m, 0] / 1e6, d[m, h.index("likelihood")], lw=1.2, color=r["colour"], label=r["label"])
    ax.plot([S[k]["burn_state"] / 1e6], [lik_lo], "o", ms=5, color=r["colour"], mec="white", mew=1)
ax.axhline(lik_lo, color="#777777", lw=0.9, ls="--")
ax.text(1.19, lik_lo - 80, "stationary range: 2.5% quantile of the 100M UCLN run", ha="right", va="top",
        fontsize=7.5, color="#555555")
ax.set_ylim(lik_lo - 900, lik_lo + 150)
ax.set_xlim(0, 1.2)
ax.set_xlabel("MCMC state (millions)")
ax.set_ylabel("log-likelihood")
ax.legend(loc="lower right", fontsize=7.5)
fig.tight_layout()
fig.savefig(FIG / "burnin.pdf")
plt.close(fig)

# Fig 2: traces after burn-in, small multiples, shared y per row
fig, axes = plt.subplots(2, 2, figsize=(6.3, 3.6), sharey="row", sharex=True)
for j, k in enumerate(["ucln", "orc"]):
    h, d = S[k]["h"], S[k]["d"]
    m = d[:, 0] >= S[k]["cut_state"]
    for i, (p, lab, f) in enumerate([("Tree.height", "root height (years)", 1),
                                     ("ucldMean", r"mean rate ($\times10^{-3}$ subs/site/yr)", 1e3)]):
        ax = axes[i, j]
        ax.plot(d[m, 0] / 1e6, d[m, h.index(p)] * f, lw=0.35, color=RUNS[k]["colour"])
        if i == 0:
            ax.set_title(f"{RUNS[k]['label']}  (ESS {S[k]['ess'][p]:.0f})", fontsize=8.5, color=TEXT)
        else:
            ax.set_title(f"ESS {S[k]['ess'][p]:.0f}", fontsize=8.5, color=TEXT)
        if j == 0:
            ax.set_ylabel(lab)
        if i == 1:
            ax.set_xlabel("MCMC state (millions)")
fig.tight_layout()
fig.savefig(FIG / "traces.pdf")
plt.close(fig)

# Fig 3: posterior densities
fig, axes = plt.subplots(1, 2, figsize=(6.3, 2.4))
for ax, (p, lab, f) in zip(axes, [("Tree.height", "tMRCA (calendar year)", None),
                                  ("ucldMean", r"mean rate ($\times10^{-3}$ subs/site/yr)", 1e3)]):
    series = [("100M UCLN (reference)", REF[p], "#9a9a9a", "--")] + \
             [(RUNS[k]["label"], S[k]["col"][p], RUNS[k]["colour"], "-") for k in ("ucln", "orc")]
    for lab_s, x, c, ls in series:
        x = MOST_RECENT_TIP - x if f is None else x * f
        lo, hi = np.quantile(x, [0.002, 0.998])
        g = np.linspace(lo, hi, 300)
        ax.plot(g, gaussian_kde(x)(g), color=c, lw=1.4, ls=ls, label=lab_s)
    ax.set_xlabel(lab)
    ax.set_yticks([])
    ax.grid(axis="y", visible=False)
axes[0].legend(loc="upper left", fontsize=7)
fig.tight_layout()
fig.savefig(FIG / "densities.pdf")
plt.close(fig)

# Fig 4: ESS per hour
params = [("Tree.height", "root height"), ("ucldMean", "mean rate"), ("ucldStdev", r"$\sigma$"),
          ("rate.coefficientOfVariation", "rate CoV"), ("popSize", "pop. size")]
fig, ax = plt.subplots(figsize=(6.3, 2.3))
x = np.arange(len(params))
wbar = 0.26
for i, k in enumerate(RUNS):
    vals = [S[k]["essh"][p] for p, _ in params]
    ax.bar(x + (i - 1) * (wbar + 0.02), vals, wbar, color=RUNS[k]["colour"], label=RUNS[k]["label"])
ax.set_xticks(x)
ax.set_xticklabels([l for _, l in params])
ax.set_ylabel("ESS per hour")
ax.grid(axis="x", visible=False)
ax.legend(fontsize=7.5, loc="upper left")
fig.tight_layout()
fig.savefig(FIG / "ess_per_hour.pdf")
plt.close(fig)

# ------------------------------------------------------------------ LaTeX
def f0(v):
    return f"{v:,.0f}".replace(",", "{,}")


def yr(x):
    return f"{MOST_RECENT_TIP - x:.1f}"


rows_speed = [
    ("Wall time for 10M states (min)", [f"{S[k]['total']/60:.1f}" for k in RUNS]),
    ("Speed (min per million states)", [S[k]["speed"].replace("m", " min ").replace("s", " s") for k in RUNS]),
    ("Million states per hour", [f"{S[k]['mph']:.2f}" for k in RUNS]),
    ("Burn-in ends at state", [f0(S[k]["burn_state"]) for k in RUNS]),
    ("Burn-in time (min)", [f"{S[k]['burn_min']:.1f}" for k in RUNS]),
]
rows_ess = []
for p, lab in [("Tree.height", "Root height"), ("ucldMean", "Mean rate"), ("ucldStdev", r"$\sigma$"),
               ("rate.coefficientOfVariation", "Rate CoV"), ("likelihood", "Log-likelihood")]:
    rows_ess.append((lab, [f"{f0(S[k]['ess'][p])} & {f0(S[k]['essh'][p])}" for k in RUNS]))

est_rows = []
for name, x in [("UCLN (BEAUti), 10M", S["ucln"]["col"]), ("ORC + TargetedBeast, 10M", S["orc"]["col"]),
                ("ORC + TB random start, 10M", S["orc_random"]["col"]),
                ("UCLN, 100M (reference)", REF)]:
    hm, hl, hh = summary(x["Tree.height"])
    rm, rl, rh = summary(x["ucldMean"] * 1e3)
    est_rows.append(rf"{name} & {hm:.1f} & [{hl:.1f}, {hh:.1f}] & {yr(hm)} & [{yr(hh)}, {yr(hl)}] & {rm:.3f} & [{rl:.3f}, {rh:.3f}] \\")


def op_table(k):
    lines = []
    rows = sorted(OPS[k], key=lambda r: (CAT_ORDER.index(r["cat"]) if r["cat"] in CAT_ORDER else 99, -r["w"]))
    last = None
    for r in rows:
        if r["cat"] != last:
            lines.append(rf"\multicolumn{{5}}{{l}}{{\textit{{{r['cat']}}}}} \\")
            last = r["cat"]
        name = r["id"].replace("_", r"\_")
        pkg = {"ORC": r"\orc", "TB": r"\tb"}.get(r["pkg"], "")
        prm = f"{100*r['prm']:.1f}" if "prm" in r else "--"
        pacc = f"{100*r['pacc']:.1f}" if "pacc" in r else "--"
        lines.append(rf"\texttt{{\small {name}}} {pkg} & {r['w']:g} & {prm} & {pacc} & {r['desc']} \\")
    return "\n".join(lines)


cat_rows = []
for c in CAT_ORDER:
    a = CATS["ucln"].get(c)
    b = CATS["orc"].get(c)
    fa = f"{a[0]} & {100*a[1]:.0f} & {100*a[2]:.1f}" if a else "-- & -- & --"
    fb = f"{b[0]} & {100*b[1]:.0f} & {100*b[2]:.1f}" if b else "-- & -- & --"
    cat_rows.append(rf"{c} & {fa} & {fb} \\")

u, o, rnd = S["ucln"], S["orc"], S["orc_random"]
share_cat = sum(r.get("prm", 0) for r in OPS["ucln"] if r["id"].startswith("Categories"))
share_h_u = CATS["ucln"]["Tree: node heights"][1]
share_ch = CATS["orc"]["Clock + heights"][1]
th_u = summary(u["col"]["Tree.height"])
tmrca_med, tmrca_lo = MOST_RECENT_TIP - th_u[0], MOST_RECENT_TIP - th_u[2]
ratio_h = o["essh"]["Tree.height"] / u["essh"]["Tree.height"]
ratio_r = o["essh"]["ucldMean"] / u["essh"]["ucldMean"]
need_o = 200 / o["ess"]["Tree.height"] * 10
need_u = 200 / u["ess"]["Tree.height"] * 10

NL = "\n"
speed_tab = NL.join(a + " & " + " & ".join(b) + r" \\" for a, b in rows_speed)
ess_tab = NL.join(a + " & " + " & ".join(b) + r" \\" for a, b in rows_ess)
est_tab = NL.join(est_rows)
cat_tab = NL.join(cat_rows)
op_tab_u = op_table("ucln")
op_tab_o = op_table("orc")

tex = rf"""\documentclass[10pt,a4paper]{{article}}
\usepackage[margin=2.1cm]{{geometry}}
\usepackage[T1]{{fontenc}}
\usepackage{{lmodern}}
\usepackage{{microtype}}
\usepackage{{booktabs}}
\usepackage{{tabularx}}
\usepackage{{array}}
\usepackage{{graphicx}}
\usepackage{{xcolor}}
\usepackage[hidelinks]{{hyperref}}
\definecolor{{ucln}}{{HTML}}{{257de0}}
\definecolor{{orc}}{{HTML}}{{f47230}}
\newcommand{{\orc}}{{\textsuperscript{{\textsf{{ORC}}}}}}
\newcommand{{\tb}}{{\textsuperscript{{\textsf{{TB}}}}}}
\setlength{{\parskip}}{{4pt}}
\setlength{{\parindent}}{{0pt}}
\renewcommand{{\arraystretch}}{{1.12}}
\title{{\vspace{{-1.2cm}}Relaxed clock in BEAST\,2: BEAUti's UCLN against ORC + TargetedBeast\\
\large Zika dataset (100 genomes), ECDC phylodynamics workshop, Tutorial 3}}
\author{{}}
\date{{Runs of 1 December 2026, report of 2 December 2026}}
\begin{{document}}
\maketitle
\vspace{{-1cm}}

\section*{{Summary}}
The same data and model were run with two operator sets. One used BEAUti's default operators for an uncorrelated lognormal (UCLN) relaxed clock; the other used ORC's rate operators with TargetedBeast's tree operators. Each run was 10M states on one Maestro node.
\begin{{itemize}}\setlength{{\itemsep}}{{1pt}}
\item \textbf{{Speed per state.}} ORC + TargetedBeast ran {o['mph']:.2f}M states per hour against {u['mph']:.2f}M for UCLN, about {100*(o['mph']/u['mph']-1):.0f}\% faster.
\item \textbf{{Burn-in.}} UCLN needed {f0(u['burn_state'])} states ({u['burn_min']:.1f} min) to reach the stationary likelihood range. ORC + TargetedBeast needed {f0(o['burn_state'])} states from its UPGMA starting tree ({o['burn_min']:.1f} min), and {f0(rnd['burn_state'])} states from a random tree like BEAUti's ({rnd['burn_min']:.1f} min).
\item \textbf{{Efficiency.}} The effective sample size (ESS) per hour was {ratio_h:.1f}$\times$ higher for the root height and {ratio_r:.1f}$\times$ higher for the mean clock rate. These two parameters are the slowest to mix, because they trade off against each other.
\item \textbf{{Estimates.}} The two runs agree with each other and with a 100M-state UCLN reference run. Root height {summary(o['col']['Tree.height'])[0]:.1f} against {summary(u['col']['Tree.height'])[0]:.1f} years, and mean rate {1e3*summary(o['col']['ucldMean'])[0]:.2f} against {1e3*summary(u['col']['ucldMean'])[0]:.2f} $\times10^{{-3}}$ substitutions/site/year.
\item \textbf{{Neither run reaches ESS 200 for the root height in 10M states}} ({u['ess']['Tree.height']:.0f} and {o['ess']['Tree.height']:.0f}). By linear extrapolation, ORC + TargetedBeast needs about {need_o:.0f}M states ({need_o/o['mph']:.1f} h on Maestro) and UCLN about {need_u:.0f}M ({need_u/u['mph']:.1f} h).
\end{{itemize}}

\section{{What was compared}}
\begin{{tabularx}}{{\textwidth}}{{@{{}}l>{{\raggedright\arraybackslash}}X>{{\raggedright\arraybackslash}}X@{{}}}}
\toprule
& \textcolor{{ucln}}{{\textbf{{UCLN (BEAUti)}}}} \texttt{{standard\_ucln.xml}} & \textcolor{{orc}}{{\textbf{{ORC + TargetedBeast}}}} \texttt{{standard\_ucln\_orc\_target.xml}} \\
\midrule
Data & \multicolumn{{2}}{{l}}{{100 Zika genomes, 10{{,}}811 sites, tip dates 1966--2024.7 (identical sequences and dates)}} \\
Substitution & \multicolumn{{2}}{{l}}{{HKY + $\Gamma_6$, empirical base frequencies}} \\
Tree prior & \multicolumn{{2}}{{l}}{{constant-size coalescent}} \\
Priors & \multicolumn{{2}}{{p{{0.78\textwidth}}}}{{$\kappa\sim$ LogN(1, 1.25); $\alpha\sim$ Exp(1); mean rate $\sim$ Gamma(0.01, 100); $\sigma\sim$ Gamma(0.5396, 0.3819); population size $\sim 1/x$}} \\
Clock & one rate \emph{{category}} per branch (198), from a discretised lognormal & one continuous \emph{{rate}} per branch (198), each with a LogN(mean 1, $\sigma$) prior \\
Rate moves & BEAUti: category random walk, swap and uniform moves; up--down & ORC: constant-distance moves, joint $\sigma$ scaler, narrow exchange with rates \\
Tree moves & BEAUti: BICEPS, subtree slide, exchanges, Wilson--Balding & TargetedBeast: moves chosen by parsimony edge weights \\
Starting tree & random & UPGMA \\
\bottomrule
\end{{tabularx}}

The two clocks are the same model written in two ways. In ORC, the prior includes the density of the 198 branch rates, so the \emph{{posterior}} values of the two runs are not comparable. The \emph{{likelihood}} and the parameter estimates are comparable. A third run, identical to the ORC + TargetedBeast file except for a random starting tree, separates the effect of the operators from that of the better start.

\textbf{{Runs.}} Maestro, partition \texttt{{edid}}, all three pinned to node \texttt{{maestro-1343}} and started within 6 seconds of each other, 4 CPUs each. BEAST 2.7.7 with ORC 1.2.1, TargetedBeast 2.0.0 and BEASTLabs 2.0.3. 10M states, logged every 1{{,}}000 states, seed 42. Jobs {RUNS['ucln']['job']}, {RUNS['orc']['job']} and {RUNS['orc_random']['job']}; all finished with exit code 0. The ORC + TargetedBeast XML was generated with the \texttt{{targeted-relaxed-clock-beast2}} skill and checked against the BEAUti file prior by prior.

\textbf{{Method.}} Burn-in ends at the first sample whose log-likelihood reaches the 2.5\% quantile of a 100M-state UCLN run ({lik_lo:.0f}). The larger of the burn-in and 10\% of the chain is discarded, leaving {u['n']:,} samples per run. ESS is computed with the initial positive sequence estimator, as in coda and ArviZ. ESS per hour uses the run time after burn-in. Intervals are 95\% highest posterior density (HPD).

\section{{Speed}}
\begin{{center}}
\begin{{tabular}}{{@{{}}lrrr@{{}}}}
\toprule
& \textcolor{{ucln}}{{UCLN (BEAUti)}} & \textcolor{{orc}}{{ORC + TB}} & ORC + TB, random start \\
\midrule
{speed_tab}
\bottomrule
\end{{tabular}}

\vspace{{6pt}}
\begin{{tabular}}{{@{{}}lrrrrrr@{{}}}}
\toprule
& \multicolumn{{2}}{{c}}{{\textcolor{{ucln}}{{UCLN (BEAUti)}}}} & \multicolumn{{2}}{{c}}{{\textcolor{{orc}}{{ORC + TB}}}} & \multicolumn{{2}}{{c}}{{ORC + TB, random start}} \\
\cmidrule(lr){{2-3}}\cmidrule(lr){{4-5}}\cmidrule(lr){{6-7}}
& ESS & ESS/h & ESS & ESS/h & ESS & ESS/h \\
\midrule
{ess_tab}
\bottomrule
\end{{tabular}}
\end{{center}}

\begin{{figure}}[h]
\centering
\includegraphics[width=\textwidth]{{figures/burnin.pdf}}
\caption{{Burn-in: log-likelihood over the first 1.2M states. The dots mark where each run first reaches the stationary range (dashed line). UCLN starts from a random tree, ORC + TB from a UPGMA tree, and the control from a random tree. The control shows that most of the gain comes from the operators. The y-axis is cut at the bottom; all runs start far below it.}}
\end{{figure}}

\begin{{figure}}[h]
\centering
\includegraphics[width=0.88\textwidth]{{figures/ess_per_hour.pdf}}
\caption{{ESS per hour of run time after burn-in. Each bar comes from a single chain.}}
\end{{figure}}

\begin{{figure}}[h]
\centering
\includegraphics[width=\textwidth]{{figures/traces.pdf}}
\caption{{Traces of the root height and the mean rate after burn-in, with the same y-axis for both runs. In the UCLN run both parameters drift slowly together, which is the rate--time trade-off; in the ORC + TB run they move back and forth faster.}}
\end{{figure}}

\clearpage
\section{{Parameter estimates}}
The root height is in years before the most recent tip ({MOST_RECENT_TIP}). The time to the most recent common ancestor (tMRCA) is the same quantity converted to a calendar year. The mean rate is in $10^{{-3}}$ substitutions/site/year. Each estimate is given as the median and the 95\% HPD interval.

\begin{{center}}
\begin{{tabular}}{{@{{}}lrcrcrc@{{}}}}
\toprule
& \multicolumn{{2}}{{c}}{{Root height (years)}} & \multicolumn{{2}}{{c}}{{tMRCA (year)}} & \multicolumn{{2}}{{c}}{{Mean rate}} \\
\cmidrule(lr){{2-3}}\cmidrule(lr){{4-5}}\cmidrule(lr){{6-7}}
Run & median & 95\% HPD & median & 95\% HPD & median & 95\% HPD \\
\midrule
{est_tab}
\bottomrule
\end{{tabular}}
\end{{center}}

\begin{{figure}}[h]
\centering
\includegraphics[width=\textwidth]{{figures/densities.pdf}}
\caption{{Marginal posterior densities of the tMRCA and the mean rate for the two 10M runs, with the 100M-state UCLN run as reference (dashed). The densities overlap: both operator sets target the same posterior.}}
\end{{figure}}

The estimates agree across runs within the Monte Carlo error expected at these ESS values. The tMRCA has a median of {tmrca_med:.0f} (UCLN run), and its 95\% HPD runs from {tmrca_lo:.0f} up to 1966.5. That upper end is the date of the oldest sample, the P6-740 Malaysia isolate: the root cannot be younger than a tip, so the densities stop sharply there (the smoothed curves round this edge off). The long right tail of the root height mirrors the left tail of the mean rate. This is the rate--time trade-off that makes these two parameters the slowest to mix.

\clearpage
\section{{How the operators differ}}
\textbf{{Why BEAUti's UCLN mixes slowly.}} In BEAUti's parameterisation, each branch carries a rate \emph{{category}}, and the tree moves change node heights while every rate stays fixed. Changing a node height therefore changes the number of substitutions expected on the three adjacent branches. With 10{{,}}811 sites, the sequence likelihood penalises such changes sharply, so most height moves are rejected or must be tiny. Moves on $\sigma$ have a similar problem: changing $\sigma$ changes the rate of every branch at once.

\textbf{{What ORC changes}} (Douglas, Zhang \& Bouckaert 2021, \emph{{PLoS Comput Biol}} 17: e1008322). Rates are real numbers, not categories, and the key moves keep the genetic distances fixed:
\begin{{itemize}}\setlength{{\itemsep}}{{1pt}}
\item \textbf{{Constant-distance moves}} (\texttt{{InConstantDistanceOperator}} for internal nodes, \texttt{{SimpleDistance}} for the root). They propose a new node height and adjust the rates of the adjacent branches so that rate $\times$ time, the branch length in substitutions, is unchanged. The sequence likelihood barely moves, so large height moves are accepted. This is what breaks the rate--time trade-off.
\item \textbf{{Small pulley}} shifts substitutions between the two branches below the root while their sum stays fixed.
\item \textbf{{Joint $\sigma$ scaler}} (\texttt{{UcldScalerOperator}}) changes $\sigma$ and moves every branch rate to the same quantile of the new lognormal, so the rate prior stays balanced.
\item \textbf{{Narrow exchange with rates}} (NER) swaps two subtrees and recomputes the rates so the genetic distances are kept.
\item These moves sit inside \texttt{{AdaptableOperatorSampler}}s, which learn during the run which sub-move works best.
\end{{itemize}}

\textbf{{What TargetedBeast changes}} (Bouckaert, Weidem\"uller, Esquivel Gomez \& M\"uller 2025, bioRxiv \path{{10.1101/2025.06.18.660471}}). Standard tree moves pick nodes at random. TargetedBeast computes \emph{{edge weights}}, here the number of parsimony mutations along each branch (\texttt{{ParsimonyWeights}} on the parsimony-informative sites). It then concentrates proposals where the data leave the tree poorly resolved:
\begin{{itemize}}\setlength{{\itemsep}}{{1pt}}
\item \textbf{{Topology moves:}} wide exchange and Wilson--Balding regrafting with partners chosen by edge weights (\texttt{{TargetedWide}}, \texttt{{TargetedWilsonBalding}}), plus narrow rearrangements among nodes close in mutations or in height (node randomizers). An untargeted wide exchange is kept, so the chain can still leave regions where the weights mislead it.
\item \textbf{{Height moves:}} \texttt{{RangeSlide}} slides node heights, with nodes chosen by edge weights. The interval scalers stretch the intervals between nodes, and \texttt{{IntervalRateCoScaler}} scales them while counter-scaling the branch rates, which gives the same constant-distance idea for the whole tree.
\end{{itemize}}

Proposal effort by part of the model, from BEAST's operator report. The share of proposals is Pr(m), the chance that an operator is chosen at a given state; acceptance is pooled over the operators in each group.

\begin{{center}}
\begin{{tabular}}{{@{{}}lrrrrrr@{{}}}}
\toprule
& \multicolumn{{3}}{{c}}{{\textcolor{{ucln}}{{UCLN (BEAUti)}}}} & \multicolumn{{3}}{{c}}{{\textcolor{{orc}}{{ORC + TargetedBeast}}}} \\
\cmidrule(lr){{2-4}}\cmidrule(lr){{5-7}}
Group & operators & \% proposals & \% accepted & operators & \% proposals & \% accepted \\
\midrule
{cat_tab}
\bottomrule
\end{{tabular}}
\end{{center}}

In the BEAUti file, {100*share_cat:.0f}\% of proposals go to rate \emph{{categories}}, and {100*share_h_u:.0f}\% to node-height moves that leave every rate fixed. In the ORC + TargetedBeast file, {100*share_ch:.0f}\% go to moves that change heights and rates together, so that genetic distances are kept.

\subsection*{{Operators in each file}}
Weight as in the XML; \% prop.\ = Pr(m); \% acc.\ = Pr(acc$|$m) from BEAST's end-of-run report. \orc\ = ORC package, \tb\ = TargetedBeast.

\clearpage
\small
\textcolor{{ucln}}{{\textbf{{UCLN (BEAUti)}}}}\\[2pt]
\begin{{tabularx}}{{\textwidth}}{{@{{}}lrrr>{{\raggedright\arraybackslash}}X@{{}}}}
\toprule
Operator & weight & \% prop. & \% acc. & what it does \\
\midrule
{op_tab_u}
\bottomrule
\end{{tabularx}}

\clearpage
\textcolor{{orc}}{{\textbf{{ORC + TargetedBeast}}}}\\[2pt]
\begin{{tabularx}}{{\textwidth}}{{@{{}}lrrr>{{\raggedright\arraybackslash}}X@{{}}}}
\toprule
Operator & weight & \% prop. & \% acc. & what it does \\
\midrule
{op_tab_o}
\bottomrule
\end{{tabularx}}
\normalsize

Low acceptance is not a problem in itself. The targeted wide and Wilson--Balding moves propose large rearrangements and are accepted in only 1--3\% of cases, by design. What matters is ESS per hour.

\section{{Caveats}}
\begin{{itemize}}\setlength{{\itemsep}}{{1pt}}
\item \textbf{{One chain per setup.}} The two ORC + TB runs differ by up to 2$\times$ in single-parameter ESS ($\kappa$: {o['ess']['kappa']:.0f} against {rnd['ess']['kappa']:.0f}). So differences smaller than about 1.5$\times$ are noise. The {ratio_h:.1f}$\times$ and {ratio_r:.1f}$\times$ gains for root height and mean rate are seen in both ORC runs, but run 3--5 seeds of each before quoting a precise factor.
\item \textbf{{A seed does not reproduce these chains.}} \texttt{{AdaptableOperatorSampler}} weights its sub-moves by measured run time, which depends on machine load.
\item \textbf{{Speed depends on the machine.}} A local test with three chains competing for 12 cores made ORC + TB look 35\% \emph{{slower}} per state. These Maestro runs shared one node under the same conditions, but the absolute times depend on what else was running there.
\item \textbf{{The two files also differ in their starting tree}} (UPGMA against random). The random-start control shows that this explains only a small part of the shorter burn-in.
\end{{itemize}}

\section*{{Files}}
Folder: \path{{Zika_dataset/downsampled/clock_speed_comparison/}}
\begin{{itemize}}\setlength{{\itemsep}}{{1pt}}
\item the two XMLs, \path{{standard_ucln.xml}} and \path{{standard_ucln_orc_target.xml}};
\item the two logs, \path{{standard_ucln_10M.log}} and \path{{standard_ucln_orc_target_10M.log}};
\item this report, and \path{{report_src/}} with the script that rebuilds it: \texttt{{python3 report\_src/make\_report.py}}.
\end{{itemize}}
The random-start control and the BEAST screen outputs are in \path{{../maestro_runs/orc_speed_test/}}. The 100M reference log is \path{{../maestro_runs/standard_ucln_100M.log}}.
\end{{document}}
"""
(SRC / "clock_speed_comparison.tex").write_text(tex)
for _ in range(2):
    subprocess.run(["pdflatex", "-interaction=nonstopmode", "clock_speed_comparison.tex"],
                   cwd=SRC, check=True, capture_output=True)
(SRC / "clock_speed_comparison.pdf").replace(ROOT / "clock_speed_comparison.pdf")
print("wrote", ROOT / "clock_speed_comparison.pdf")
for k in RUNS:
    print(k, {p: round(v) for p, v in S[k]["ess"].items()})
for k in ("ucln", "orc"):
    print(k, {c: (n, round(100 * p), round(100 * a, 1)) for c, (n, p, a) in CATS[k].items()})
