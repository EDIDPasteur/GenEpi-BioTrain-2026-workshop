#!/usr/bin/env python3
"""Bayes factors and migration rates for a BEAST 2 discrete phylogeography (BSSVS) run.

Reads the BEAST 2 XML (for the model: locations, symmetric or not, frequencies, the
Poisson prior on the number of rates, the trait clock) and one or more trace logs, then
writes:

  <out>_routes.csv     every route: posterior inclusion probability, Bayes factor,
                       migration rate (median and 95% HPD given the route is on)
  <out>_report.md      supported routes, diagnostics, units, caveats
  <out>_network.png/.pdf  two-panel network: supported routes (BF) and their rates

Model assumptions (checked against BEAST.base 2.7 and BEAST_CLASSIC 1.6.4 source):
  * SVSGeneralSubstitutionModel. symmetric="true" (default): K(K-1)/2 rates, ordered
    row by row along the upper triangle. symmetric="false": K(K-1) rates, ordered row by
    row skipping the diagonal (BEAST resizes a 15-long parameter to 30 at run time, so the
    dimension in the XML can be wrong; the flag is what counts).
  * Q_ij = mu * r_ij * delta_ij * pi_j / sum_k pi_k sum_{l != k} r_kl delta_kl pi_l
    (frequencies multiplied in, then normalised to one change per unit time), times the
    trait clock rate mu. Branch lengths are in the tree's time units (years if tips are
    dated in years), so rates are location changes per lineage per time unit.
  * BitFlipOperator (uniform="true", the default) and BitFlipBSSVSOperator divide out the
    binomial coefficient, so the prior on N = sum(delta) is the Poisson(lambda) + offset
    given in the XML, truncated at the number of rates M. All rates are exchangeable, so
    the prior inclusion probability of each is E[N] / M.

Usage:
  python3 bssvs_routes.py --xml run.xml --log run.log [run2.log ...] [--burnin 0.1]
                          [--threshold 3] [--out prefix] [--trait geo_location]
                          [--order A,B,C,...] [--no-figure]
"""
import argparse
import math
import os
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np


# ---------------------------------------------------------------------------
# XML
# ---------------------------------------------------------------------------
def strip_partition(s):
    """BEAST 2 logs 'traitClockRate.c:geo_location' as 'traitClockRate.geo_location'."""
    return re.sub(r"\.[a-z]:", ".", s)


def ref(v):
    return v[1:] if v and v.startswith("@") else v


class Model:
    pass


def read_xml(path, trait=None):
    tree = ET.parse(path)
    root = tree.getroot()
    by_id = {}
    parent = {}
    for p in root.iter():
        for c in p:
            parent[c] = p
        if "id" in p.attrib:
            by_id[p.attrib["id"]] = p

    def spec(e):
        return e.attrib.get("spec", "")

    def resolve(e):
        """An element given as <x idref="..."/> or the element itself."""
        if e is None:
            return None
        if "idref" in e.attrib:
            return by_id.get(e.attrib["idref"])
        return e

    def input_of(e, name):
        """Value of input 'name' on element e: attribute (maybe @ref) or child element
        with name="name" or tag == name. Returns (element or None, raw string or None)."""
        if name in e.attrib:
            v = e.attrib[name]
            if v.startswith("@"):
                return by_id.get(v[1:]), None
            return None, v
        for c in e:
            if c.attrib.get("name") == name or c.tag == name:
                return resolve(c), None
        return None, None

    svs = [e for e in root.iter() if "SVSGeneralSubstitutionModel" in spec(e)
           and "Logger" not in spec(e) and "id" in e.attrib]
    if trait:
        svs = [e for e in svs if trait in e.attrib["id"]]
    if not svs:
        sys.exit("No beastclassic SVSGeneralSubstitutionModel found in the XML"
                 + (f" matching trait '{trait}'" if trait else "") + ".")
    if len(svs) > 1:
        ids = ", ".join(e.attrib["id"] for e in svs)
        sys.exit(f"Several SVS models in the XML ({ids}); choose one with --trait.")
    m = Model()
    m.svs = svs[0]
    m.svs_id = m.svs.attrib["id"]
    m.symmetric = m.svs.attrib.get("symmetric", "true").lower() != "false"

    ind_el, _ = input_of(m.svs, "rateIndicator")
    rates_el, _ = input_of(m.svs, "rates")
    m.indicator_id = ind_el.attrib["id"] if ind_el is not None else None
    m.rates_id = rates_el.attrib["id"] if rates_el is not None else None

    # Frequencies
    m.freqs = None
    m.freq_id = None
    f_el, _ = input_of(m.svs, "frequencies")
    if f_el is not None:
        p_el, raw = input_of(f_el, "frequencies")
        if p_el is not None:
            m.freq_id = p_el.attrib.get("id")
            raw = p_el.attrib.get("value", (p_el.text or "").strip())
        if raw:
            m.freqs = [float(x) for x in raw.split()]

    # Data type (location names in state order): the logger's dataType, else the
    # UserDataType in the trait likelihood, else the only UserDataType in the file.
    dt = None
    for e in root.iter():
        if "SVSGeneralSubstitutionModelLogger" in spec(e) and ref(e.attrib.get("model")) == m.svs_id:
            dt = by_id.get(ref(e.attrib.get("dataType", "")))
            m.logger_id = e.attrib.get("id")
    if not hasattr(m, "logger_id"):
        m.logger_id = None

    # Trait likelihood that uses this substitution model
    m.lik = None
    for e in root.iter():
        if "AncestralStateTreeLikelihood" in spec(e) or "TreeLikelihood" in spec(e):
            sm = None
            site, _ = input_of(e, "siteModel")
            if site is not None:
                sm, _ = input_of(site, "substModel")
            if sm is not None and sm.attrib.get("id") == m.svs_id:
                m.lik, m.site = e, site
                break
    if m.lik is None:
        sys.exit(f"Could not find the tree likelihood that uses {m.svs_id}.")
    m.tag = m.lik.attrib.get("tag")
    data_el, _ = input_of(m.lik, "data")
    if dt is None and data_el is not None:
        for e in data_el.iter():
            if "UserDataType" in spec(e):
                dt = resolve(e)
    if dt is None:
        udt = [e for e in root.iter() if "UserDataType" in spec(e) and "id" in e.attrib]
        if len(udt) == 1:
            dt = udt[0]
    if dt is None or "codeMap" not in dt.attrib:
        sys.exit("Could not find the UserDataType codeMap that names the locations.")
    codes = {}
    for item in dt.attrib["codeMap"].split(","):
        if "=" not in item:
            continue
        k, v = item.split("=", 1)
        v = v.split()
        if len(v) == 1 and k.strip() != "?":
            codes[int(v[0])] = k.strip()
    m.states = [codes[i] for i in sorted(codes)]
    m.K = len(m.states)
    m.M = m.K * (m.K - 1) // (2 if m.symmetric else 1)
    if m.freqs is not None and len(m.freqs) == 1:
        m.freqs = m.freqs * m.K

    # Tip counts from the trait set
    m.tips = {s: 0 for s in m.states}
    ts = None
    if data_el is not None:
        for e in data_el.iter():
            if "TraitSet" in spec(e):
                ts = resolve(e)
    if ts is not None:
        txt = ts.attrib.get("value", ts.text or "")
        for item in txt.split(","):
            if "=" in item:
                loc = item.rsplit("=", 1)[1].strip()
                if loc in m.tips:
                    m.tips[loc] += 1

    # Trait clock (strict) and site-model mutation rate
    m.clock_id = None
    m.clock_value = None
    m.clock_spec = None
    brm, _ = input_of(m.lik, "branchRateModel")
    if brm is not None:
        m.clock_spec = spec(brm)
        c_el, raw = input_of(brm, "clock.rate")
        if c_el is not None:
            m.clock_id = c_el.attrib.get("id")
            raw = c_el.attrib.get("value", (c_el.text or "").strip())
        if raw:
            try:
                m.clock_value = float(raw.split()[0])
            except ValueError:
                pass
    m.mut_id, m.mut_value = None, 1.0
    mr_el, raw = input_of(m.site, "mutationRate")
    if mr_el is not None:
        m.mut_id = mr_el.attrib.get("id")
        raw = mr_el.attrib.get("value", (mr_el.text or "").strip())
    if raw:
        m.mut_value = float(raw.split()[0])

    # Poisson prior on sum(indicators)
    m.poisson = None
    for e in root.iter():
        if not spec(e).endswith("Sum"):
            continue
        args = [resolve(c) for c in e if c.tag == "arg" or c.attrib.get("name") == "arg"]
        args += [by_id.get(ref(v)) for k, v in e.attrib.items() if k == "arg"]
        if not any(a is not None and a.attrib.get("id") == m.indicator_id for a in args):
            continue
        # the prior whose x is this Sum (either nested or referenced)
        cands = [parent.get(e)] + [p for p in root.iter() if ref(p.attrib.get("x", "")) == e.attrib.get("id")]
        for pr in cands:
            if pr is None:
                continue
            for d in pr.iter():
                if spec(d).endswith("Poisson"):
                    lam_el, lam_raw = input_of(d, "lambda")
                    if lam_el is not None:
                        lam_raw = lam_el.attrib.get("value", (lam_el.text or "").strip())
                    m.poisson = (float(lam_raw), float(d.attrib.get("offset", 0.0)))
                    break
            if m.poisson:
                break
    return m


# ---------------------------------------------------------------------------
# Logs
# ---------------------------------------------------------------------------
def read_log(path):
    with open(path) as fh:
        lines = [l for l in fh if not l.startswith("#") and l.strip()]
    header = lines[0].rstrip("\n").split("\t")
    rows = []
    for l in lines[1:]:
        parts = l.rstrip("\n").split("\t")
        if len(parts) != len(header):
            continue  # truncated last line of a running chain
        rows.append([float(x) for x in parts])
    return header, np.array(rows)


def find_col(header, *names):
    """Index of the first column matching one of the names (raw or partition-stripped)."""
    hs = {h: i for i, h in enumerate(header)}
    for n in names:
        if n is None:
            continue
        for v in (n, strip_partition(n)):
            if v in hs:
                return hs[v]
    return None


def pairs(m):
    """Ordered (i, j) for each rate, in BEAST's order."""
    out = []
    for i in range(m.K):
        for j in range(m.K):
            if i == j or (m.symmetric and j < i):
                continue
            out.append((i, j))
    return out


def route_matrix(m, header, d):
    """n x M matrix of r_ij * delta_ij."""
    P = pairs(m)
    # 1. The SVS logger columns, named by location
    cols = []
    for (i, j) in P:
        target = f"relGeoRate_{m.states[i]}_{m.states[j]}"
        hits = [k for k, h in enumerate(header) if h.endswith(target)]
        if m.logger_id:
            pref = strip_partition(m.logger_id)
            hits = [k for k in hits if header[k].startswith(pref)] or hits
        cols.append(hits[0] if hits else None)
    if all(c is not None for c in cols):
        return d[:, cols], "SVS logger (relGeoRate_*)"
    # 2. indicators x relative rates, by index
    ic = [find_col(header, f"{m.indicator_id}.{k + 1}") for k in range(len(P))]
    rc = [find_col(header, f"{m.rates_id}.{k + 1}") for k in range(len(P))]
    if all(c is not None for c in ic + rc):
        return d[:, ic] * d[:, rc], "rateIndicator x relativeGeoRates"
    sys.exit("The log has neither the SVS logger columns (relGeoRate_A_B) nor "
             f"{m.indicator_id}.k and {m.rates_id}.k for k = 1..{len(P)}.")


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------
def ess(x):
    """Effective sample size (initial positive sequence of autocorrelation pairs)."""
    x = np.asarray(x, float)
    n = len(x)
    if n < 4:
        return float("nan")
    x = x - x.mean()
    v = np.dot(x, x) / n
    if v == 0:
        return float("nan")
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n] / (n * v)
    s = 0.0
    for k in range(1, n - 1, 2):
        p = ac[k] + ac[k + 1]
        if p < 0:
            break
        s += p
    return n / (1 + 2 * s)


def hpd(x, prob=0.95):
    x = np.sort(np.asarray(x))
    n = len(x)
    if n == 0:
        return (float("nan"), float("nan"))
    k = int(math.floor(prob * n))
    if k >= n:
        return (x[0], x[-1])
    w = x[k:] - x[: n - k]
    i = int(np.argmin(w))
    return (x[i], x[i + k])


def prior_on_n(lam, offset, M):
    """Prior on N = offset + Poisson(lam), truncated to N <= M (and N >= 0)."""
    ns = np.arange(0, M + 1)
    x = ns - offset
    p = np.where(x >= 0, np.exp(-lam + x * math.log(lam) - np.array([math.lgamma(v + 1) if v >= 0 else 0 for v in x])), 0.0)
    return ns, p / p.sum()


def fmt(x, sig=2):
    if x is None or not np.isfinite(x):
        return "NA"
    if x == 0:
        return "0"
    return f"{x:#.{sig}g}".rstrip(".")


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
def trim_ends(pts, da, db):
    """Drop da / db data units of arc length from the start / end of a polyline."""
    seg = np.hypot(*np.diff(pts, axis=0).T)
    c = np.concatenate([[0.0], np.cumsum(seg)])
    total = c[-1]

    def anchor(c0):
        i = min(max(np.searchsorted(c, c0), 1), len(c) - 1)
        t = (c0 - c[i - 1]) / (c[i] - c[i - 1]) if c[i] > c[i - 1] else 0.0
        return pts[i - 1] + t * (pts[i] - pts[i - 1])

    lo = np.searchsorted(c, da)
    hi = max(np.searchsorted(c, total - db), lo + 1)
    return np.vstack([anchor(da), pts[lo:hi], anchor(total - db)])


def draw_network(m, res, threshold, order, out_base, time_unit):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, FancyArrowPatch
    from matplotlib.path import Path
    import colorsys

    K = m.K
    ring = order or m.states
    ang = {s: math.radians(90 + 360 / K / 2 + 360 / K * k) for k, s in enumerate(ring)}
    pos = {s: (math.cos(a), math.sin(a)) for s, a in ang.items()}
    nt = np.array([m.tips[s] for s in m.states], float)
    rad = {s: 0.055 + 0.022 * math.sqrt(m.tips[s]) * math.sqrt(99 / max(nt.sum(), 1)) for s in m.states}
    n_pair = K * (K - 1) // 2
    hue = {}
    k = 0
    for i in range(K):
        for j in range(i + 1, K):
            hue[(i, j)] = hue[(j, i)] = k / n_pair
            k += 1

    def colour(i, j, pale=False):
        h = hue[(i, j)]
        l, s = (0.62, 0.45) if pale else (0.42, 0.75)
        return colorsys.hls_to_rgb(h, l, s)

    def curve(a, b, bend, gap=0.025):
        p0, p2 = np.array(pos[a]), np.array(pos[b])
        d = p2 - p0
        L = np.hypot(*d)
        nrm = np.array([d[1], -d[0]]) / L
        p1 = (p0 + p2) / 2 + bend * L * nrm
        t = np.linspace(0, 1, 300)[:, None]
        pts = (1 - t) ** 2 * p0 + 2 * (1 - t) * t * p1 + t ** 2 * p2
        keep = (np.hypot(*(pts - p0).T) > rad[a] + gap) & (np.hypot(*(pts - p2).T) > rad[b] + gap)
        return pts[keep]

    def bubbles(ax):
        for s in m.states:
            ax.add_patch(Circle(pos[s], rad[s], fc="0.88", ec="0.3", lw=1.5, zorder=3))
            a = ang[s]
            r = 1 + rad[s] + 0.07
            ha = "left" if math.cos(a) > 0.1 else "right" if math.cos(a) < -0.1 else "center"
            va = "bottom" if math.sin(a) > 0.1 else "top" if math.sin(a) < -0.1 else "center"
            ax.text(r * math.cos(a), r * math.sin(a), f"{s.replace('-', ' ')} ({m.tips[s]})",
                    ha=ha, va=va, fontsize=10)

    supported = [r for r in res if r["BF"] > threshold]
    max_rate = max([r["rate_median"] for r in supported if np.isfinite(r["rate_median"])] or [1])
    bend = 0.0 if m.symmetric else 0.22

    fig, axes = plt.subplots(1, 2, figsize=(14, 7.2))
    route_texts = []  # (ax, artist) for the per-route labels, separated after layout
    head_specs = []   # (ax, pts, col, lw, head_length_pt, symmetric) for the arrow strokes
    for panel, ax in zip(("bf", "rate"), axes):
        ax.set_xlim(-1.75, 1.75)
        ax.set_ylim(-1.55, 1.75)
        ax.set_aspect("equal")
        ax.axis("off")
        drawn = set()
        for r in res:
            key = tuple(sorted((r["i"], r["j"])))
            if r["BF"] <= threshold and key not in drawn:
                other = [q for q in res if tuple(sorted((q["i"], q["j"]))) == key]
                if all(q["BF"] <= threshold for q in other):
                    pts = curve(m.states[key[0]], m.states[key[1]], 0)
                    ax.plot(pts[:, 0], pts[:, 1], ls=(0, (4, 3)), color="0.8", lw=1, zorder=1)
                    drawn.add(key)
        for r in supported:
            a, b = m.states[r["i"]], m.states[r["j"]]
            pts = curve(a, b, bend)
            col = colour(r["i"], r["j"], pale=(not m.symmetric and r["i"] > r["j"]))
            if panel == "bf":
                bfv = min(r["BF"], r["BF_bound"]) if np.isinf(r["BF"]) else r["BF"]
                lw = 2.5 + 3 * min(math.log10(max(bfv, 1)), 4) / 4
                lab = (f"BF > {r['BF_bound_label']}" if np.isinf(r["BF"]) else f"BF = {r['BF']:.0f}")
            else:
                lw = 1.8 + 4.5 * r["rate_median"] / max_rate
                lab = f"{fmt(r['rate_median'])}\n[{fmt(r['rate_lo'])}, {fmt(r['rate_hi'])}]"
            style = "<|-|>" if m.symmetric else "-|>"
            # head wider than the stroke, else the line pokes through the head
            hw = max(4.0, 2.0 * lw)
            hl = max(7.0, 3.2 * lw)
            # head-only patch (lw=0 draws no line); the stroke is drawn separately,
            # trimmed back to the head base (see after tight_layout below), so no
            # line can poke through the tapering head or past the tip
            ax.add_patch(FancyArrowPatch(path=Path(pts),
                                         arrowstyle=f"{style},head_length={hl:.1f},head_width={hw:.1f}",
                                         color=col, fc=col, lw=0.0, zorder=2))
            head_specs.append((ax, pts, col, lw, hl, m.symmetric))
            # asymmetric: put each label nearer its own start, so the two directions of a
            # route do not cover each other
            mid = pts[int(len(pts) * (0.5 if m.symmetric else 0.3))]
            fs = 8.5 if m.symmetric else 7.5
            route_texts.append((ax, ax.text(mid[0], mid[1], lab, ha="center", va="center",
                    fontsize=fs, zorder=4,
                    bbox=dict(boxstyle="square,pad=0.3", fc="white", ec=col, lw=1.1))))
        bubbles(ax)
        if panel == "bf":
            ax.set_title(f"Supported routes (BF > {threshold:g})", fontsize=15, fontweight="bold", pad=2)
            ax.text(0, 1.55, f"Bayes factor for the route being in the model; prior inclusion {res[0]['prior']:.2f}",
                    ha="center", fontsize=10)
            ax.text(-1.7, -1.5, "solid: supported;  dashed grey: not supported", fontsize=8.5, color="0.4")
        else:
            ax.set_title("Migration rates", fontsize=15, fontweight="bold", pad=2)
            ax.text(0, 1.55, f"location changes per lineage per {time_unit}" if time_unit else
                    "relative to the trait clock (no clock rate found)", ha="center", fontsize=10)
            ax.text(-1.7, -1.5, "median [95% HPD], given the route is on; width ∝ median",
                    fontsize=8.5, color="0.4")
    if not m.symmetric:
        fig.text(0.5, 0.02, "Asymmetric model: each arrow is one direction (darker: from the location "
                 "listed first in the codeMap).", ha="center", fontsize=8.5, color="0.4")
    fig.tight_layout()
    # Near-antipodal chords share the middle of the ring, so their midpoint labels can
    # land on top of each other. Nudge overlapping label boxes apart (exact sizes from
    # the renderer; repeat until stable).
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    for ax in axes:
        texts = [t for a, t in route_texts if a is ax]
        for _ in range(8):
            boxes = [t.get_window_extent(rend) for t in texts]
            moved = False
            for i in range(len(boxes)):
                for j in range(i + 1, len(boxes)):
                    bi, bj = boxes[i], boxes[j]
                    ox = min(bi.x1, bj.x1) - max(bi.x0, bj.x0)
                    oy = min(bi.y1, bj.y1) - max(bi.y0, bj.y0)
                    if ox <= 0 or oy <= 0:
                        continue
                    pad = 4
                    cx = (bi.x0 + bi.x1) / 2
                    cy = (bi.y0 + bi.y1) / 2
                    if ox <= oy:  # separate along the axis needing the smaller move
                        d = (ox + pad) / 2 * (1 if (bj.x0 + bj.x1) / 2 >= cx else -1)
                        shift = (d, 0)
                    else:
                        d = (oy + pad) / 2 * (1 if (bj.y0 + bj.y1) / 2 >= cy else -1)
                        shift = (0, d)
                    for k, sgn in ((i, -1), (j, 1)):
                        t = texts[k]
                        px, py = ax.transData.transform(t.get_position())
                        nx, ny = ax.transData.inverted().transform((px + sgn * shift[0],
                                                                    py + sgn * shift[1]))
                        t.set_position((nx, ny))
                    moved = True
            if not moved:
                break
    # Strokes trimmed back to the head base: on the multi-point curve path the head
    # patch does not trim its line, so a full-length stroke pokes through the
    # tapering head and past the tip. Heads are lw=0 patches; the line is drawn here.
    for ax, pts, col, lw, hl, both in head_specs:
        xa, xb = ax.get_xlim()
        p0, p1 = ax.transData.transform((xa, 0)), ax.transData.transform((xb, 0))
        px_per_unit = abs(p1[0] - p0[0]) / (xb - xa)
        d = (hl / 72) * fig.dpi / px_per_unit  # head length in data units
        lp = trim_ends(pts, d, d if both else 0.0)
        ax.plot(lp[:, 0], lp[:, 1], color=col, lw=lw, zorder=2, solid_capstyle="butt")
    fig.savefig(out_base + ".png", dpi=300)
    fig.savefig(out_base + ".pdf")
    plt.close(fig)


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xml", required=True)
    ap.add_argument("--log", required=True, nargs="+", help="one or more trace logs of the same XML")
    ap.add_argument("--burnin", type=float, default=0.1, help="fraction discarded from each log (0.1)")
    ap.add_argument("--threshold", type=float, default=3.0, help="BF above which a route is supported (3)")
    ap.add_argument("--out", default=None, help="output prefix (default: next to the first log)")
    ap.add_argument("--trait", default=None, help="substring of the SVS model id, if there are several")
    ap.add_argument("--order", default=None, help="comma-separated ring order of the locations in the figure")
    ap.add_argument("--time-unit", default="year", help="unit of the tree's branch lengths (year)")
    ap.add_argument("--prior-inclusion", type=float, default=None,
                    help="override the prior inclusion probability (if the XML has no Poisson prior)")
    ap.add_argument("--no-figure", action="store_true")
    a = ap.parse_args()

    m = read_xml(a.xml, a.trait)
    out = a.out or os.path.splitext(a.log[0])[0] + "_bssvs"
    P = pairs(m)

    # Prior inclusion probability
    if a.prior_inclusion is not None:
        prior = a.prior_inclusion
        prior_note = f"given on the command line ({prior:.4f})"
        ns, pn = None, None
    elif m.poisson:
        lam, off = m.poisson
        ns, pn = prior_on_n(lam, off, m.M)
        prior = float((ns * pn).sum()) / m.M
        prior_note = (f"N = {off:g} + Poisson({lam:g}), truncated at M = {m.M}: "
                      f"E[N] = {(ns * pn).sum():.3f}, so P(on) = E[N]/M = {prior:.4f}")
    else:
        sys.exit("No Poisson prior on the sum of the rate indicators found in the XML. "
                 "Give the prior inclusion probability with --prior-inclusion.")
    prior_odds = prior / (1 - prior)

    # Logs
    runs = []
    no_clock = []
    for path in a.log:
        h, d = read_log(path)
        b = int(round(a.burnin * len(d)))
        d = d[b:]
        rm, source = route_matrix(m, h, d)
        mu_c = find_col(h, m.clock_id)
        if mu_c is not None:
            mu = d[:, mu_c]
        elif m.clock_value is not None:
            mu = np.full(len(d), m.clock_value)
        else:
            mu = np.ones(len(d))
            no_clock.append(path)
        mr_c = find_col(h, m.mut_id)
        mu = mu * (d[:, mr_c] if mr_c is not None else m.mut_value)
        if m.freq_id and all(find_col(h, f"{m.freq_id}.{k + 1}") is not None for k in range(m.K)):
            pi = d[:, [find_col(h, f"{m.freq_id}.{k + 1}") for k in range(m.K)]]
            freq_note = "estimated (read from the log)"
        else:
            if m.freqs is None:
                m.freqs = [1.0 / m.K] * m.K
            pi = np.tile(np.array(m.freqs), (len(d), 1))
            freq_note = "fixed at " + ", ".join(f"{x:.3g}" for x in m.freqs)
        post_c = find_col(h, "posterior")
        runs.append(dict(path=path, rm=rm, mu=mu, pi=pi, n=len(d), source=source,
                         post=d[:, post_c] if post_c is not None else None,
                         freq_note=freq_note, n_total=len(d) + b))

    rm = np.vstack([r["rm"] for r in runs])
    mu = np.concatenate([r["mu"] for r in runs])
    pi = np.vstack([r["pi"] for r in runs])
    n = len(rm)
    on = rm > 0

    # Absolute rates: Q_ij = mu r_ij pi_j / sum_k pi_k sum_{l != k} r_kl pi_l
    denom = np.zeros(n)
    for k, (i, j) in enumerate(P):
        if m.symmetric:
            denom += rm[:, k] * (pi[:, i] * pi[:, j]) * 2
        else:
            denom += rm[:, k] * pi[:, i] * pi[:, j]
    absr = np.zeros_like(rm)
    for k, (i, j) in enumerate(P):
        absr[:, k] = mu * rm[:, k] * pi[:, j] / denom
    # symmetric: the j -> i rate is mu r pi_i / denom; with equal pi it is the same

    bound = (n - 1) / prior_odds
    step = 10 ** max(int(math.log10(bound)) - 1, 0)  # two significant figures, rounded down
    bound_label = f"{math.floor(bound / step) * step:,.0f}"
    res = []
    for k, (i, j) in enumerate(P):
        p = on[:, k].mean()
        bf = (p / (1 - p)) / prior_odds if p < 1 else float("inf")
        bf_upper = (1 / (n - 1)) / prior_odds  # used when p == 0
        x = absr[on[:, k], k]
        lo, hi = hpd(x)
        per_run = [r["rm"][:, k].astype(bool).mean() for r in runs]
        res.append(dict(i=i, j=j, route=(f"{m.states[i]} – {m.states[j]}" if m.symmetric
                                         else f"{m.states[i]} → {m.states[j]}"),
                        p=p, BF=bf, BF_upper=bf_upper, BF_bound=bound, BF_bound_label=bound_label, prior=prior,
                        rate_median=float(np.median(x)) if len(x) else float("nan"),
                        rate_lo=lo, rate_hi=hi, rate_mean_all=float(absr[:, k].mean()),
                        p_range=(min(per_run), max(per_run))))
    res.sort(key=lambda r: -r["p"])

    # CSV
    with open(out + "_routes.csv", "w") as fh:
        fh.write("route,from,to,posterior_inclusion,bayes_factor,rate_median,rate_hpd95_lo,"
                 "rate_hpd95_hi,rate_model_averaged_mean,min_inclusion_across_runs,max_inclusion_across_runs\n")
        for r in res:
            fh.write(f"\"{r['route']}\",{m.states[r['i']]},{m.states[r['j']]},{r['p']:.4f},"
                     f"{r['BF'] if np.isfinite(r['BF']) else 'Inf'},{r['rate_median']:.6g},{r['rate_lo']:.6g},"
                     f"{r['rate_hi']:.6g},{r['rate_mean_all']:.6g},{r['p_range'][0]:.4f},{r['p_range'][1]:.4f}\n")

    # Diagnostics
    N = on.sum(1)
    diag = []
    names = [os.path.basename(r["path"]) for r in runs]
    if len(set(names)) < len(names):  # same file name in different folders: show the folder too
        names = [os.path.join(os.path.basename(os.path.dirname(os.path.abspath(r["path"]))),
                              os.path.basename(r["path"])) for r in runs]
    for r, name in zip(runs, names):
        e_post = ess(r["post"]) if r["post"] is not None else float("nan")
        e_n = ess(r["rm"].astype(bool).sum(1))
        e_mu = ess(r["mu"])
        diag.append((name, r["n_total"], r["n"], e_post, e_n, e_mu))
    low = [x for x in diag if min(v for v in x[3:] if np.isfinite(v)) < 200]
    spread = max(r["p_range"][1] - r["p_range"][0] for r in res) if len(runs) > 1 else None

    # Report
    unit = a.time_unit
    rate_unit = (f"per lineage per {unit}" if not no_clock else
                 "relative (trait clock not found: multiply by the trait clock rate for real units)")
    sup = [r for r in res if r["BF"] > a.threshold]
    L = []
    L.append(f"# BSSVS routes: {os.path.basename(a.xml)}\n")
    L.append(f"- Model: {'symmetric' if m.symmetric else 'asymmetric'} "
             f"`SVSGeneralSubstitutionModel` ({m.svs_id}), K = {m.K} locations, M = {m.M} rates")
    L.append(f"- Locations (tips): " + ", ".join(f"{s} ({m.tips[s]})" for s in m.states))
    L.append(f"- Logs: {len(runs)}; burn-in {a.burnin:.0%} of each; {n:,} samples in total; "
             f"rates read from {runs[0]['source']}")
    L.append(f"- Prior: {prior_note}; prior odds {prior_odds:.3f}")
    L.append(f"- Location frequencies: {runs[0]['freq_note']}")
    if no_clock:
        L.append(f"- Trait clock: **not found** (branch rate model {m.clock_spec or 'unknown'}); "
                 "migration rates below are relative to the trait clock, not absolute\n")
    else:
        L.append(f"- Trait clock: `{m.clock_id}` ({m.clock_spec or 'unknown'}), median {np.median(mu):.3g}, "
                 f"95% HPD [{hpd(mu)[0]:.3g}, {hpd(mu)[1]:.3g}] changes per lineage per {unit}\n")
    if m.symmetric and len(set(np.round(pi[0], 9))) > 1:
        L.append("- Note: the frequencies are unequal, so in the symmetric model the two directions of a route "
                 "have different absolute rates; the table gives the rate from the first location to the second.\n")
    L.append(f"## Supported routes (BF > {a.threshold:g})\n")
    if sup:
        L.append(f"| Route | P(on \\| data) | BF | Migration rate ({rate_unit}), median [95% HPD] |")
        L.append("|---|---|---|---|")
        for r in sup:
            bft = f"> {r['BF_bound_label']} (on in every sample)" if np.isinf(r["BF"]) else f"{r['BF']:.1f}"
            L.append(f"| {r['route']} | {r['p']:.3f} | {bft} | {fmt(r['rate_median'])} "
                     f"[{fmt(r['rate_lo'])}, {fmt(r['rate_hi'])}] |")
    else:
        L.append("None.")
    L.append("\n## All routes\n")
    L.append("| Route | P(on \\| data) | BF | Rate median [95% HPD] |" + (" P(on) across runs |" if len(runs) > 1 else ""))
    L.append("|---|---|---|---|" + ("---|" if len(runs) > 1 else ""))
    for r in res:
        bft = (f"> {r['BF_bound_label']}" if np.isinf(r["BF"]) else
               f"< {r['BF_upper']:.2g}" if r["p"] == 0 else f"{r['BF']:.2f}")
        row = f"| {r['route']} | {r['p']:.3f} | {bft} | {fmt(r['rate_median'])} [{fmt(r['rate_lo'])}, {fmt(r['rate_hi'])}] |"
        if len(runs) > 1:
            row += f" {r['p_range'][0]:.3f}–{r['p_range'][1]:.3f} |"
        L.append(row)
    L.append("\n## Number of routes switched on\n")
    if pn is not None:
        L.append("| N | " + " | ".join(str(v) for v in range(int(N.min()), int(N.max()) + 1)) + " |")
        L.append("|---|" + "---|" * (int(N.max()) - int(N.min()) + 1))
        L.append("| prior | " + " | ".join(f"{pn[v]:.3f}" for v in range(int(N.min()), int(N.max()) + 1)) + " |")
        L.append("| posterior | " + " | ".join(f"{(N == v).mean():.3f}" for v in range(int(N.min()), int(N.max()) + 1)) + " |")
        L.append(f"\nPosterior mean N = {N.mean():.2f}, prior mean = {(ns * pn).sum():.2f}.")
    L.append("\n## Diagnostics\n")
    L.append("| Log | states logged | after burn-in | ESS posterior | ESS N | ESS trait clock |")
    L.append("|---|---|---|---|---|---|")
    for x in diag:
        L.append(f"| {x[0]} | {x[1]:,} | {x[2]:,} | {x[3]:.0f} | {x[4]:.0f} | {x[5]:.0f} |")
    if low:
        L.append("\n**Warning:** ESS below 200 in " + ", ".join(x[0] for x in low)
                 + ". Inclusion probabilities and BFs from short or poorly mixed chains are noisy.")
    if spread is not None:
        L.append(f"\nLargest difference in a route's inclusion probability between runs: {spread:.3f}"
                 + (" (runs disagree; check convergence)." if spread > 0.1 else "."))
    L.append("\n## How to read this\n")
    L.append(f"- **BF** = posterior odds / prior odds that the route is in the model. Prior odds come from "
             f"the Poisson prior on the number of routes. A route on in every sample has BF > (n - 1) / prior odds = "
             f"{bound:,.0f}. Kass & Raftery (1995): 3–20 positive, 20–150 strong, > 150 very strong.")
    L.append(f"- **Migration rate** = trait clock rate × normalised Q entry: the expected number of "
             f"moves from the first location to the second per lineage per {unit}"
             f"{' (equal in both directions in the symmetric model)' if m.symmetric else ''}. It is summarised over the "
             f"samples in which the route is on. It is not a count of introductions. The `relGeoRate_*` columns in the "
             f"log are relative rates without units.")
    if m.symmetric:
        L.append("- The symmetric model gives undirected routes: it cannot tell the direction of spread.")
    L.append("- BF support depends on the prior on the number of routes and on how the locations were sampled. "
             "Lack of support is not evidence of no migration.")
    with open(out + "_report.md", "w") as fh:
        fh.write("\n".join(L) + "\n")

    if not a.no_figure:
        order = a.order.split(",") if a.order else None
        if order and sorted(order) != sorted(m.states):
            sys.exit("--order must list every location exactly once: " + ", ".join(m.states))
        draw_network(m, res, a.threshold, order, out + "_network",
                     unit if not no_clock else None)

    print("\n".join(L[:next(k for k, l in enumerate(L) if l.startswith("## "))]).rstrip())
    print(f"\nSupported routes (BF > {a.threshold:g}):")
    for r in sup:
        bft = f">{r['BF_bound_label']}" if np.isinf(r["BF"]) else f"{r['BF']:.1f}"
        print(f"  {r['route']:40s} P={r['p']:.3f}  BF={bft:>8s}  rate={fmt(r['rate_median'])} "
              f"[{fmt(r['rate_lo'])}, {fmt(r['rate_hi'])}]")
    if no_clock:
        print("WARNING: no trait clock rate found; migration rates are relative, not absolute")
    if low:
        print("WARNING: ESS < 200 in " + ", ".join(x[0] for x in low))
    print(f"\nWrote {out}_routes.csv, {out}_report.md" + ("" if a.no_figure else f", {out}_network.png/.pdf"))


if __name__ == "__main__":
    main()
