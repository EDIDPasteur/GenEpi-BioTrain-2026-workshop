#!/usr/bin/env python3
"""Compare two branch-support annotations of the SAME tree (matched by bipartition),
and plot support against branch length.

Usage:
  python compare_support.py SUPPORT_A SUPPORT_B OUT.png [--label-a A] [--label-b B]
                            [--brlen-tree TREE_WITH_SUPPORT] [--stats OUT.tsv]
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from treeutils import read_tree, splits  # noqa: E402

INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
S1, S2 = "#257de0", "#f47230"


def support_by_split(path):
    t = read_tree(path)
    leaves = frozenset(t.leaf_names())
    return {s: (float(n.label), n.length) for s, n in splits(t, leaves).items() if n.label}


def avg_ranks(v):
    """Ranks with ties getting their average rank (as in Spearman's rho)."""
    order = np.argsort(v, kind="stable")
    ranks = np.empty(len(v))
    ranks[order] = np.arange(len(v))
    for val in np.unique(v):
        idx = v == val
        ranks[idx] = ranks[idx].mean()
    return ranks


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a"); ap.add_argument("b"); ap.add_argument("out")
    ap.add_argument("--label-a", default="A"); ap.add_argument("--label-b", default="B")
    ap.add_argument("--stats")
    x = ap.parse_args()

    A, B = support_by_split(x.a), support_by_split(x.b)
    # sort by support, then by taxon names, so that the order is reproducible
    common = sorted(A.keys() & B.keys(), key=lambda s: (A[s][0], sorted(s)))
    a = np.array([A[s][0] for s in common]); b = np.array([B[s][0] for s in common])
    bl = np.array([A[s][1] for s in common])
    r = np.corrcoef(a, b)[0, 1]
    mad = np.mean(np.abs(a - b))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.4))
    # Panel 1: A vs B
    style(ax1)
    ax1.plot([0, 100], [0, 100], color=INK2, lw=1, ls="--", zorder=1)
    ax1.scatter(a, b, s=42, color=S1, edgecolor="white", linewidth=1.2, zorder=3)
    ax1.set_xlim(-3, 103); ax1.set_ylim(-3, 103)
    ax1.set_xlabel(f"{x.label_a} support (%)", color=INK, fontsize=9)
    ax1.set_ylabel(f"{x.label_b} support (%)", color=INK, fontsize=9)
    ax1.set_title(f"Same tree, {len(common)} internal branches\n"
                  f"Pearson r = {r:.2f}, mean |diff| = {mad:.1f}", fontsize=9, color=INK)

    # Panel 2: support vs branch length (both metrics, same branches)
    style(ax2)
    ax2.set_xscale("log")
    ax2.scatter(bl, a, s=36, color=S1, edgecolor="white", linewidth=1.2, label=x.label_a, zorder=3)
    ax2.scatter(bl, b, s=36, color=S2, edgecolor="white", linewidth=1.2, marker="s", label=x.label_b, zorder=3)
    ax2.set_xlabel("internal branch length (subst./site, log scale)", color=INK, fontsize=9)
    ax2.set_ylabel("support (%)", color=INK, fontsize=9)
    ax2.set_ylim(-3, 103)
    ax2.set_title("Short branches = weak support", fontsize=9, color=INK)
    ax2.legend(fontsize=8, frameon=False, loc="upper left")

    fig.tight_layout()
    fig.savefig(x.out, dpi=200)

    lines = [f"branches_compared\t{len(common)}",
             f"pearson_r\t{r:.3f}",
             f"mean_abs_diff\t{mad:.2f}",
             f"mean_{x.label_a}\t{a.mean():.1f}",
             f"mean_{x.label_b}\t{b.mean():.1f}",
             f"median_{x.label_a}\t{np.median(a):.1f}",
             f"median_{x.label_b}\t{np.median(b):.1f}"]
    for thr in (50, 70, 95):
        lines.append(f"n_{x.label_a}>={thr}\t{int((a >= thr).sum())}")
        lines.append(f"n_{x.label_b}>={thr}\t{int((b >= thr).sum())}")
    lines.append(f"spearman_brlen_vs_{x.label_a}\t{np.corrcoef(avg_ranks(bl), avg_ranks(a))[0,1]:.3f}")
    txt = "\n".join(lines)
    print(txt)
    if x.stats:
        open(x.stats, "w").write(txt + "\n")
    print(f"saved {x.out}")


if __name__ == "__main__":
    main()
