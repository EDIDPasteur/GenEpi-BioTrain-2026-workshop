#!/usr/bin/env python3
"""Draw a tanglegram (two trees facing each other) with matplotlib only.

- Both trees are rooted on the same leaf (display only; RAxML-NG trees are unrooted).
- Leaf order of the right tree is rotated to minimise crossing lines.
- Internal branches whose bipartition is absent from the other tree are highlighted.
- Optional support values are looked up by bipartition and printed at nodes.

- Optional: colour the tips by a metadata column (--metadata, --color-by),
  restrict both trees to their common taxa (--prune), hide tip labels
  (--no-labels) and shade named clades (--clade "Label=taxonA,taxonB": the
  clade is the smallest one containing the listed taxa, in each tree).

Usage:
  python tanglegram.py LEFT.nw RIGHT.nw OUT.png \
      [--left-support FILE] [--right-support FILE] \
      [--left-title T] [--right-title T] [--outgroup LEAF] \
      [--metadata TSV --color-by COLUMN] [--prune] [--no-labels] [--clade L=a,b ...]
"""
import csv
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from treeutils import prune_to, read_tree, reroot_on_leaf, splits  # noqa: E402

# Palette (validated default palette, first three categorical slots + neutrals)
YEAR_COLORS = {"2019": "#257de0", "2020": "#f47230", "2021": "#00b894"}
INK = "#191919"
INK2 = "#666666"
CONFLICT = "#6a4ce2"
# Categorical slots 1-5 of the same palette, in fixed order; "Other" is neutral
CATEGORY_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
OTHER = "#9c9c9c"
BAND = "#ececec"


def year_of(name):
    return name.rsplit("_", 1)[1][:4]


def ladderize(node):
    for c in node.children:
        ladderize(c)
    node.children.sort(key=lambda c: len(c.leaves()))


def order_by_reference(node, ref_pos):
    """Rotate children so that they follow the leaf order of the other tree."""
    for c in node.children:
        order_by_reference(c, ref_pos)
    node.children.sort(key=lambda c: sum(ref_pos[l] for l in c.leaf_names()) / len(c.leaves()))


def leaf_positions(root):
    return {name: i for i, name in enumerate(root.leaf_names())}


def crossings(t1, t2):
    import numpy as np
    p1, p2 = leaf_positions(t1), leaf_positions(t2)
    names = sorted(p1, key=p1.get)
    a = np.array([p2[n] for n in names])
    return int(np.triu(a[:, None] > a[None, :], 1).sum())


def minimise_crossings(t1, t2, rounds=6):
    """Greedy local search: at every internal node of either tree, try all
    child orderings (up to 4 children) and keep the one with fewest crossings."""
    from itertools import permutations
    best = crossings(t1, t2)
    for _ in range(rounds):
        improved = False
        for tree in (t2, t1):
            for node in list(tree.traverse()):
                if len(node.children) < 2 or len(node.children) > 4:
                    continue
                orig = list(node.children)
                best_order = orig
                for perm in permutations(orig):
                    node.children = list(perm)
                    c = crossings(t1, t2)
                    if c < best:
                        best, best_order, improved = c, list(perm), True
                node.children = best_order
        if not improved:
            break
    return best


def layout(root, cladogram=True):
    """x = distance from root (phylogram) or depth (cladogram, leaves aligned);
    y = leaf index (internal: midpoint of children)."""
    pos = {}
    leaf_y = leaf_positions(root)

    def height(node):
        return 0 if node.is_leaf() else 1 + max(height(c) for c in node.children)
    H = height(root)

    def rec(node, x):
        if cladogram:
            x = H - height(node)
            if node.is_leaf():
                x = H
        else:
            x = x + node.length if node is not root else 0.0
        if node.is_leaf():
            pos[id(node)] = (x, leaf_y[node.name])
        else:
            for c in node.children:
                rec(c, x)
            ys = [pos[id(c)][1] for c in node.children]
            pos[id(node)] = (x, (min(ys) + max(ys)) / 2)
    rec(root, 0.0)
    return pos


def support_lookup(path, all_leaves):
    if not path:
        return {}
    t = read_tree(path)
    return {s: n.label for s, n in splits(t, all_leaves).items() if n.label}


def draw_tree(ax, root, pos, x0, width, mirror, other_splits, supports, all_leaves):
    max_x = max(p[0] for p in pos.values()) or 1.0
    sx = lambda x: x0 + (width - x / max_x * width if mirror else x / max_x * width)
    my_splits = {id(n): s for s, n in splits(root, all_leaves).items()}
    for node in root.traverse():
        x, y = pos[id(node)]
        if node.children:
            ys = [pos[id(c)][1] for c in node.children]
            ax.plot([sx(x), sx(x)], [min(ys), max(ys)], color=INK, lw=1.0, solid_capstyle="round")
        if node is root:
            continue
        px = pos[id(node.parent)][0]
        s = my_splits.get(id(node))
        conflict = s is not None and s not in other_splits
        ax.plot([sx(px), sx(x)], [y, y],
                color=CONFLICT if conflict else INK,
                lw=2.4 if conflict else 1.0, solid_capstyle="round", zorder=3 if conflict else 2)
        if s is not None and s in supports:
            ax.text(sx(x) + (0.004 if mirror else -0.004), y - 0.25, supports[s],
                    fontsize=5.5, color=INK2, ha="left" if mirror else "right", va="bottom")
    return sx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("left"); ap.add_argument("right"); ap.add_argument("out")
    ap.add_argument("--left-support"); ap.add_argument("--right-support")
    ap.add_argument("--left-title", default="left"); ap.add_argument("--right-title", default="right")
    ap.add_argument("--outgroup", help="leaf used to root both trees (display only); default: fewest crossings")
    ap.add_argument("--phylogram", action="store_true", help="use branch lengths (default: cladogram)")
    ap.add_argument("--metadata", help="TSV with a 'strain' column matching the tip names")
    ap.add_argument("--color-by", help="metadata column used to colour tips and lines")
    ap.add_argument("--max-categories", type=int, default=5,
                    help="most frequent categories that get a colour; the rest is 'Other'")
    ap.add_argument("--prune", action="store_true", help="restrict both trees to their common taxa")
    ap.add_argument("--no-labels", action="store_true", help="do not print tip names")
    ap.add_argument("--clade", action="append", default=[], help="LABEL=taxonA,taxonB[,...]")
    a = ap.parse_args()

    t1, t2 = read_tree(a.left), read_tree(a.right)
    if a.prune:
        common = set(t1.leaf_names()) & set(t2.leaf_names())
        t1, t2 = prune_to(t1, common), prune_to(t2, common)
    all_leaves = frozenset(t1.leaf_names())
    assert all_leaves == frozenset(t2.leaf_names()), "trees have different leaf sets"

    color_of = lambda name: YEAR_COLORS.get(year_of(name), INK2)
    legend_items = [(f"sampled {y}", c) for y, c in YEAR_COLORS.items()]
    if a.metadata and a.color_by:
        with open(a.metadata, newline="") as f:
            cat = {r["strain"]: r[a.color_by] for r in csv.DictReader(f, delimiter="\t")}
        from collections import Counter
        counts = Counter(cat[n] for n in all_leaves)
        top = [c for c, _ in sorted(counts.items(), key=lambda x: (-x[1], x[0]))][:a.max_categories]
        cmap = dict(zip(top, CATEGORY_COLORS))
        color_of = lambda name: cmap.get(cat[name], OTHER)
        legend_items = [(f"{c} ({counts[c]})", cmap[c]) for c in top]
        n_other = sum(v for c, v in counts.items() if c not in cmap)
        if n_other:
            legend_items.append((f"other ({n_other})", OTHER))
    # Root both trees on the same leaf (display only). Unless given, pick the
    # leaf that yields the fewest crossing lines after rotation.
    candidates = [a.outgroup] if a.outgroup else sorted(all_leaves)
    best = None
    for og in candidates:
        r1, r2 = reroot_on_leaf(t1, og), reroot_on_leaf(t2, og)
        ladderize(r1)
        order_by_reference(r2, leaf_positions(r1))
        c = minimise_crossings(r1, r2)
        if best is None or c < best[0]:
            best = (c, og, r1, r2)
    ncross, og, t1, t2 = best

    s1, s2 = splits(t1, all_leaves), splits(t2, all_leaves)
    sup1 = support_lookup(a.left_support, all_leaves)
    sup2 = support_lookup(a.right_support, all_leaves)
    p1, p2 = layout(t1, not a.phylogram), layout(t2, not a.phylogram)

    n = len(all_leaves)
    if a.no_labels:
        fig, ax = plt.subplots(figsize=(10, 0.085 * n + 1.8))
        tree_w, lab_w, gap = 0.34, 0.015, 0.20
    else:
        fig, ax = plt.subplots(figsize=(11, 0.22 * n + 1.6))
        tree_w, lab_w, gap = 0.30, 0.17, 0.12
    rx = tree_w + 2 * lab_w + gap
    y1, y2 = leaf_positions(t1), leaf_positions(t2)

    # Shaded bands for named clades (drawn first, behind the trees)
    def clade_range(root, taxa):
        best = None
        for node in root.traverse():
            names = set(node.leaf_names())
            if taxa <= names and (best is None or len(names) < len(best)):
                best = names
        ys = [leaf_positions(root)[x] for x in best]
        return min(ys), max(ys), len(best)
    for spec in a.clade:
        label, taxa = spec.split("=", 1)
        taxa = set(taxa.split(","))
        for root, x0, mirror in ((t1, 0.0, False), (t2, rx, True)):
            lo, hi, k = clade_range(root, taxa)
            ax.fill_between([x0, x0 + tree_w + lab_w], lo - 0.45, hi + 0.45, color=BAND, zorder=0, lw=0)
            tx = x0 + tree_w + lab_w + 0.008 if mirror else x0 - 0.008
            ax.text(tx, (lo + hi) / 2, f"{label}\n({k} tips)", fontsize=7.5, color=INK,
                    ha="left" if mirror else "right", va="center")

    draw_tree(ax, t1, p1, 0.0, tree_w, False, s2, sup1, all_leaves)
    draw_tree(ax, t2, p2, rx, tree_w, True, s1, sup2, all_leaves)

    for name in sorted(all_leaves):
        col = color_of(name)
        if a.no_labels:
            ax.scatter([tree_w + lab_w / 2], [y1[name]], s=9, color=col, zorder=4, lw=0)
            ax.scatter([rx - lab_w / 2], [y2[name]], s=9, color=col, zorder=4, lw=0)
        else:
            ax.text(tree_w + 0.008, y1[name], name, fontsize=6.5, va="center", ha="left", color=INK)
            ax.text(rx - 0.008, y2[name], name, fontsize=6.5, va="center", ha="right", color=INK)
        ax.plot([tree_w + lab_w, tree_w + lab_w + gap], [y1[name], y2[name]],
                color=col, lw=1.1 if not a.no_labels else 0.8, alpha=0.9)

    rf = len(s1.keys() ^ s2.keys())
    ax.set_title(f"{a.left_title}   vs   {a.right_title}\n"
                 f"RF distance = {rf} (splits: {len(s1)} vs {len(s2)}, shared: {len(s1.keys() & s2.keys())}); "
                 f"{ncross} crossing pairs; display rooted on {og}", fontsize=9, color=INK)
    # legend
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=c, lw=2, label=lab) for lab, c in legend_items]
    handles.append(Line2D([], [], color=CONFLICT, lw=2.4, label="branch absent from the other tree"))
    handles.append(Line2D([], [], color=INK, lw=1.0, label="branch present in both trees"))
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=5,
              fontsize=7, frameon=False)
    ax.set_ylim(n, -1)
    margin = 0.16 if a.clade else 0.01
    ax.set_xlim(-margin, rx + tree_w + margin)
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(a.out, dpi=200)
    print(f"saved {a.out}  (RF={rf})")


if __name__ == "__main__":
    main()
