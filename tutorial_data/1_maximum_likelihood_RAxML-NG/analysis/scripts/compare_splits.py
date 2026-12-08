#!/usr/bin/env python3
"""Compare the splits (clades) of several trees on a common set of taxa.

- Every tree is restricted to the taxa common to all trees (pruning: a split
  of a larger tree restricted to the common taxa is a split of the pruned tree).
- Optionally, branches shorter than --collapse are collapsed first (as in
  RAxML-NG's bestTreeCollapsed, which collapses branches at --blmin = 1e-6).
- A tree file may contain several trees (one per line): LABEL=file:LINE
  selects line LINE (1-based).
- Splits are expressed as clades, i.e. the side NOT containing the outgroup
  (display/rooting only; the trees are unrooted).
- For each clade of each tree: is it present in the other trees?
  The results are grouped by clade size, and (with --alignment) by clade
  diameter = largest SNP distance between two members of the clade
  (clades of near-identical genomes = close to the tips).

Usage:
  python compare_splits.py --outgroup TAXON --metadata metadata.tsv --out PREFIX \
         [--alignment aln.fasta] [--collapse 1.5e-6] LABEL1=tree1.nw LABEL2=trees.nw:3 [...]

Outputs: PREFIX.summary.txt, PREFIX.clades.tsv
"""
import argparse
import csv
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from treeutils import parse_newick  # noqa: E402

BINS = [(2, 2), (3, 5), (6, 10), (11, 30), (31, 10**9)]
DIAM_BINS = [(0, 5), (6, 10), (11, 20), (21, 50), (51, 100), (101, 10**9)]


def clade_diameters(alignment, clade_list):
    """Largest pairwise SNP distance inside each clade (A/C/G/T positions only)."""
    import numpy as np
    names, seqs, cur = [], [], []
    for line in open(alignment):
        line = line.rstrip()
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            names.append(line[1:].strip()); cur = []
        elif line:
            cur.append(line)
    seqs.append("".join(cur))
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype="S1").reshape(len(seqs), -1)
    onehot = [(arr == b).astype(np.float32) for b in (b"A", b"C", b"G", b"T")]
    valid = sum(onehot)
    dist = np.rint(valid @ valid.T - sum(m @ m.T for m in onehot))
    idx = {n: i for i, n in enumerate(names)}
    out = {}
    for c in clade_list:
        ii = [idx[t] for t in c]
        out[c] = int(dist[np.ix_(ii, ii)].max())
    return out


def bin_label(lo, hi):
    return f"{lo}" if lo == hi else (f">{lo - 1}" if hi > 10**8 else f"{lo}-{hi}")


def load(spec):
    path, line = spec, None
    if ":" in spec and spec.rsplit(":", 1)[1].isdigit():
        path, line = spec.rsplit(":", 1)
    with open(path) as f:
        text = f.read() if line is None else f.read().splitlines()[int(line) - 1]
    return parse_newick(text)


def clades(root, taxa, outgroup, collapse=0.0):
    """{clade (frozenset): branch length} of the tree restricted to `taxa`."""
    missing = taxa - set(root.leaf_names())
    if missing:
        raise SystemExit(f"{len(missing)} taxa missing, e.g. {sorted(missing)[:3]}")
    out = {}
    for node in root.traverse():
        if node is root or node.is_leaf() or node.length <= collapse:
            continue
        side = frozenset(node.leaf_names()) & taxa
        if outgroup in side:
            side = taxa - side
        if 2 <= len(side) <= len(taxa) - 2:
            # restricted splits can coincide; keep the longest branch
            out[side] = max(out.get(side, 0.0), node.length)
    return out


def describe(clade, meta):
    if not meta:
        return ""
    countries = Counter(meta[t]["country"] for t in sorted(clade) if t in meta)
    years = sorted(meta[t]["date"][:4] for t in clade if t in meta)
    top = ", ".join(f"{c} {n}" for c, n in countries.most_common(3))
    return f"{years[0]}-{years[-1]}; {top}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("trees", nargs="+", help="LABEL=tree.nw; the first tree defines the taxa")
    ap.add_argument("--outgroup", required=True)
    ap.add_argument("--metadata")
    ap.add_argument("--out", required=True)
    ap.add_argument("--alignment", help="FASTA alignment, to group clades by SNP diameter")
    ap.add_argument("--collapse", type=float, default=0.0,
                    help="collapse branches with length <= this value (e.g. 1.5e-6)")
    a = ap.parse_args()

    labels, paths = zip(*(t.split("=", 1) for t in a.trees))
    trees = [load(p) for p in paths]
    taxa = frozenset.intersection(*(frozenset(t.leaf_names()) for t in trees))
    meta = {}
    if a.metadata:
        with open(a.metadata, newline="") as f:
            meta = {r["strain"]: r for r in csv.DictReader(f, delimiter="\t")}
    C = {l: clades(t, taxa, a.outgroup, a.collapse) for l, t in zip(labels, trees)}

    lines = [f"Taxa compared: {len(taxa)} (outgroup for clade definition: {a.outgroup})", ""]
    lines.append("Number of clades (non-trivial splits) per tree, after restriction:")
    for l in labels:
        lines.append(f"  {l:<28} {len(C[l])}")
    lines.append("")
    lines.append("Pairwise RF distance (absolute / relative to the max = 2*(n-3)):")
    for i, x in enumerate(labels):
        for y in labels[i + 1:]:
            rf = len(C[x].keys() ^ C[y].keys())
            lines.append(f"  {x:<28} vs {y:<28} {rf:4d}  {rf / (2 * (len(taxa) - 3)):.2f}")
    lines.append("")

    # Shared-by-all, per clade size
    union = set().union(*(c.keys() for c in C.values()))
    in_all = set.intersection(*(set(c.keys()) for c in C.values()))
    header = f"{'clade size':>10} | " + " | ".join(f"{l[:18]:>18}" for l in labels) + " | in all trees"
    lines.append("Clades per size class: number in each tree (% of them present in ALL trees)")
    lines.append(header)
    lines.append("-" * len(header))
    for lo, hi in BINS:
        cells = []
        for l in labels:
            sel = [s for s in C[l] if lo <= len(s) <= hi]
            pct = 100 * sum(s in in_all for s in sel) / len(sel) if sel else float("nan")
            cells.append(f"{len(sel):5d} ({pct:5.1f}%)".rjust(18))
        n_all = sum(lo <= len(s) <= hi for s in in_all)
        lines.append(f"{bin_label(lo, hi):>10} | " + " | ".join(cells) + f" | {n_all}")
    tot = [f"{len(C[l]):5d} ({100 * len(in_all) / len(C[l]):5.1f}%)".rjust(18) for l in labels]
    lines.append(f"{'total':>10} | " + " | ".join(tot) + f" | {len(in_all)}")
    lines.append("")

    diam = {}
    if a.alignment:
        diam = clade_diameters(a.alignment, union)
        header = f"{'diameter':>10} | " + " | ".join(f"{l[:18]:>18}" for l in labels) + " | in all trees"
        lines.append("Clades per diameter class (largest SNP distance inside the clade): "
                     "number in each tree (% present in ALL trees)")
        lines.append(header)
        lines.append("-" * len(header))
        for lo, hi in DIAM_BINS:
            cells = []
            for l in labels:
                sel = [s for s in C[l] if lo <= diam[s] <= hi]
                pct = 100 * sum(s in in_all for s in sel) / len(sel) if sel else float("nan")
                cells.append(f"{len(sel):5d} ({pct:5.1f}%)".rjust(18))
            n_all = sum(lo <= diam[s] <= hi for s in in_all)
            lab = f">{lo - 1} SNPs" if hi > 10**8 else f"{lo}-{hi} SNPs"
            lines.append(f"{lab:>10} | " + " | ".join(cells) + f" | {n_all}")
        lines.append("")

    # Large clades: are they in all trees?
    lines.append("Clades with >= 10 taxa (from any tree): presence in each tree")
    big = sorted((s for s in union if len(s) >= 10), key=lambda s: (-len(s), sorted(s)))
    for s in big:
        pres = " ".join("x" if s in C[l] else "." for l in labels)
        d = f"diam {diam[s]:3d}  " if diam else ""
        lines.append(f"  size {len(s):3d}  {d}[{pres}]  {describe(s, meta)}")
    lines.append(f"  (columns: {', '.join(labels)})")

    txt = "\n".join(lines)
    print(txt)
    with open(a.out + ".summary.txt", "w") as f:
        f.write(txt + "\n")
    with open(a.out + ".clades.tsv", "w") as f:
        f.write("size\tdiameter_snps\t" + "\t".join(f"in_{l}" for l in labels) + "\t"
                + "\t".join(f"brlen_{l}" for l in labels) + "\tdescription\ttaxa\n")
        for s in sorted(union, key=lambda s: (-len(s), sorted(s))):
            f.write(f"{len(s)}\t{diam.get(s, '')}\t" + "\t".join(str(int(s in C[l])) for l in labels) + "\t"
                    + "\t".join(f"{C[l][s]:.6g}" if s in C[l] else "" for l in labels)
                    + f"\t{describe(s, meta)}\t{','.join(sorted(s))}\n")


if __name__ == "__main__":
    main()
