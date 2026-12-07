#!/usr/bin/env python3
"""Downsample a viral alignment by clustering near-identical sequences.

1. Compute the pairwise SNP distance between all sequences (only positions
   where both sequences have A, C, G or T are compared; gaps, N and ambiguity
   codes are ignored).
2. Cluster the sequences (average-linkage hierarchical clustering) into
   N - D clusters. Each cluster is a group of identical or near-identical
   sequences.
3. Stratified sampling: keep one representative per cluster, i.e. the
   sequence with the fewest gaps/ambiguous characters (ties: the earliest
   sampling date, then the name).
4. Keep D exact duplicates (default 5), to demonstrate how RAxML-NG handles
   duplicate sequences (e.g. --extra seq-dup-regraft): in the D largest
   clusters that contain identical sequences, the representative is taken
   from a group of identical sequences, and one identical copy is added.

The result has N sequences, keeps the diversity of the dataset, and removes
redundant sequences (except the D duplicates kept on purpose).

Usage:
  python downsample.py alignment.fasta metadata.tsv \
         alignment_downsampled.fasta metadata_downsampled.tsv [-n 150] [-d 5]

Requires numpy and scipy.
"""
import argparse
import csv
from collections import defaultdict

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform


def read_fasta(path):
    names, seqs, cur = [], [], []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                names.append(line[1:].strip())
                cur = []
            elif line:
                cur.append(line)
    if cur:
        seqs.append("".join(cur))
    return names, seqs


def snp_distances(seqs):
    """Pairwise SNP counts, using one-hot encoding and matrix products."""
    arr = np.frombuffer("".join(seqs).upper().encode(), dtype="S1").reshape(len(seqs), -1)
    onehot = [(arr == b).astype(np.float32) for b in (b"A", b"C", b"G", b"T")]
    valid = sum(onehot)                              # 1 where the base is A/C/G/T
    same = sum(m @ m.T for m in onehot)              # identical bases
    both = valid @ valid.T                           # positions comparable in both
    dist = np.rint(both - same)
    np.fill_diagonal(dist, 0)
    return dist, valid.sum(axis=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("alignment"); ap.add_argument("metadata")
    ap.add_argument("out_alignment"); ap.add_argument("out_metadata")
    ap.add_argument("-n", type=int, default=150, help="number of sequences to keep (default: 150)")
    ap.add_argument("-d", type=int, default=5, help="number of exact duplicates to keep (default: 5)")
    a = ap.parse_args()

    names, seqs = read_fasta(a.alignment)
    with open(a.metadata, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames
        meta = {row["strain"]: row for row in reader}
    missing = [n for n in names if n not in meta]
    if missing:
        raise SystemExit(f"{len(missing)} sequences have no metadata, e.g. {missing[:3]}")

    # Groups of identical sequences (what RAxML-NG calls duplicates)
    identical = defaultdict(list)
    for i, s in enumerate(seqs):
        identical[s].append(i)
    group_of = {i: g for g in identical.values() for i in g}

    dist, n_acgt = snp_distances(seqs)
    print(f"{len(names)} sequences ({len(identical)} distinct), "
          f"median pairwise distance {np.median(squareform(dist)):.0f} SNPs")

    # Hierarchical clustering, cut into n - d clusters
    Z = linkage(squareform(dist), method="average")
    clusters = fcluster(Z, t=a.n - a.d, criterion="maxclust")
    sizes = np.bincount(clusters)[1:]
    print(f"{len(sizes)} clusters (size: max {sizes.max()}, median {np.median(sizes):.0f}, "
          f"{(sizes == 1).sum()} singletons)")

    rank = lambda i: (-n_acgt[i], meta[names[i]]["date"], names[i])

    # Clusters that contain identical sequences: the largest ones keep a duplicate
    with_dups = [c for c in np.unique(clusters)
                 if any(len(group_of[i]) > 1 for i in np.where(clusters == c)[0])]
    with_dups.sort(key=lambda c: (-sizes[c - 1], c))
    dup_clusters = set(with_dups[:a.d])
    if len(dup_clusters) < a.d:
        print(f"WARNING: only {len(dup_clusters)} clusters contain identical sequences")

    keep, dup_pairs = [], []
    for c in np.unique(clusters):
        members = np.where(clusters == c)[0]
        if c in dup_clusters:
            # best sequence among those that have an identical copy, plus that copy
            best = min((i for i in members if len(group_of[i]) > 1), key=rank)
            copy = min((i for i in group_of[best] if i != best), key=rank)
            keep += [best, copy]
            dup_pairs.append((names[best], names[copy]))
        else:
            keep.append(min(members, key=rank))
    keep.sort()                                     # keep the original order

    print(f"keeping one sequence per cluster + {len(dup_pairs)} exact duplicates "
          f"= {len(keep)} sequences")
    for x, y in dup_pairs:
        print(f"  duplicate pair: {x}  =  {y}")
    kd = squareform(dist[np.ix_(keep, keep)])
    print(f"kept: median pairwise distance {np.median(kd):.0f} SNPs")

    with open(a.out_alignment, "w") as f:
        for i in keep:
            f.write(f">{names[i]}\n{seqs[i]}\n")
    with open(a.out_metadata, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for i in keep:
            w.writerow(meta[names[i]])
    print(f"saved {a.out_alignment} and {a.out_metadata}")


if __name__ == "__main__":
    main()
