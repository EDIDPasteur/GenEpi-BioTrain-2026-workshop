# Zika: comparison of the ML trees (working notes for the report)

> **Superseded.** These are the preliminary notes (written while the default search on the original alignment was still running). The final results, with all 4 best ML trees, are in `../05_comparison/` and in Section 5 of `raxml-ng_tutorial.md`.

The input trees are in `zika_results/` (the user's runs, not modified). All runs use `--model GTR+G+I --seed 0 --extra seq-dup-regraft`.

| Run | Taxa | Difficulty | Final logL | Near-zero branches | Time |
|---|---|---|---|---|---|
| default, downsampled | 150 | 0.38 | −48,654.80 | 34 | – |
| `--fast`, downsampled | 150 | – | −48,654.80 | 34 | 4 s |
| `--fast`, original | 704 | – | −68,058.16 | 307 | 42 s |
| default, original | 704 | 0.60 | (running: 13 starting trees, 650 distinct taxa) | | |

## Method
Script: `analysis/scripts/compare_splits.py`.
- **Restriction to common taxa.** Every tree is restricted to the taxa present in all trees. The splits of a larger tree, restricted to these taxa, are the splits of the pruned tree.
- **Clades.** Each split is expressed as a clade: the side that does not contain the oldest genome, `p6740` (Malaysia, 1966). This rooting is only for display.
- **Clade diameter.** The largest SNP distance between two members of the clade, counting only A/C/G/T positions. Large diameter = deep lineage; small diameter = near-identical genomes, i.e. close to the tips.
- **Collapsing.** `--collapse 1.5e-6` collapses branches at `--blmin` (1e-6), as RAxML-NG does for `bestTreeCollapsed`. This was checked: applied to `inference_fast_original.raxml.bestTree`, it gives exactly `bestTreeCollapsed` (394 splits, RF 0).

## Commands
Run from the tutorial folder:
```bash
python analysis/scripts/compare_splits.py --outgroup p6740 --metadata ZIKA/metadata.tsv \
    --alignment ZIKA/alignment_downsampled.fasta --out analysis/zika/splits_3trees \
    default_ds=zika_results/inference_default_downsampled.raxml.bestTreeCollapsed \
    fast_ds=zika_results/inference_fast_downsampled.raxml.bestTreeCollapsed \
    fast_orig=zika_results/inference_fast_original.raxml.bestTreeCollapsed

# Preliminary: --fast tree vs the first 4 finished searches of the default run
# (snapshot of zika_results/inference_original.raxml.mlTrees.TMP, which RAxML-NG deletes at the end)
T=analysis/zika/default_original_first4searches.nw
python analysis/scripts/compare_splits.py --outgroup p6740 --metadata ZIKA/metadata.tsv \
    --alignment ZIKA/alignment.fasta --collapse 1.5e-6 --out analysis/zika/splits_full_prelim \
    fast_orig=zika_results/inference_fast_original.raxml.bestTreeCollapsed \
    search1=$T:1 search2=$T:2 search3=$T:3 search4=$T:4
# same, without collapsing (binary trees)
python analysis/scripts/compare_splits.py --outgroup p6740 --metadata ZIKA/metadata.tsv \
    --alignment ZIKA/alignment.fasta --out analysis/zika/splits_full_binary_prelim \
    fast_orig=zika_results/inference_fast_original.raxml.bestTree \
    search1=$T:1 search2=$T:2 search3=$T:3 search4=$T:4
```

Outputs per comparison:
- `*.summary.txt`: RF distances, tables by clade size and by diameter, and the list of large clades.
- `*.clades.tsv`: one row per clade, with its presence and branch length in each tree, its description and its taxa.

## Findings

### 1. Downsampled trees (150 taxa): `splits_3trees`
- Default and `--fast` give **the same tree** (RF 0; logL differs by 0.007).
- The `--fast` tree of the full alignment, restricted to these 150 taxa, is very close: RF 23 (relative 0.08); 100 clades are shared by all three trees.
- All clades with diameter > 100 SNPs are present in all three trees, except one. The differences are single genomes moving in or out of a clade inside the American epidemic, e.g. a clade of 42 vs 41 taxa (Nicaragua/Brazil/Mexico) and 18 vs 17 (Brazil/Puerto Rico).
- **Conclusion:** downsampling keeps the backbone of the full-data tree, at a fraction of the cost.

### 2. Full alignment (650 taxa): `splits_full_prelim` and `splits_full_binary_prelim`
Preliminary: these use 4 of the 13 searches of the default run.
- The trees are similar: relative RF 0.03–0.04 between the default searches, 0.06–0.08 between `--fast` and the default searches.
- **The backbone is stable.** 41 of the 42 clades with diameter > 100 SNPs are found in all 5 trees; the exception is the 227- vs 226-taxon clade, which differs by one genome. These clades are:
  - the order of the Asian lineages: 1966 Malaysia → 2006 Thailand → 2013+;
  - the Asian sub-lineages of 2016–2024 (Thailand, China, Vietnam, Bangladesh, Singapore);
  - the American epidemic clade (447–472 genomes, 2013–2021).
- **Below the backbone, the structure varies.** Share of clades found in all 5 trees, by diameter:

  | Diameter | Collapsed trees | Binary trees |
  |---|---|---|
  | > 100 SNPs | ~98 % | 84–90 % |
  | 51–100 | 78–83 % | 48–59 % |
  | 21–50 | 78–84 % | 58–65 % |
  | 11–20 | 78–84 % | 55–60 % |
  | 0–10 | 81–93 % | 60–74 % |

- **Where the conflicts are.** The conflicting clades are almost all inside densely sampled 2015–2016 outbreaks: Singapore 2016, Nicaragua 2016, Colombia 2015–16 and Puerto Rico/Brazil. In these outbreaks:
  - the nesting order of the sub-clusters changes from run to run;
  - single genomes jump in or out of a cluster.
- **Inside vs outside the American epidemic** (collapsed trees): 83 % of the clades inside the American clade are found in all trees, against 91 % in the rest of the tree.
- **Unresolved, not conflicting.** About 40 % of all branches of the binary trees are near-zero (≤ 1e-6), at every level below the backbone. Much of the fine structure is therefore unresolved rather than contradictory: RAxML-NG resolves it arbitrarily in the binary tree, and `bestTreeCollapsed` shows it as polytomies.

### Verdict on the hypothesis
"The main branches are preserved, and variation increases towards the tips":
- **The first part holds.** The main lineages are identical in every tree, every search, downsampled or not, default or `--fast`.
- **The second part holds only partially.** The variation is not a smooth gradient towards the tips; cherries of near-identical genomes are in fact quite stable. The variation sits below the backbone, inside the densely sampled 2015–2016 outbreaks: there, the trees either do not resolve the structure (polytomies) or resolve it differently.

### To do when the default run on the original alignment finishes
- Rerun the comparisons with `default_orig=zika_results/inference_original.raxml.bestTreeCollapsed`, and against the downsampled trees (restricted to 150 taxa).
- The full set of 13 ML trees will be in `zika_results/inference_original.raxml.mlTrees`.
