# RAxML-NG v2.0.4: hands-on tutorial

> ## ❓ Questions? Get in touch!
>
> **If you have any question about this tutorial or about RAxML-NG, during or after the workshop, do not hesitate to ask:**
>
> - 📧 **Email me directly:** [anastasios.togkousidis@pasteur.fr](mailto:anastasios.togkousidis@pasteur.fr)
> - 💬 **Or post your question in the RAxML Google group:** <https://groups.google.com/g/raxml>

---

## 1. Intro

This is a hands-on session of about 1h30 on maximum-likelihood phylogenetic inference with **RAxML-NG v2.0.4**. We use two real datasets: a bacterial one (*Neisseria gonorrhoeae*, few long genomes), and a viral one (Zika virus, many short genomes).

---

## 2. Check your installation

All boxes assume that you start in the tutorial folder (the folder that contains `analysis/`, `Neisseria_dataset/`, `ZIKA/`, and possibly `raxml-ng/` if you compiled it from source).

### 2.1 Version

If RAxML-NG is installed system-wide (which is probably the case), then run:

```bash
raxml-ng --version
```

Otherwise, go to the folder that contains the `raxml-ng` executable (if you compiled it from source, this is `raxml-ng/bin/`) and print the version:

```bash
cd raxml-ng/bin
./raxml-ng --version
```

Output:
```
RAxML-NG v. 2.0.4 released on 28.10.2026 by The Exelixis Lab.
Developed by: Oleksiy M. Kozlov and Alexandros Stamatakis.
Contributors: Diego Darriba, Tomas Flouri, Benoit Morel, Sarah Lutteropp, Ben Bettisworth,
              Julia Haag, Anastasis Togkousidis, Julius Wiegert, Christoph Stelz.
Latest version: https://codeberg.org/amkozlov/raxml-ng
Questions/problems/suggestions? Please visit: https://groups.google.com/forum/#!forum/raxml

System: Intel(R) Core(TM) Ultra 9 285H, 16 cores, 30 GB RAM (allocated: 8 physical cores)
```

Check that the version is **2.0.4**. The last line shows the hardware RAxML-NG detected and how many physical cores it will use by default. It will be different on your machine.

### 2.2 Help

```bash
raxml-ng --help
```

Output (first lines):
```
Usage: raxml-ng [OPTIONS]

Commands (mutually exclusive):
  --help                                     display help information
  --version                                  display version information
  --evaluate                                 evaluate the likelihood of a tree (with model+brlen optimization)
  --search                                   ML tree search (default: use adaptive heuristic)
  --bootstrap                                bootstrapping (default: use bootstopping to auto-detect #replicates)
  --all                                      all-in-one (ML search + bootstrapping)
  --support                                  compute bipartition support for a given reference tree (e.g., best ML tree)
                                             and a set of replicate trees (e.g., from a bootstrap analysis)
  --bsconverge                               test for bootstrapping convergence using autoMRE criterion
  --bsmsa                                    generate bootstrap replicate MSAs
  --check                                    check alignment correctness and remove empty columns/rows
  --parse                                    parse alignment, compress patterns and create binary MSA file
  --start                                    generate parsimony/random starting trees and exit
  --rfdist                                   compute pair-wise Robinson-Foulds (RF) distances between trees
  --consense [ STRICT | MR | MR<n> | MRE ]   build strict, majority-rule (MR) or extended MR (MRE) consensus tree (default: MR)
  ...
Command shortcuts (mutually exclusive):
  --search1                                  Alias for: --search --tree pars{1}
  --fast                                     Alias for: --search --tree pars{1} --opt-topology simplified --stop-rule kh-mult
  --allfast                                  Alias for: --all --tree pars{1} --opt-topology simplified --stop-rule kh-mult --bs-metric ebg
  ...
```

The options fall into these groups:

- **Commands** (only one per run): `--search`, `--bootstrap`, `--all`, `--support`, `--evaluate`, `--parse`, `--check`, `--start`, `--rfdist`, `--consense`, `--ancestral`, `--bsconverge`, `--pythia`, and others.
- **Command shortcuts**: `--fast`, `--allfast`, `--ebg`, `--pt`, ... (Section 4.5).
- **Input/output options**: `--msa`, `--tree`, `--prefix`, `--msa-format`, `--data-type`, `--redo`, `--nofiles`, and others.
- **Model options**: `--model`, `--brlen`, `--blmin`/`--blmax`, and others.
- **Topology search options**: `--spr-radius`, `--spr-cutoff`, `--lh-epsilon`, and others.
- **Bootstrapping options**: `--bs-trees`, `--bs-cutoff`, `--bs-metric`, and others.
- **Parallelization options**: `--threads`, `--workers`, and others.

---

## 3. Datasets

***Neisseria gonorrhoeae* cluster 33** (Inside `Neisseria_dataset/alignments/`): 53 bacterial genomes sampled in 2019–2021. The sampling date is part of each name (e.g. `SRR26353877_2019.9973`).

| File | Contents |
|---|---|
| `cluster_33_53.alignment.fasta.xz` | Whole-genome alignment (2.23 Mb), xz-compressed. Sections 4.2–4.8 |
| `cluster_33_53.gubbins_masked.fasta.xz` | The same alignment with the recombinant regions masked. Section 4.9 |

**Zika virus** (Inside folder `ZIKA/`): 704 complete genomes (10,820 aligned sites, ~3,200 site patterns, ~69 % invariant sites) in `alignment.fasta`, and `metadata.tsv` with one row per genome (accession, strain, sampling date, region, country, host, ...). The FASTA headers are the strain names, which link the two files. 

Comparing the two datasets:

| | *Neisseria* | Zika |
|---|---|---|
| Taxa | 53 | 704 |
| Sites / site patterns | 2,232,025 / 45,591 | 10,820 / 3,219 |
| Variable sites | 1,010 (0.05 %) | ~3,350 (31 %) |
| Challenge | low signal, recombination | many taxa, duplicate sequences |

---

## 4. Analysis of the *Neisseria* dataset

### 4.1 Folder layout

All results are already in `analysis/neisseria/`, one folder per step:

```
analysis/
├── scripts/                      # plotting scripts (Python + matplotlib)
└── neisseria/
    ├── 01_parse/                 # --parse
    ├── 02_default_search/        # default ML search, with model selection
    ├── 03_bootstrap_rbs/         # rapid bootstrap + supports
    ├── 04_allfast_ebg/           # --allfast: fast ML search + EBG supports
    ├── 05_comparison/            # tree comparisons
    ├── 06_recombination_masked/  # analysis of the masked alignment
    └── figures/
```

Timings are for a laptop (Intel Core Ultra 9, 16 cores, 32 GB RAM) running 4 threads. If you re-run a command whose results already exist, RAxML-NG stops with an error: add `--redo` to overwrite them, or choose another `--prefix`.

---

### 4.2 Parse the alignment (`--parse`)

Decompress the *Neisseria* alignment first (RAxML-NG cannot read compressed FASTA files). The `-k` flag keeps the `.xz` file:

```bash
xz -dk Neisseria_dataset/alignments/cluster_33_53.alignment.fasta.xz
```

**Good rule of thumb**: Always start with `--parse`. It checks the alignment and tells you how much memory and how many threads the analysis needs (~2 s for this alignment):

```bash
raxml-ng --parse --threads 4 \
  --msa Neisseria_dataset/alignments/cluster_33_53.alignment.fasta \
  --model DNA --prefix analysis/neisseria/01_parse/cluster_33_53.alignment.fasta \
  --redo
```

Output (main lines):
```
[00:00:00] Loaded alignment with 53 taxa and 2232025 sites
WARNING: Fully undetermined columns found: 154409
NOTE: Reduced alignment (with duplicates and gap-only sites/taxa removed)
NOTE: was saved to: .../01_parse/cluster_33_53.alignment.fasta.raxml.reduced.phy
Alignment sites / patterns: 2077616 / 45591
Invariant sites: 99.95 %
[00:00:02] Predicted difficulty: 0.50
* Estimated memory requirements                : 579 MB
* Recommended number of threads / MPI processes: 18
```

- **Undetermined columns** (gap or `N` in all genomes) are removed. The cleaned alignment is saved as `*.raxml.reduced.phy`, which we use from now on.
- **2,077,616 sites, but only 45,591 distinct patterns.** RAxML-NG computes the likelihood once per pattern, so a 2 Mb alignment is cheap to analyse.
- **Difficulty 0.50** is the **Pythia** score: a prediction, before any tree search, of how hard the dataset is, from 0 (easy: one clear best tree, high supports) to 1 (hard: many near-equally good trees, low supports). 0.5 is high for 53 taxa; Sections 4.8–4.9 explain why. The score varies slightly from run to run.
- The parsed alignment is also saved in binary form (`*.raxml.rba`), which loads much faster and can be used as `--msa` input, e.g. `raxml-ng --fast --msa analysis/neisseria/01_parse/cluster_33_53.alignment.fasta.raxml.rba --model DNA --nofiles`.

---

### 4.3 Default ML tree search (with model selection)

```bash
raxml-ng --msa analysis/neisseria/01_parse/cluster_33_53.alignment.fasta.raxml.reduced.phy \
  --model DNA --threads 4 --seed 0 --prefix analysis/neisseria/02_default_search/test \
  --redo
```

- No command is given, so RAxML-NG runs the default `--search`.
- `--model DNA`: select the best model automatically. `--seed 0`: makes the run reproducible.
- It takes ~10 min. The output files are in `analysis/neisseria/02_default_search/`:

| File | Contents |
|---|---|
| `test.raxml.bestTree` | The best ML tree |
| `test.raxml.bestTreeCollapsed` | The same tree, with near-zero branches collapsed (branches the data cannot resolve) |
| `test.raxml.bestModel` | The selected model with its optimized parameters (can be reused with `--model`) |
| `test.raxml.mlTrees` | The final trees of all searches |
| `test.raxml.log` | The full log |

#### Model selection

RAxML-NG compares candidate models on a parsimony tree and keeps the best one by BIC (from the log):

```
[00:01:15] [  4T] Evaluated model (  5/482) GTR+FO        LogLH = -2907553.108813  BIC = 5816720.904839
[00:01:16] [  4T] Evaluated model (  6/482) GTR+FO+I      LogLH = -2901510.310290  BIC = 5804649.854524
[00:01:18] [  4T] Evaluated model (  7/482) GTR+FO+G4     LogLH = -2905688.637898  BIC = 5813006.509739
[00:01:20] [  4T] Evaluated model (  8/482) GTR+FO+I+G4   LogLH = -2899511.426066  BIC = 5800666.632807
...
Best model(s):
Partition #0: K81+FO+R2 (LogLH = -2897961.400483  BIC = 5797522.941447)
```

> **Does the model matter?** For DNA, hardly: use `--model GTR+G` (or `GTR+I+G`), or let RAxML-NG choose with `--model DNA`, and don't worry more. For amino acid data the model matters more: use model selection (`--model AA`) or pick the matrix that matches your data (mitochondrial, viral, ...).

#### Adaptive search

The default search adapts to the difficulty score: the harder the dataset, the more starting trees. Here it used 13 (4 random, 9 parsimony). All 13 searches ended in different trees with similar likelihoods:

```bash
raxml-ng --rfdist --tree analysis/neisseria/02_default_search/test.raxml.mlTrees \
  --prefix analysis/neisseria/05_comparison/rf_13searches \
  --redo
```

Output (main lines):
```
Average relative RF distance in this tree set: 0.467436
Number of unique topologies in this tree set: 12
```

12 of the 13 trees are different, and on average they differ in 47 % of their branches. This is what "difficult" means in practice.

---

### 4.4 Rapid bootstrap and support values

> **Pre-computed, do not run during the session (~3h20).** The results are in `analysis/neisseria/03_bootstrap_rbs/`.

```bash
raxml-ng --bootstrap --bs-metric rbs \
  --msa analysis/neisseria/01_parse/cluster_33_53.alignment.fasta.raxml.reduced.phy \
  --model analysis/neisseria/02_default_search/test.raxml.bestModel \
  --threads 6 --seed 0 --prefix analysis/neisseria/03_bootstrap_rbs/rbs \
  --redo
```

- `--bs-metric rbs`: rapid bootstrap, a faster version of the standard bootstrap. (The default option is `--bs-metric fbs`, that is, the Felsenstein's bootstrap, which is much slower).
- `--model ...bestModel`: reuse the model of the previous step. `--model GTR+G` would work just as well.
- By default, RAxML-NG stops when the supports no longer change (**bootstopping**), with a maximum of 1000 replicates. Here it needed all 1000. You can check convergence on any set of bootstrap trees:

```bash
raxml-ng --bsconverge --bs-trees analysis/neisseria/03_bootstrap_rbs/rbs.raxml.bootstraps \
  --prefix analysis/neisseria/05_comparison/rbs_bsconverge --seed 0 \
  --redo
```

Output (main lines):
```
 # trees        avg WRF       avg WRF in %       # perms: wrf <= 3.00 %     converged?
      50        204.737              8.539                            0        NO
     500        666.144              2.665                          728        NO
    1000        934.424              1.869                          993        YES
```

Finally, **map the bootstrap supports onto the ML tree:**

```bash
raxml-ng --support \
  --tree analysis/neisseria/02_default_search/test.raxml.bestTreeCollapsed \
  --bs-trees analysis/neisseria/03_bootstrap_rbs/rbs.raxml.bootstraps \
  --prefix analysis/neisseria/03_bootstrap_rbs/rbs_support \
  --redo
```

The result, `rbs_support.raxml.support`, is the ML tree with supports (open it in FigTree or iTOL). **Supports are low:** median 27 %; only 3 of 50 branches have ≥ 70 %.

`--all` runs the search, the bootstrap (FBS) and the support mapping in one command. The user may also use: `--all --bs-metric rbs` for Adaptive search + RBS + support mapping.

---

### 4.5 The fast way: `--fast`, EBG and `--allfast`

- `--fast`: a much faster ML search (one starting tree, simpler search), for large datasets or a quick first look.
- **EBG** (Educated Bootstrap Guesser): predicts bootstrap supports with machine learning, in seconds, without computing bootstrap replicates.
- `--allfast` = `--fast` + EBG supports.

```bash
raxml-ng --allfast \
  --msa analysis/neisseria/01_parse/cluster_33_53.alignment.fasta.raxml.reduced.phy \
  --model DNA --threads 4 --seed 0 \
  --prefix analysis/neisseria/04_allfast_ebg/test_fast\
  --redo
```

It takes **~1 min**, instead of ~10 min + ~3h20. The results are in `analysis/neisseria/04_allfast_ebg/`; the tree with EBG supports is `test_fast.raxml.supportEBG`. The best tree has almost the same log-likelihood as the default search (−2,897,749.68 vs −2,897,749.38).

---

### 4.6 How different are the two ML trees?

The Robinson–Foulds (RF) distance counts the branches found in only one of the two trees:

```bash
cat analysis/neisseria/02_default_search/test.raxml.bestTreeCollapsed \
    analysis/neisseria/04_allfast_ebg/test_fast.raxml.bestTreeCollapsed \
    > analysis/neisseria/05_comparison/ml_vs_fast.collapsed.nw

raxml-ng --rfdist --tree analysis/neisseria/05_comparison/ml_vs_fast.collapsed.nw \
  --prefix analysis/neisseria/05_comparison/rf_collapsed \
  --redo
```

Output (main lines):
```
Average absolute RF distance in this tree set: 43.000000
Average relative RF distance in this tree set: 0.430000
```

The two trees differ in **43 % of their branches**, although their likelihoods are practically equal (re-scored under the same model, they differ by only 3 log-likelihood units). Notably, the ML trees inferred by the Adaptive (thorough) tree search differ, on average, in **46 % of their branches** (see above). Hence, the ML tree inferred by the fast heuristic is not that different from those.

A tanglegram shows two trees face to face, with lines linking the same genome. Tools: R (`phytools::cophylo`, `dendextend::tanglegram`), Dendroscope, or our Python script, which needs `matplotlib`: **(No need to execute it)**.

```bash
conda create -n raxml-tutorial -c conda-forge python=3.12 matplotlib numpy
conda activate raxml-tutorial

python analysis/scripts/tanglegram.py \
    analysis/neisseria/02_default_search/test.raxml.bestTreeCollapsed \
    analysis/neisseria/04_allfast_ebg/test_fast.raxml.bestTreeCollapsed \
    analysis/neisseria/figures/tanglegram_default_vs_allfast.png \
    --left-support analysis/neisseria/03_bootstrap_rbs/rbs_support.raxml.support \
    --right-support analysis/neisseria/04_allfast_ebg/test_fast.raxml.supportEBG \
    --left-title "Default search + RBS support" --right-title "--allfast + EBG support"
```

![Tanglegram: default ML tree with RBS supports (left) vs --allfast ML tree with EBG supports (right)](analysis/neisseria/figures/tanglegram_default_vs_allfast.png)

*Figure 1. Left: default ML tree with rapid bootstrap supports. Right: `--allfast` ML tree with EBG supports. Lines connect the same genome, coloured by sampling year. Thick purple branches are absent from the other tree.*

The well-supported clades (e.g. 97/90, 72/77) are the same in both trees. **All conflicting branches have low support** (mostly 0–20 %): the two searches resolved the uncertain parts of the tree differently. Neither tree is wrong.

---

### 4.7 Rapid bootstrap vs EBG (No need to execute it)

To compare the two support methods, we map the bootstrap trees onto the `--allfast` tree (which has the EBG supports) and plot one against the other:

```bash
raxml-ng --support --tree analysis/neisseria/04_allfast_ebg/test_fast.raxml.bestTree \
  --bs-trees analysis/neisseria/03_bootstrap_rbs/rbs.raxml.bootstraps \
  --prefix analysis/neisseria/05_comparison/allfast_tree_rbs \
  --redo

python analysis/scripts/compare_support.py \
    analysis/neisseria/05_comparison/allfast_tree_rbs.raxml.support \
    analysis/neisseria/04_allfast_ebg/test_fast.raxml.supportEBG \
    analysis/neisseria/figures/support_rbs_vs_ebg.png --label-a RBS --label-b EBG
```

![RBS vs EBG support values on the same tree, and support vs branch length](analysis/neisseria/figures/support_rbs_vs_ebg.png)

*Figure 2. Left: rapid bootstrap (x) vs EBG (y) supports for the 50 branches of the `--allfast` tree. Right: support vs branch length.*

| | Rapid bootstrap (~3h20) | EBG (~1 min) |
|---|---|---|
| Median support | 20 % | 21 % |
| Branches ≥ 50 % | 12 | 10 |
| Branches ≥ 70 % | 3 | 2 |

- **EBG reproduces the bootstrap supports well** (correlation 0.93, mean difference 6.6 points), in a fraction of the time. For a final, published tree, a real bootstrap is still the reference.
- **Short branches have low support** (right panel), so collapsing near-zero branches and collapsing weakly supported branches give similar trees.

---

### 4.8 Why is this dataset difficult?

A difficulty score of ~0.5, 12 different trees from 13 searches, low supports and bootstopping at 1000 replicates all have two causes:

1. **Very little signal.** The genomes are very similar: 1,010 variable sites, of which only 449 are informative, for 50 branches. Many branches rest on 1–3 sites.
2. **Recombination.** *N. gonorrhoeae* exchanges DNA frequently, so different parts of the genome have different histories. A single tree averages over these conflicting signals.

---

### 4.9 After removing recombination

Now we repeat the analysis on the recombination-free alignment, in which the recombinant regions were masked with Gubbins. Decompress it in the same way:

```bash
xz -dk Neisseria_dataset/alignments/cluster_33_53.gubbins_masked.fasta.xz
```

This creates `Neisseria_dataset/alignments/cluster_33_53.gubbins_masked.fasta`. Parse it, run `--allfast`, and compare the new tree with the one of Section 4.5:

```bash
raxml-ng --parse --msa Neisseria_dataset/alignments/cluster_33_53.gubbins_masked.fasta \
  --model DNA --threads 4 --seed 40 \
  --prefix analysis/neisseria/06_recombination_masked/parse_masked \
  --redo
```

Output (main lines):
```
Alignment sites / patterns: 2076812 / 46185
Invariant sites: 99.98 %
[00:00:02] Predicted difficulty: 0.42
```

```bash
raxml-ng --allfast --msa Neisseria_dataset/alignments/cluster_33_53.gubbins_masked.fasta \
  --model GTR+G --threads 4 --seed 0 \
  --prefix analysis/neisseria/06_recombination_masked/masked \
  --redo

cat analysis/neisseria/04_allfast_ebg/test_fast.raxml.bestTreeCollapsed \
  analysis/neisseria/06_recombination_masked/masked.raxml.bestTreeCollapsed \
  > analysis/neisseria/06_recombination_masked/original_vs_masked.collapsed.nw

raxml-ng --rfdist \
  --tree analysis/neisseria/06_recombination_masked/original_vs_masked.collapsed.nw \
  --prefix analysis/neisseria/06_recombination_masked/rf_original_vs_masked \
  --redo
```

| `--allfast` on ... | Original alignment | Recombination masked |
|---|---|---|
| Variable / informative sites | 1,010 / 449 | 499 / 256 |
| Difficulty | ~0.5 | ~0.4 |
| EBG support: median | 21 % | 26 % |
| Branches with EBG ≥ 50 % | 10 | 12 |

- **Removing recombination improves the results, but only slightly**: lower difficulty, slightly higher supports.
- **The tree changes a lot** (relative RF distance 0.89 between the two trees): recombination pulls the tree towards groupings that reflect DNA exchange rather than descent.
- **The dataset remains difficult.** Masking removes half of the variable sites; the remaining ~5 informative sites per branch are too few to resolve the tree well.

> How to detect and remove recombination yourself will be covered in one of the next tutorials.

---

## 5. Analysis of the Zika dataset

### 5.1 Data and folder layout

The Zika data are in a single archive. Unzip it into the `ZIKA/` folder:

```bash
unzip ZIKA/zika_dataset.zip -d ZIKA
```

This creates four files:

| File | Contents |
|---|---|
| `alignment.fasta` | 704 complete genomes (10,820 sites) |
| `metadata.tsv` | One row per genome: accession, strain, sampling date, region, country, ... |
| `alignment_downsampled.fasta` | 150 genomes selected from `alignment.fasta` (Section 5.2) |
| `metadata_downsampled.tsv` | The metadata of these 150 genomes |

All results are already in `analysis/zika/`, one folder per step:

```
analysis/zika/
├── 01_parse/          # --parse of the original and the downsampled alignments
├── 02_ml_search/      # the four ML tree searches (default and --fast, original and downsampled)
├── 03_bootstrap_rbs/  # rapid bootstrap (downsampled alignment) + supports
├── 04_ebg/            # EBG supports (downsampled alignment)
├── 05_comparison/     # tree and support comparisons
└── figures/
```

---

### 5.2 Downsampling the alignment (No need to execute it)

Viral outbreak datasets are typically **oversampled**: many genomes are identical or differ by a few mutations only. Here, 54 genomes are exact duplicates, and most of the 704 genomes come from the 2015–2016 epidemic in the Americas. Such genomes add many taxa, but almost no phylogenetic signal: the tree search becomes slower and harder, and the tree gets many unresolved (near-zero) branches.

**Aim**: keep a smaller alignment that preserves the diversity of the dataset. Our script `analysis/scripts/downsample.py`:

1. computes the number of differences (SNPs) between all pairs of genomes;
2. groups identical and near-identical genomes into 145 clusters;
3. keeps one genome per cluster (the one with the least missing data);
4. keeps 5 exact duplicates on purpose (Section 5.3).

`alignment_downsampled.fasta` is already provided. To reproduce it (the script also needs `scipy`: `conda install -n raxml-tutorial -c conda-forge scipy`):

```bash
python analysis/scripts/downsample.py \
    ZIKA/alignment.fasta ZIKA/metadata.tsv \
    ZIKA/alignment_downsampled.fasta ZIKA/metadata_downsampled.tsv \
    -n 150 -d 5
```

`-n`: number of genomes to keep. `-d`: number of exact duplicates to keep.

---

### 5.3 Parse the two alignments

```bash
raxml-ng --parse --msa ZIKA/alignment.fasta \
  --model GTR+G+I --threads 4 --seed 0 \
  --prefix analysis/zika/01_parse/parse_original \
  --redo

raxml-ng --parse --msa ZIKA/alignment_downsampled.fasta \
  --model GTR+G+I --threads 4 --seed 0 \
  --prefix analysis/zika/01_parse/parse_downsampled \
  --redo
```

Output (main lines), original alignment:
```
[00:00:00] Loaded alignment with 704 taxa and 10820 sites
WARNING: Duplicate sequences found: 54
NOTE: Duplicate sequences were removed, but will be regrafted into the final tree.
Alignment sites / patterns: 10819 / 3219
[00:00:00] Predicted difficulty: 0.60
```

Downsampled alignment:
```
[00:00:00] Loaded alignment with 150 taxa and 10820 sites
WARNING: Sequences SG_032 and SG_040 are exactly identical!
...
WARNING: Duplicate sequences found: 5
NOTE: Duplicate sequences were removed, but will be regrafted into the final tree.
Alignment sites / patterns: 10815 / 2195
[00:00:00] Predicted difficulty: 0.38
```

- **Downsampling lowers the difficulty from 0.60 to 0.38.** This is not simply because there are fewer taxa: random subsets of 150 genomes have a difficulty of 0.60–0.64. The improvement comes from removing the near-identical genomes.
- **The 5 duplicates were left on purpose**, to show the `--extra seq-dup-regraft` option. With this option, RAxML-NG removes the duplicates before the tree search (fewer taxa, faster search), and inserts them back into the final tree, next to their identical sequence. Without it, `--search` keeps the duplicates during the search.

---

### 5.4 ML tree searches: original vs downsampled alignment

We run the default and the `--fast` search on both alignments:

```bash
# Default search, original alignment (~34 min, No need to execute it)
raxml-ng --msa ZIKA/alignment.fasta --model GTR+G+I --threads 4 --seed 0 \
  --extra seq-dup-regraft \
  --prefix analysis/zika/02_ml_search/inference_original \
  --redo

# --fast search, original alignment
raxml-ng --fast --msa ZIKA/alignment.fasta --model GTR+G+I --threads 4 --seed 0 \
  --extra seq-dup-regraft \
  --prefix analysis/zika/02_ml_search/inference_fast_original \
  --redo

# Default search, downsampled alignment
raxml-ng --msa ZIKA/alignment_downsampled.fasta --model GTR+G+I --threads 4 --seed 0 \
  --extra seq-dup-regraft \
  --prefix analysis/zika/02_ml_search/inference_default_downsampled \
  --redo

# --fast search, downsampled alignment
raxml-ng --fast --msa ZIKA/alignment_downsampled.fasta --model GTR+G+I --threads 4 --seed 0 \
  --extra seq-dup-regraft \
  --prefix analysis/zika/02_ml_search/inference_fast_downsampled \
  --redo
```

| | Original (704 taxa) | Downsampled (150 taxa) |
|---|---|---|
| Default search (13 starting trees) | **~34 min** (2,024 s) | ~3 min (183 s) |
| `--fast` search (1 starting tree) | 42 s | **4 s** |
| Near-zero branches in the best tree | 303 (default) / 307 (`--fast`) | 34 / 34 |

- From **~34 min to 4 s**: downsampling and `--fast` together make the analysis ~500 times faster.
- On the downsampled alignment, the default and the `--fast` searches give **the same tree** (collapsed trees: RF distance 0).
- On the original alignment, 43 % of the branches of the best tree are near-zero: the data cannot resolve them.

The 13 searches of the default run show the same difference:

```bash
raxml-ng --rfdist --tree analysis/zika/02_ml_search/inference_original.raxml.mlTrees \
  --prefix analysis/zika/05_comparison/rf_13searches_original \
  --redo

raxml-ng --rfdist --tree analysis/zika/02_ml_search/inference_default_downsampled.raxml.mlTrees \
  --prefix analysis/zika/05_comparison/rf_13searches_downsampled \
  --redo
```

The average relative RF distance between the 13 trees is **0.25** for the original alignment, and **0.08** for the downsampled one.

---

### 5.5 How different are the four ML trees? (No need to execute it)

To compare the four trees, we restrict them to the 150 taxa of the downsampled alignment, and we check which clades (splits) they share. Our script `compare_splits.py` does this, and also groups the clades by their **diameter** (the largest number of SNPs between two genomes of the clade): a large diameter means a deep lineage, a small one means a group of near-identical genomes.

```bash
python analysis/scripts/compare_splits.py --outgroup p6740 \
    --metadata ZIKA/metadata.tsv --alignment ZIKA/alignment_downsampled.fasta \
    --out analysis/zika/05_comparison/splits_4trees \
    default_original=analysis/zika/02_ml_search/inference_original.raxml.bestTreeCollapsed \
    fast_original=analysis/zika/02_ml_search/inference_fast_original.raxml.bestTreeCollapsed \
    default_downsampled=analysis/zika/02_ml_search/inference_default_downsampled.raxml.bestTreeCollapsed \
    fast_downsampled=analysis/zika/02_ml_search/inference_fast_downsampled.raxml.bestTreeCollapsed
```

Relative RF distances (150 taxa, collapsed trees):

| | default, original | `--fast`, original | default, downsampled | `--fast`, downsampled |
|---|---|---|---|---|
| default, original | – | 0.04 | 0.04 | 0.04 |
| `--fast`, original | | – | 0.08 | 0.08 |
| default, downsampled | | | – | 0.00 |

- **All four trees are very similar**: 100 clades are found in all four trees (out of 110–113 per tree).
- **The stable parts.** The deep lineages are the same in all trees (36 of the 37 clades with a diameter > 100 SNPs). These include the order of the Asian lineages (Malaysia 1966, Thailand 2006, ...), the Asian lineage of 2016–2024 and the Pacific–American lineage (French Polynesia 2013 and the American epidemic).
- **The unstable parts.** Almost all differences are inside the 2015–2016 American epidemic:
  - a single genome (`800/16`, Brazil 2016) is placed in different clades by the `--fast` search on the original alignment. This one genome explains most of the 12 clades that differ between the two trees of the original alignment;
  - inside the 2016 Central American cluster (Nicaragua, Mexico, Honduras, ...), the small clades are grouped differently in the trees of the original and of the downsampled alignment.
- **Why there?** The genomes of the epidemic were sampled within months of each other and differ by very few mutations. The data contain too little information to order them, so different searches resolve them differently, or not at all (near-zero branches).

The same holds on the full trees (704 taxa): the default and the `--fast` trees of the original alignment differ in 7 % of their clades, and most of the differences are inside the densely sampled outbreaks of 2016 (Singapore, Nicaragua, Colombia, Puerto Rico/Brazil).

The tanglegram compares the default tree of the original alignment (restricted to the 150 taxa) with the `--fast` tree of the downsampled alignment. Tips are coloured by sampling region:

```bash
python analysis/scripts/tanglegram.py \
    analysis/zika/02_ml_search/inference_original.raxml.bestTreeCollapsed \
    analysis/zika/02_ml_search/inference_fast_downsampled.raxml.bestTreeCollapsed \
    analysis/zika/figures/tanglegram_default_original_vs_fast_downsampled.png \
    --prune --outgroup p6740 --no-labels \
    --metadata ZIKA/metadata.tsv --color-by region \
    --clade "Pacific-American lineage=13833_O,Chiba/S36/2016" \
    --clade "Asian lineage 2016-2024=00583/17,MU_DMSC_2/2016" \
    --left-title "Default search, original MSA (pruned to 150 taxa)" \
    --right-title "--fast, downsampled MSA"
```

![Tanglegram: default ML tree of the original alignment (pruned to 150 taxa) vs --fast ML tree of the downsampled alignment](analysis/zika/figures/tanglegram_default_original_vs_fast_downsampled.png)

*Figure 3. Left: default ML tree of the original alignment, restricted to the 150 taxa of the downsampled alignment. Right: `--fast` ML tree of the downsampled alignment. Lines connect the same genome, coloured by sampling region. Thick purple branches are absent from the other tree. Grey bands: the two main lineages. Both trees are displayed rooted on the oldest genome (Malaysia, 1966).*

The backbone and the main lineages are identical. The few conflicting branches (purple) and crossing lines are concentrated at the bottom, inside the 2016 Central American cluster (orange).

---

### 5.6 Rapid bootstrap vs EBG on the downsampled alignment

Rapid bootstrap (~14 min, No need to execute it), and mapping of the supports onto the ML tree:

```bash
raxml-ng --bootstrap --bs-metric rbs \
  --msa ZIKA/alignment_downsampled.fasta --model GTR+G+I --threads 4 --seed 0 \
  --extra seq-dup-regraft \
  --prefix analysis/zika/03_bootstrap_rbs/rbs_downsampled \
  --redo

raxml-ng --support \
  --tree analysis/zika/02_ml_search/inference_fast_downsampled.raxml.bestTree \
  --bs-trees analysis/zika/03_bootstrap_rbs/rbs_downsampled.raxml.bootstraps \
  --threads 4 --prefix analysis/zika/03_bootstrap_rbs/rbs_support \
  --redo
```

Bootstopping stopped after **400 replicates** (log: `Bootstrapping converged after 400 replicates.`), instead of 1000 for *Neisseria*. Convergence check:

```bash
raxml-ng --bsconverge \
  --bs-trees analysis/zika/03_bootstrap_rbs/rbs_downsampled.raxml.bootstraps \
  --prefix analysis/zika/05_comparison/rbs_bsconverge --seed 0 --threads 4 \
  --redo
```

Output (main lines):
```
 # trees        avg WRF       avg WRF in %       # perms: wrf <= 3.00 %     converged?
      50        369.386              5.026                            0        NO
     300       1025.736              2.326                          947        NO
     400       1162.246              1.977                          998        YES
```

EBG supports on the ML tree of the default search (~4 s):

```bash
raxml-ng --ebg --msa ZIKA/alignment_downsampled.fasta --model GTR+G+I \
  --tree analysis/zika/02_ml_search/inference_default_downsampled.raxml.bestTree \
  --threads 4 --seed 0 --prefix analysis/zika/04_ebg/ebg_downsampled \
  --redo
```

To compare the two, we map the bootstrap trees onto the same tree as EBG (No need to execute it):

```bash
raxml-ng --support \
  --tree analysis/zika/02_ml_search/inference_default_downsampled.raxml.bestTree \
  --bs-trees analysis/zika/03_bootstrap_rbs/rbs_downsampled.raxml.bootstraps \
  --threads 4 --prefix analysis/zika/05_comparison/rbs_on_ebg_tree \
  --redo

python analysis/scripts/compare_support.py \
    analysis/zika/05_comparison/rbs_on_ebg_tree.raxml.support \
    analysis/zika/04_ebg/ebg_downsampled.raxml.supportEBG \
    analysis/zika/figures/support_rbs_vs_ebg.png --label-a RBS --label-b EBG
```

![RBS vs EBG support values on the same tree, and support vs branch length](analysis/zika/figures/support_rbs_vs_ebg.png)

*Figure 4. Left: rapid bootstrap (x) vs EBG (y) supports for the 147 internal branches of the ML tree of the downsampled alignment. Right: support vs branch length.*

| | Rapid bootstrap (~14 min) | EBG (~4 s) |
|---|---|---|
| Median support | 89 % | 79 % |
| Branches ≥ 70 % | 94 | 86 |
| Branches ≥ 95 % | 68 | 60 |

- **EBG is close to the rapid bootstrap** (correlation 0.90, mean difference 7.6 points), and slightly more conservative.
- **Supports are much higher than for *Neisseria*** (median 89 % vs 20 %): the downsampled Zika alignment has a clear signal.
- **The low supports are on near-zero branches** (right panel, left column of points): these are the branches that are collapsed in `bestTreeCollapsed`.

