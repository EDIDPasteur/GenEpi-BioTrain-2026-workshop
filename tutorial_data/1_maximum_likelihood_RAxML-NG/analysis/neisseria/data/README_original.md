# Workshop materials: *N. gonorrhoeae* cluster 33

Jordi Sevilla-Fortuny, EDID group, Institut Pasteur

53 genomes sampled 2 July 2019 – 17 May 2021. Tip names are `SRRxxxxx_<decimal date>`; in BEAUti, take the date as the part after the last `_`, as a number.

The folder has two parts:

- **`gubbins_tutorial_materials/`**: for the participants (alignments, Phandango files and the BEAST outputs).
- **`teacher_materials/`**: the BEAST XMLs, the same outputs, the birth–death trajectories and the report.

## `gubbins_tutorial_materials/`

### `alignments/`

| File | Contents |
|---|---|
| `cluster_33_53.alignment.fasta.xz` | Whole-genome alignment (53 × 2.23 Mb), xz-compressed (1 MB; `xz -dk` gives the 118 MB FASTA) |
| `cluster_33.raw.snps.fasta` | Raw SNPs: `snp-sites` on the whole-genome alignment, recombination kept (1,010 SNPs) |
| `cluster_33.gubbins.snps.fasta` | SNPs after removing recombination with Gubbins 3.4.3: `snp-sites -c` on the masked alignment (192 SNPs) |
| `cluster_33.fconst` | Constant sites A,C,G,T (`snp-sites -C` on the whole-genome alignment), the same for both alignments |

### `phandango/`

Drag the files into https://jameshadfield.github.io/phandango/

| File | Contents |
|---|---|
| `cluster_33_53_gubbins.final_tree.tre` | Gubbins tree (branch lengths in substitutions) |
| `cluster_33_53_gubbins.recombination_predictions.gff` | Recombination blocks found by Gubbins |
| `NC_011035.1.gff` | Gene annotation of the reference genome (*N. gonorrhoeae* NCCP11945, NCBI RefSeq), shown as a gene track; the recombination GFF uses the same coordinates |

> [!NOTE]
> **Running Gubbins.** These files come from Gubbins 3.4.3 run on the whole-genome alignment (reference-based, so its positions are the coordinates of NC_011035.1). Install with `conda install -c bioconda gubbins snp-sites`, then, inside `alignments/`:
>
> ```bash
> xz -dk cluster_33_53.alignment.fasta.xz                                  # 118 MB FASTA
> run_gubbins.py --threads 4 --prefix cluster_33_53_gubbins cluster_33_53.alignment.fasta
> ```

### `beast/`

Pre-computed outputs of the two birth–death runs used in the tutorial (raw SNPs and recombination removed). The `.mcc.tree` files are the maximum clade credibility trees (TreeAnnotator, 10 % burn-in, median node heights). File names follow the Tutorial 7 manual; see the table under `teacher_materials/` for the model.

| Folder | Files |
|---|---|
| `raw/` | `cluster_33.raw.log`, `cluster_33.raw.trees`, `cluster_33.raw.mcc.tree` |
| `gubbins/` | `cluster_33.gubbins.log`, `cluster_33.gubbins.trees`, `cluster_33.gubbins.mcc.tree` |

## `teacher_materials/`

| File | Contents |
|---|---|
| `cluster_33_53_report.html` | Report comparing all analyses (open in a browser) |

### `beast/`

One folder per run, grouped by dataset (`raw`, `gubbins`) and tree prior (`bd` = birth–death, `coal` = coalescent), each with the run's `.xml`, `.log` and `.trees`, named `cluster_33_53.<raw|gubbins>.<bdmmprime|coalexp>.*` (the `bd` logs and trees are the same as the participants' copies). BEAST 2.7.8; packages needed: BDMM-Prime, SA and feast (birth–death), feast (coalescent). Each XML reads its alignment from `../../../../gubbins_tutorial_materials/alignments/`, so run BEAST from inside the run's folder.

All runs: HKY + Γ (4 rate categories) with empirical base frequencies, strict clock, constant sites added to the SNP alignment (`cluster_33.fconst`). They log every 10,000 states; the summaries in the report use a 10 % burn-in.

| Folder | Analysis | States | Notes |
|---|---|---|---|
| `raw/bd/` | Birth–death (BDMM-Prime, one deme, constant Re, become-uninfectious rate δ = 4/year fixed), raw SNPs. The sampling proportion is estimated from the first sample onwards and fixed to 0 before it (change time 1.8741 years before the last sample). | 50 M | Last 50 M states of a 184 M chain (the likelihood was still climbing during the first ~40 M), renumbered 0–50 M |
| `gubbins/bd/` | Same birth–death model, recombination removed. Also has `.traj`: prevalence trajectories, one every 500,000 states | 79 M | Stopped once all ESS > 200 |
| `raw/coal/` | Exponential-growth coalescent (growth rate r ~ Laplace(0, 1) per year; Re logged), raw SNPs | 17 M | Stopped once all ESS > 200 |
| `gubbins/coal/` | Exponential-growth coalescent, recombination removed | 200 M | Likelihood and posterior ESS < 200 (slow drift of the likelihood) |
