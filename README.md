# GenEpi-BioTrain-2026-workshop

## Phylodynamic methods for infectious diseases

Face-to-face course, **7-9 December 2026**, Institut Pasteur, Paris, in collaboration with ECDC (GenEpi-BioTrain).

### Summary

A three-day, hands-on course on Bayesian phylodynamic analysis of viral and bacterial genomic data, for public health microbiologists, epidemiologists and bioinformaticians involved in genomic surveillance. Two datasets, one viral and one bacterial, are introduced on the first morning and used throughout the course. All Bayesian practicals use BEAST2.

Topics:

- Sequence alignment and quality, for viruses and for bacteria
- Metadata and the evolutionary processes that shape a dataset: sampling times, geography, recombination
- Maximum likelihood, substitution models and tree estimation
- The Bayesian paradigm and the full Bayesian phylodynamic model
- The molecular clock, temporal signal and diagnosing an MCMC run
- Epidemiological, phylogeographic and structured models
- Recombination and extrachromosomal elements: to remove or to model?
- Using agentic AI tools from the command line to set up phylodynamic models
- Interpreting results for public health, for viral and for bacterial analyses

Software:

| Tool | Used for | Link |
|---|---|---|
| RAxML-NG v2.0.4 | Maximum-likelihood trees (Tutorial 1) | <https://github.com/amkozlov/raxml-ng/releases/tag/2.0.4> |
| BEAST2 (with BEAUti and TreeAnnotator) | Bayesian phylodynamic analyses (Tutorials 2, 3, 4, 6) | <https://www.beast2.org> |
| Clockor2 (browser) | Root-to-tip regression for temporal signal (Tutorial 3) | <https://clockor2.github.io> |
| Beastiary (browser) | Inspecting MCMC log files (Tutorial 3 onwards) | <https://beastiary.wytamma.com> |
| Phyloplate (browser) | Viewing a BEAST2 XML as a plate diagram | <https://edidpasteur.github.io/phyloplate/> |
| OpenCode | Agentic coding tool (Tutorial 5) | <https://opencode.ai> |
| Gubbins | Recombination detection and removal (Tutorial 7) | <https://github.com/nickjcroucher/gubbins> |

A unix-style command line is needed: WSL on Windows, Terminal on macOS, or a Linux terminal. The BEAST2 packages needed for Tutorials 4 and 6 will be listed before the course.

Lecturers: Sebastian Duchene, Etienne Simon-Loriere, Julia Kende, John H Tay, Jordi Sevilla-Fortuny, Anastasios Togkousidis.

### Repository contents

| Path | Contents |
|---|---|
| [`tutorial_data/`](tutorial_data/) | Data and pre-cooked BEAST2 runs for Tutorials [1](tutorial_data/1_maximum_likelihood_RAxML-NG/), [2](tutorial_data/2_a_tour_of_beast/), [3](tutorial_data/3_setting_up_a_molecular_clock_in_beast/), [4](tutorial_data/4_comparing_coal_bd/), [5](tutorial_data/5_agentic_beast/),  [6](tutorial_data/6_phylogeography_in_beast/) and [7](tutorial_data/7_recomb_gubbins/) |
| [`lectures/`](lectures/) | Lecture slides (HTML is self-contained: download and open in a browser): Lectures [1](lectures/phyloworkshop_lecture_1.html), [3](lectures/phyloworkshop_lecture_3_JSF.html), [4](lectures/phyloworkshop_lecture_4.html), [5](lectures/phyloworkshop_lecture_5_SoftwareOverview.pptx), [7](lectures/phyloworkshop_lecture_7_Bayesian_paradigm.pdf), [9](lectures/phyloworkshop_lecture_9_Epidemiological_Models.pdf), [10](lectures/phyloworkshop_lecture_10_AgenticCoding.pptx), [11](lectures/phyloworkshop_lecture_11.html), [13](lectures/phyloworkshop_lecture_13_JSF.html) and [14](lectures/phyloworkshop_lecture_14.html) |
| [`workshop_docker.zip`](workshop_docker.zip) | Dockerfile and start-up scripts for the course software environment |

### Detailed program overview

Tutorials are in bold.

#### Monday 7 December

| Time | Activity | Lecturer |
|---|---|---|
| 09h00-09h30 | Welcome by ECDC | Priyanka Nannapaneni |
| 09h30-09h50 | 1. [Introduction: topics, tools to install, pathogens we will work on](lectures/phyloworkshop_lecture_1.html) | Sebastian Duchene |
| 09h50-10h20 | 2. [Sequence alignment and quality in viruses](lectures/phyloworkshop_lecture_02_virus_databases_alignments.pdf) | Etienne Simon-Loriere |
| 10h20-10h50 | 3. [Sequence alignment and quality in bacteria](lectures/phyloworkshop_lecture_3_JSF.html) | Jordi Sevilla-Fortuny |
| 10h50-11h05 | Coffee break | |
| 11h05-11h35 | 4. [Metadata and other evolutionary processes](lectures/phyloworkshop_lecture_4.html) | Sebastian Duchene |
| 11h35-12h00 | 5. [Software overview](lectures/phyloworkshop_lecture_5_SoftwareOverview.pptx) | John H Tay |
| 12h00-13h00 | Lunch | |
| 13h00-13h35 | 6. [Maximum likelihood and substitution models](lectures/phyloworkshop_lecture_6_Anastasis_ML.pdf) | Anastasios Togkousidis |
| 13h35-15h05 | **Tutorial 1**: [estimating a tree with RAxML-NG](tutorial_data/1_maximum_likelihood_RAxML-NG/) | Anastasios Togkousidis |
| 15h05-15h20 | Coffee break | |
| 15h20-16h00 | 7. [The Bayesian paradigm](lectures/phyloworkshop_lecture_7_Bayesian_paradigm.pdf) | Julia Kende |
| 16h00-17h00 | **Tutorial 2**: [a tour of BEAST2](tutorial_data/2_a_tour_of_beast/) | Julia Kende, Sebastian Duchene |

#### Tuesday 8 December

| Time | Activity | Lecturer |
|---|---|---|
| 09h00-09h45 | 8. [The molecular clock, including temporal signal, ESS and diagnosing the MCMC](lectures/phyloworkshop_lecture_8.html) | Sebastian Duchene |
| 09h45-10h00 | Coffee break | |
| 10h00-11h30 | **Tutorial 3**: [setting up a molecular clock in BEAST2](tutorial_data/3_setting_up_a_molecular_clock_in_beast/) | Sebastian Duchene, Etienne Simon-Loriere |
| 11h30-12h05 | 9. [Epidemiological models](lectures/phyloworkshop_lecture_9_Epidemiological_Models.pdf) | Julia Kende |
| 12h05-13h00 | Lunch | |
| 13h00-14h30 | **Tutorial 4**: [comparing coalescent and birth-death tree priors in BEAST2](tutorial_data/4_comparing_coal_bd/) | Jordi Sevilla-Fortuny, Julia Kende |
| 14h30-14h45 | Coffee break | |
| 14h45-15h15 | 10. [Agentic tools (lecture and demo)](lectures/phyloworkshop_lecture_10_AgenticCoding.pptx) | John H Tay |
| 15h15-16h15 | **Tutorial 5**: [setting up the CLI for agentic tools, and setting up a BEAST2 XML](tutorial_data/5_agentic_beast/) | John H Tay |

#### Wednesday 9 December

| Time | Activity | Lecturer |
|---|---|---|
| 08h30-09h10 | Epipulse data sharing | Priyanka Nannapaneni |
| 09h10-09h25 | 11. [Scalability (short lecture)](lectures/phyloworkshop_lecture_11.html) | Sebastian Duchene |
| 09h25-10h00 | 12. [Discrete and continuous phylogeography](lectures/phyloworkshop_lecture_12_Anastasis_phylogeography.pdf) | Anastasios Togkousidis |
| 10h00-10h30 | Coffee break | |
| 10h30-10h55 | 13. [Structured models](lectures/phyloworkshop_lecture_13_JSF.html) | Jordi Sevilla-Fortuny |
| 10h55-12h10 | **Tutorial 6**: [phylogeography in BEAST2](tutorial_data/6_phylogeography_in_beast/) ([slides](tutorial_data/6_phylogeography_in_beast/phyloworkshop_tutorial_6.html)) | Sebastian Duchene, Etienne Simon-Loriere |
| 12h10-12h45 | 14. [Recombination and extrachromosomal elements](lectures/phyloworkshop_lecture_14.html) | Sebastian Duchene, Jordi Sevilla-Fortuny |
| 12h45-13h50 | Lunch | |
| 13h50-15h10 | **Tutorial 7**: [recombination removal with Gubbins](tutorial_data/7_recomb_gubbins/) | Jordi Sevilla-Fortuny |
| 15h10-15h25 | Coffee break | |
| 15h25-15h45 | 15. Public health interpretations: bacterial analyses | Sebastian Duchene |
| 15h45-16h10 | 16. [Public health interpretations: virus analyses](lectures/phyloworkshop_lecture_16_caution_with_public_health_Interpretations_viruses.pdf) | Etienne Simon-Loriere |
| 16h10-16h35 | Wrap-up, evaluation and Q&A | All |
