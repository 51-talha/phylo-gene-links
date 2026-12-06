\# Reproducing Phylogenetic Prediction of Functional Gene Associations



A from-scratch reimplementation and validation of the statistical method in \*\*Barker D, Pagel M (2005), "Predicting functional gene links from phylogenetic-statistical analyses of whole genomes." \*PLoS Computational Biology\* 1(1): e3\*\* (doi:10.1371/journal.pcbi.0010003).



\## How this project was made



The code was written with AI assistance (Claude and ChatGPT). I ran, tested and debugged it, designed and interpreted the validation experiments, and documented where the results do and do not agree with the paper. The sections below describe what was verified and what was not.



\## The problem



Two genes that are gained or lost together across many species may be functionally linked. A simple across-species test (Fisher's exact test on presence/absence) treats species as independent, but they are not: if two genes were lost once in a distant ancestor, every descendant inherits the loss, and the test sees strong correlation from a single historical event. Barker and Pagel model gene presence/absence as a continuous-time Markov process along a phylogeny and test whether a model in which the two genes' rates depend on each other fits better than one in which they evolve independently.



\## Status



| Component | Status |

|---|---|

| Pagel (1994) independent and dependent models, Felsenstein pruning, maximum-likelihood fitting, likelihood-ratio test | Implemented from scratch (`src/discrete\_model.py`); unit checks pass (`src/test\_discrete\_model.py`) |

| Across-species Fisher baseline | Implemented (`src/across\_species.py`); reproduces the paper's across-species p-values exactly for both Figure 2 gene pairs |

| Behaviour on simulated data | Tested: with 8 tips the test has very low power; with 32 tips it detects strong coupling in 28 of 30 simulations (Section 2) |

| Reproduction of the paper's Figure 2 | Likelihood ratios agree with the paper's p-values to within about 2% when the paper's own null distribution is used; chi-square p-values do not agree (Section 3) |

| Orthology pipeline (NCBI RefSeq proteomes, reciprocal best BLAST hits) | Implemented and run; 14 of the 15 species are usable (Section 4) |

| Real-data analysis | Ribosomal proteins give no testable pairs; an RNAi gene set gives 3 pairs, none significant on the tree read from Figure 2 (Section 4) |

| Paraetric-bootstrap p-values | Implemented (`src/null\_simulation.py`); limited calibration check (Section 4) |

| Full-scale validation (10,551 protein pairs) | \*\*Not done\*\* |

| Maximum-likelihood branch lengths from sequence data | \*\*Not done\*\*; see the limitations in Section 5 |

| The paper's simulated null distribution (random protein pairs matched on tip frequencies) | \*\*Not done\*\*; its published gamma distribution is used in Section 3, and a parametric bootstrap in Section 4 |



\## Repository layout



```

src/discrete\_model.py       Q matrix, pruning likelihood, ML fitting, LR test

src/test\_discrete\_model.py  two checks on the model code

src/across\_species.py       Fisher's exact test baseline

src/null\_simulation.py      parametric-bootstrap p-values

src/validate\_figure1.py     power and false-positive experiment on simulated data

src/reproduce\_figure2.py    the paper's Figure 2 example

src/calibrate\_bootstrap.py  calibration check for the bootstrap

src/data\_acquisition.py     NCBI data and orthology pipeline

src/run\_analysis.py         pairwise analysis from a tree and a presence/absence matrix

data/                       query sequences, presence/absence matrices, trees (proteomes not included)

results/                    output tables and run logs



```





\## 2. Validation 1: does the test behave sensibly on simulated data?



\*\*Question.\*\* If gene pairs are simulated under known models, does the likelihood-ratio test (LRT) find coupling when it exists and stay quiet when it does not?



\*\*Setup\*\* (`src/validate\_figure1.py`, full output in `results/validation\_power.txt`). Gene pairs were simulated down a balanced binary tree (all branch lengths 1) from a root fixed at state 11, under two scenarios:



\- \*Independent\*: rates \[q12, q13, q31, q21] = \[0.2, 0.3, 0.25, 0.15].

\- \*Strongly coupled\*: each gene is gained quickly only when the other is present (rate 3.0, otherwise 0.1) and lost quickly only when the other is absent (rate 2.0, otherwise 0.1).



Each dataset was fitted with both models (10 restarts, rate upper bound 20), and the LRT p-value was taken from a chi-square distribution with 4 degrees of freedom. 30 datasets per scenario and tree size.



\*\*Results.\*\*



| Tree | Data | Mean LR | Significant at p < 0.05 |

|---|---|---|---|

| 8 tips | independent | 1.56 | 0/30 |

| 8 tips | coupled | 4.18 | 3/30 |

| 32 tips | independent | 3.83 | 2/30 |

| 32 tips | coupled | 21.93 | 28/30 |



\*\*Interpretation.\*\*



\- With 8 tips the test almost never detects even strong coupling (3/30). The dependent model has 8 rates and the data have 8 observations, so there is little to estimate from. With 32 tips it detects the coupling in 28/30 simulations, so the low power came from the size of the tree.

\- On independent data the false-positive rate is 0/30 with 8 tips and 2/30 (6.7%) with 32 tips, compatible with the nominal 5% given only 30 simulations.

\- The mean LR for independent data on 32 tips (3.83) is close to the value expected from chi-square with 4 degrees of freedom (4.0), but on 8 tips it is far below it (1.56). This is the small-tree failure of the chi-square approximation that the paper warns about, and it is why this project also computes bootstrap p-values (Section 4).

\- The dependent fit never had a lower likelihood than the independent fit (no negative raw LR in any run), because the dependent optimisation also starts from the independent solution.



\*\*Limitations of this experiment.\*\*



\- 30 simulations per cell is coarse: 28/30 is compatible with a true detection rate between roughly 80% and 98%.

\- Only one tree shape, one independent scenario and one coupling pattern were tested. The coupling was deliberately strong. In an earlier run with weak coupling (8 tips, 10 simulations) the mean LR was about 1.9 for independent data and about 2.0 for dependent data, and the test detected nothing in either case.

\- Simulation and fitting both used a root fixed at 11, which favours the test. The real-data analyses use a uniform root prior.

\- 28 to 30 of the 30 fits in every cell had at least one rate on a boundary of the allowed range. The LRT still behaves sensibly, but individual rate estimates should not be interpreted.

\- The file name `validate\_figure1.py` is historical. This script is a power experiment and does not reproduce the paper's Figure 1 schematic (one ancestral loss vs repeated losses with the same tip pattern).



\## 3. Validation 2: the paper's Figure 2 example



\*\*Question.\*\* Barker and Pagel illustrate the method with two real yeast gene pairs across 15 species. Can we reproduce their p-values?



\- \*\*CIN4/ORC3\*\*: across-species p = 0.0014, phylogenetic p = 0.13 (a probable false positive of the across-species test).

\- \*\*L9A/L42B\*\*: across-species p = 0.23, phylogenetic p = 0.035 (a probable false negative).



\*\*Inputs\*\* (`src/reproduce\_figure2.py`; full output in `results/figure2\_current\_output.txt`).



\- \*Presence/absence data\*: transcribed from Figure 2; all 15 rows for both pairs were checked against the figure.

\- \*Tree\*: the topology and approximate branch lengths were read by eye from the figure (scale bar 0.1 changes per nucleotide = 1.0 unit), so lengths are approximate. The paper used a single maximum-likelihood tree estimated from EF-1α and EF-2 sequences; we cannot recover its exact branch lengths.

\- \*Test\*: likelihood-ratio statistic (LR) from the independent and dependent models, 10 restarts.



\*\*Where the p-values come from.\*\* The paper says the chi-square approximation can fail on small trees and that the null distribution should be simulated. Its p-value cut-offs come from a gamma distribution, GAM(1.9, 1.4), fitted to the LRs of 6,393 random protein pairs. Using it as (shape 1.9, scale 1.4) reproduces the paper's own worked example (LR = 9.73 gives p < 0.007; we compute 0.0064). We therefore report p-values from this published null as well as from chi-square. We did not rebuild that null ourselves, as it needs the paper's random-pair data.



\*\*Results.\*\*



| Pair | Tree | Root | LR | p, chi-square | p, paper's null | Paper's p |

|---|---|---|---|---|---|---|

| CIN4/ORC3 | from figure | uniform | 4.739 | 0.315 | \*\*0.133\*\* | 0.13 |

| L9A/L42B | from figure | uniform | 7.141 | 0.129 | \*\*0.032\*\* | 0.035 |

| L9A/L42B | from figure | paper's rule\* | 7.464 | 0.113 | 0.026 | 0.035 |

| L9A/L42B | from figure | fixed at 11 | 6.616 | 0.158 | 0.044 | 0.035 |

| CIN4/ORC3 | all branches 1.0 | uniform | 7.990 | 0.092 | 0.019 | 0.13 |

| L9A/L42B | all branches 1.0 | uniform | 5.718 | 0.221 | 0.076 | 0.035 |



\*The paper fixes the root at "present" for any gene found on both sides of the root split (animals vs fungi). L42B is present on both sides, L9A is not, so the root is 01 or 11 with equal weight. For CIN4/ORC3 no gene qualifies, so a uniform root is used. The across-species p-values reproduce exactly (0.0014 and 0.2308).



\*\*Branch-length sensitivity.\*\* Each branch length was multiplied by a random factor and both pairs were re-analysed on 20 perturbed trees (uniform root). Entries are p-values from the paper's null, as min / median / max.



| Perturbation | CIN4/ORC3 | L9A/L42B |

|---|---|---|

| about +/-20% | 0.120 / 0.133 / 0.155 | 0.026 / 0.032 / 0.035 |

| about x0.5 to x2 | 0.087 / 0.127 / 0.210 | 0.013 / 0.032 / 0.045 |



\*\*Interpretation.\*\*



\- The paper's p-values correspond to LRs of about 4.8 and 7.0. Ours are 4.74 and 7.14, so the two LRs agree to within about 2%, and the paper's 0.13 and 0.035 lie inside the sensitivity ranges.

\- With chi-square, the same LRs give 0.315 and 0.129, and L9A/L42B looks non-significant. So the apparent failure to reproduce L9A/L42B came from the choice of null distribution and not from the likelihood calculation. This is the same small-tree failure of chi-square seen in Section 2.

\- The tree matters: with all branch lengths set to 1.0 the two p-values come out in the wrong order (0.019 and 0.076).



\*\*Caveats.\*\*



\- Two gene pairs is a weak test. The agreement is encouraging and does not show that our implementation equals the original software.

\- The paper's null was fitted to its own pipeline (tree, root rule, orthology calls). Applying it to our LRs is the natural comparison but an approximation.

\- The paper does not state explicitly that the Figure 2 p-values come from this null; this is our inference, supported by the match.

\- Our branch lengths are read by eye, and the tree topology was read at limited resolution.







\## 4. Real-data analysis



\### Data and orthology pipeline (`src/data\_acquisition.py`)



\- \*Species\*: the same 15 species as the paper, identified by NCBI taxonomy ID. Protein sequences are RefSeq proteomes downloaded with the NCBI Datasets tool. Three species are not exactly the paper's: our \*S. bayanus\* proteome is \*S. uvarum\*, \*Magnaporthe grisea\* is now named \*Pyricularia grisea\*, and \*S. kluyveri\* is \*Lachancea kluyveri\*.

\- \*Presence/absence\*: for each query gene (taken from a reference species), BLASTP finds the best hit in each target proteome. The hit is called an ortholog only if its best reverse hit in the reference proteome is the query gene or a near-identical copy (at least 95% identical, so recent duplicates such as RPL43A/RPL43B count as one group).

\- \*Incomplete proteomes\*: a proteome with fewer than 2,000 sequences is treated as \*\*missing data\*\*. This applies to \*S. kluyveri\*: the file we obtained has only 362 sequences (Swiss-Prot entries), so its cells are left empty and the likelihood integrates over both states. The paper notes the same problem for this species.

\- \*Tree\*: the NCBI taxonomy tree for the 15 species (`data/species\_tree\_ncbi\_taxonomy.nwk`). All branch lengths are 1, so it carries no divergence-time information. It also has unresolved groups (the four \*Saccharomyces\* sensu stricto species form one polytomy, and \*S. kluyveri\* and \*S. castellii\* join them in another), and its topology differs from the tree read from Figure 2 (for example, \*S. pombe\* sits outside the group formed by the budding yeasts and the filamentous fungi, and \*Magnaporthe\* groups with \*Neurospora\*).

\- This differs from the paper, which shortlisted hits with BLAST and then compared global (Needleman-Wunsch) alignment scores. We did not reproduce the paper's orthology calls.



\### Ribosomal proteins give nothing to test (`results/ribosomal\_run\_output.txt`)



We first used five large-subunit ribosomal protein genes (RPL9A, RPL42B, RPL30, RPL43A, RPL43B), following the paper's example. With the reciprocal-best-hit criterion, RPL9A, RPL42B and RPL30 are present in every species with data, RPL43A and RPL43B have identical profiles (both genes encode identical proteins: the same two yeast proteins are returned at 100% identity), and RPL43A is absent only in \*Aspergillus\* and \*Magnaporthe\*, which we could not explain (possibly annotation gaps). The analysis therefore tests \*\*zero gene pairs\*\*. These genes are essential and almost never lost, so they carry no co-evolution signal.



An earlier version of this project reported two significant ribosomal pairs. They came from a 70% identity cut-off that turned real orthologs in distant species (identity 47 to 75%) into false absences. Those results are withdrawn. The paper's own Figure 2 does show L9A absent in most non-yeast species, so its orthology criterion differs from ours; we did not determine how.







\### RNAi pathway genes (`results/rnai\_bootstrap\_results.csv`, `results/rnai\_bootstrap\_figure2tree.csv`)



We chose genes with real presence/absence variation: \*S. pombe\* \*\*DCR1\*\* (Dicer), \*\*AGO1\*\* (Argonaute), \*\*RDP1\*\* (RNA-directed RNA polymerase) and \*\*CLR4\*\* (histone H3K9 methyltransferase), with \*S. pombe\* as the reference species. CLR4 has the same profile as DCR1 and is dropped as a duplicate, leaving 3 pairs.



| Gene | Present | Absent |

|---|---|---|

| DCR1 | both animals, \*Cryptococcus\*, the 4 filamentous fungi, \*S. pombe\* | \*Candida\*, all 5 \*Saccharomyces\* |

| AGO1 | as DCR1, plus \*Candida\* and \*S. castellii\* | the other 4 \*Saccharomyces\* |

| RDP1 | \*C. elegans\*, \*Cryptococcus\*, the 4 filamentous fungi, \*S. pombe\* | \*Drosophila\*, \*Candida\*, all 5 \*Saccharomyces\* |



Most absences fall in the budding-yeast clade, which share one ancestor, the shared-ancestry situation the method is designed for.



\*\*Three ways of getting a p-value.\*\*



1\. \*Across-species Fisher test\* (ignores the tree).

2\. \*Chi-square\* with 4 degrees of freedom (unreliable on small trees, Section 2).

3\. \*Parametric bootstrap\* (`src/null\_simulation.py`): fit the independent model, simulate 200 datasets from it on the same tree (root sampled from its posterior given the data, same missing species), refit both models to each, and use p = (1 + count) / (1 + 200). We also give the p-value from the paper's published null (Section 3).



\*\*Two trees.\*\* The analysis was run on the tree read from Figure 2 (real relative branch lengths, resolved topology; the \*\*main\*\* analysis) and on the NCBI taxonomy tree (all branch lengths 1; a \*\*sensitivity check\*\*). The Figure 2 tree was chosen as the main analysis before its bootstrap results were seen.



\*\*Results, Figure 2 tree (main).\*\*



| Pair | Fisher p | LR | Chi-square p | Bootstrap p | Bootstrap FDR | Paper-null p |

|---|---|---|---|---|---|---|

| DCR1-AGO1 | 0.0150 | 4.15 | 0.386 | 0.0746 | 0.134 | 0.19 |

| DCR1-RDP1 | 0.0047 | 4.82 | 0.306 | 0.0896 | 0.134 | 0.13 |

| AGO1-RDP1 | 0.0699 | 3.37 | 0.498 | 0.1443 | 0.144 | 0.28 |



\*\*Results, NCBI taxonomy tree (sensitivity check).\*\*



| Pair | Fisher p | LR | Chi-square p | Bootstrap p | Bootstrap FDR | Paper-null p |

|---|---|---|---|---|---|---|

| DCR1-AGO1 | 0.0150 | 4.68 | 0.322 | 0.0597 | 0.0597 | 0.138 |

| DCR1-RDP1 | 0.0047 | 8.00 | 0.092 | 0.0149 | 0.0448 | 0.019 |

| AGO1-RDP1 | 0.0699 | 4.50 | 0.343 | 0.0547 | 0.0597 | 0.153 |



\*\*Interpretation.\*\*



\- \*\*No pair is significant on the main tree\*\* (bootstrap p of 0.07 to 0.14; paper-null p of 0.13 to 0.28). The only nominal hit, DCR1-RDP1 on the unit-branch tree (bootstrap FDR 0.045), disappears once real branch lengths are used. The result therefore depends on the tree, and we do \*\*not\*\* claim an RNAi association.

\- The across-species test flags two pairs at p < 0.05 on either tree, because it ignores the tree.

\- Chi-square p-values are much larger than the simulated-null p-values for every pair on both trees, the small-tree behaviour seen in Section 2.

\- On the NCBI tree the fitted independent models have both gain rates at the lower bound and the root posterior is state 11. On the Figure 2 tree the DCR1-AGO1 and AGO1-RDP1 fits include a nonzero gain rate for AGO1 (0.75) and the root posterior is split between states, so the fit no longer reduces to "losses only". The paper's root rule (root fixed at "present" for genes found on both sides of the animal/fungus split) would apply to all three genes; we did not test it here.

\- This is an illustration of the pipeline on real data. It is not evidence about RNAi evolution.



\*\*A bug found while building the bootstrap.\*\* The first version drew the root uniformly. The fitted rates showed that on the NCBI tree the data are best explained by a root at 11 with no gains, so simulated datasets that started at 00 stayed constant, which made the null too narrow. The p-values were too small (DCR1-AGO1: 0.005 against 0.0597 after the fix). The fix is to sample the root from its posterior given the observed data.



\*\*Calibration check\*\* (`src/calibrate\_bootstrap.py`, `results/bootstrap\_calibration.txt`). We simulated 50 truly independent gene pairs on the \*\*NCBI tree\*\* (losses dominant, root 11) and ran the whole procedure on each. At p < 0.05, chi-square rejected 1/50 and the bootstrap 4/50 (13 simulated pairs were skipped because a gene was constant). A calibrated test rejects about 2 or 3 of 50, so there is no sign of a gross problem; 50 datasets cannot resolve smaller deviations. The check was \*\*not repeated on the Figure 2 tree\*\*.



\*\*Limitations specific to this analysis.\*\*



\- Three pairs only; the main tree's branch lengths were read by eye.

\- Several DCR1 and AGO1 matches are weak (22 to 36% identity). They pass the reciprocal check, but false absences in species with divergent proteins cannot be excluded.

\- \*S. kluyveri\* contributes no data.

\- Some fits have a rate on the lower bound, and the bootstrap simulates from that fit.

\- Both tests are non-directional. The paper counted only positive associations.

\- The bootstrap for the Figure 2 tree took 2 h 6 min; the NCBI-tree run took 8 min.





\## 5. Methods in brief, how to run, limitations



\### 5.1 Methods in brief



\- \*\*States.\*\* Two genes give four joint states: 00, 01, 10, 11 (gene A, gene B).

\- \*\*Models.\*\* Evolution is a continuous-time Markov chain with a 4×4 rate matrix Q. The \*dependent\* model has 8 free rates. The \*independent\* model has 4 free rates, with the constraints q12 = q34, q13 = q24, q31 = q42 and q21 = q43, so that each gene's rates do not depend on the other gene's state. Transitions 00↔11 and 01↔10 (two changes at once) are fixed at zero in both models.

\- \*\*Likelihood.\*\* Felsenstein's pruning algorithm over the tree. The transition matrix of a branch of length t is exp(Qt) (`scipy.linalg.expm`). A tip with missing data contributes a vector of ones. The root state follows a prior that is an argument of the code: uniform by default, fixed at state 11 in the simulation experiments of Section 2.

\- \*\*Fitting.\*\* L-BFGS-B with rates bounded in \[1e-6, 20 / mean branch length] (20 in the Section 2 runs). Each fit uses several random starting points; the dependent fit also starts from the independent solution, so its likelihood cannot be lower. The best start is kept.

\- \*\*Test.\*\* LR = 2 × (logL dependent − logL independent), compared with chi-square with 4 degrees of freedom, with a simulated null (Sections 3 and 4), or both. The LR is clipped at zero and a flag records any negative raw value.

\- \*\*Baseline.\*\* Fisher's exact test on the 2×2 table of presence/absence across species.

\- \*\*Multiple testing.\*\* Benjamini-Hochberg false discovery rate (`statsmodels`) across the pairs tested.



\### 5.2 How to run (Windows PowerShell)



```

python -m venv .venv

.venv\\Scripts\\activate

python -m pip install -r requirements.txt

```



| Command | What it does |

|---|---|

| `python src\\test\_discrete\_model.py` | Two checks on the model code |

| `python src\\validate\_figure1.py` | Power experiment of Section 2 (see the note below) |

| `python src\\reproduce\_figure2.py` | Figure 2 example and branch-length sensitivity (Section 3) |

| `python src\\run\_analysis.py --tree data\\species\_tree\_figure2.nwk --matrix data\\presence\_absence\_rnai\_pathway.csv --out results\\rnai\_pairwise\_figure2tree.csv` | Pairwise analysis |

| `python src\\null\_simulation.py --tree data\\species\_tree\_figure2.nwk --matrix data\\presence\_absence\_rnai\_pathway.csv --out results\\rnai\_bootstrap\_figure2tree.csv --n-sim 200` | Bootstrap p-values (2 h 6 min on the Figure 2 tree, 8 min on the NCBI tree) |

| `python src\\calibrate\_bootstrap.py --tree data\\species\_tree\_ncbi\_taxonomy.nwk` | Calibration check (about 2 h) |

| `python src\\data\_acquisition.py --step orthologs --gene-set rnai\_pathway --reference-species Schizosaccharomyces\_pombe` | Rebuild the presence/absence matrix |



\- The presence/absence matrices and query sequences are in `data/`, so Sections 3 and 4 can be re-run without downloading anything. The downloaded proteomes (`data/proteomes/`) are large and not in the repository. Rebuilding the matrices needs BLAST+ and the NCBI Datasets tool on the PATH.

\- \*\*Section 2 note.\*\* As committed, `validate\_figure1.py` runs the 32-tip case (`make\_balanced\_tree(5)`) with the strongly coupled scenario. The 8-tip results used `make\_figure1\_tree()` instead. The earlier weak-coupling run used different rates that are not in the current script.

\- Random seeds are fixed in all scripts.



\### 5.3 Limitations



\*\*Statistical\*\*



\- p-values from chi-square are unreliable on small trees (Section 2). Simulated nulls are used for the real-data results, and the bootstrap was calibrated only on the NCBI tree, with 50 simulated datasets.

\- Many fits have rates on the lower or upper bound, so individual rate estimates are poorly determined, even though the LR itself behaved sensibly in the validation.

\- Validation used few simulations (30 per cell) and one tree shape.

\- The tests are non-directional, whereas the paper kept only positive associations.



\*\*Data\*\*



\- One fixed tree with branch lengths read by eye from a figure (Figure 2 tree) or with no branch lengths at all (NCBI tree). The paper used one maximum-likelihood tree from sequence data.

\- Orthology uses BLAST bit scores and reciprocal best hits (95% identity groups for duplicates). The paper shortlisted hits with BLAST and then compared global alignment scores. Some matches in distant species are weak (22 to 36% identity).

\- \*S. kluyveri\* has no usable proteome and contributes no data. Two RPL43A absences (\*Aspergillus\*, \*Magnaporthe\*) are unexplained.

\- Only 15 species and a handful of genes; the full-scale analysis of 10,551 protein pairs was not attempted.



\*\*Scope\*\*



\- This is a reimplementation and validation exercise. It illustrates the method on real data and does not make claims about gene function.



\### 5.4 Corrections made during the project



\- A 70% identity cut-off turned real orthologs into false losses. Replaced by reciprocal best hits, and the earlier "significant ribosomal pairs" were withdrawn.

\- The first bootstrap drew the root uniformly, which made the null too narrow; fixed by sampling the root from its posterior.

\- The dependent fit now starts from the independent solution, so nesting always holds.

\- The Figure 2 p-values were first compared with chi-square values; the paper uses a simulated gamma null, and with it the LRs agree (Section 3).

\- Several README claims were corrected, including how p-values were obtained, the branch lengths used, and whether the paper used a sample of trees (it used a single maximum-likelihood tree).



\### 5.5 References



\- Barker D, Pagel M (2005). Predicting functional gene links from phylogenetic-statistical analyses of whole genomes. \*PLoS Computational Biology\* 1(1): e3. doi:10.1371/journal.pcbi.0010003

\- Pagel M (1994). Detecting correlated evolution on phylogenies: a general method for the comparative analysis of discrete characters. \*Proceedings of the Royal Society B\* 255: 37-45.

\- Felsenstein J (1981). Evolutionary trees from DNA sequences: a maximum likelihood approach. \*Journal of Molecular Evolution\* 17: 368-376.

\- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate. \*Journal of the Royal Statistical Society B\* 57: 289-300.

\- Altschul SF, et al. (1990). Basic local alignment search tool. \*Journal of Molecular Biology\* 215: 403-410.

\- Camacho C, et al. (2009). BLAST+: architecture and applications. \*BMC Bioinformatics\* 10: 421.





