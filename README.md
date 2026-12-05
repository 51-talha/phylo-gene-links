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

| Real-data analysis | Ribosomal proteins give no testable pairs; an RNAi gene set gives 3 pairs (Section 4) |

| Parametric-bootstrap p-values | Implemented (`src/null\_simulation.py`); limited calibration check (Section 4) |

| Full-scale validation (10,551 protein pairs) | \*\*Not done\*\* |

| Maximum-likelihood branch lengths from sequence data | \*\*Not done\*\*; see the limitations in Section 5 |

| The paper's simulated null distribution (random protein pairs matched on tip frequencies) | \*\*Not done\*\*; its published gamma distribution is used in Section 3, and a parametric bootstrap in Section 4 |



\## Repository layout



```

src/discrete\_model.py       Q matrix, pruning likelihood, ML fitting, LR test

src/across\_species.py       Fisher's exact test baseline

src/null\_simulation.py      parametric-bootstrap p-values

src/validate\_figure1.py     power and false-positive experiment on simulated data

src/reproduce\_figure2.py    the paper's Figure 2 example

src/calibrate\_bootstrap.py  calibration check for the bootstrap

src/data\_acquisition.py     NCBI data and orthology pipeline

src/run\_analysis.py         pairwise analysis from a tree and a presence/absence matrix

data/                       query sequences, presence/absence matrices, trees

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

