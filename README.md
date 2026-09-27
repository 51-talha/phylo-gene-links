# Reproducing Phylogenetic Prediction of Functional Gene Associations

A from-scratch reimplementation and validation of the core statistical method
from **Barker D, Pagel M (2005). "Predicting functional gene links from
phylogenetic-statistical analyses of whole genomes." *PLoS Computational
Biology* 1(1): e3.** \[DOI: 10.1371/journal.pcbi.0010003]

\---

## 1\. The problem this project addresses

Two genes that are gained or lost together across many species are
plausibly functionally linked (same pathway, same complex, physical
interaction). The naive way to test this — a simple across-species
correlation (Fisher's exact test on presence/absence) — has a serious
flaw: **species are not statistically independent data points**. If two
genes were lost once, together, in a distant common ancestor, *every*
descendant species inherits that co-absence. That looks like strong
correlation but is really a single historical accident, not repeated
evidence of a functional relationship.

Barker \& Pagel's fix: model gene presence/absence as a trait evolving
along the branches of a phylogenetic tree (a continuous-time Markov
process), and ask whether a model where the two genes' evolutionary
rates are *coupled* fits the data significantly better than a model
where they evolve independently. This correctly separates "co-evolved
repeatedly and independently" (real signal) from "co-inherited once"
(pseudo-signal from shared ancestry).

## 2\. What this project reproduces

|Component|Status|
|-|-|
|Pagel's (1994) "Discrete" continuous-time Markov model for two correlated binary traits|✅ implemented from scratch (`src/discrete\_model.py`)|
|Felsenstein pruning algorithm for tree likelihood|✅ implemented from scratch|
|Independent vs. dependent model comparison, likelihood-ratio test|✅ implemented|
|Naive across-species correlation baseline (Fisher's exact test)|✅ implemented (`src/across\_species.py`)|
|Empirical null LR distribution via simulation (paper's own approach to assigning p-values on small trees)|✅ implemented (`src/null\_simulation.py`)|
|Validation against the paper's own Figure 1 logic|✅ done, matches theory exactly (Section 4 below)|
|Validation against the paper's own Figure 2 worked example (real data)|✅ done, partial numerical match — see Section 5|
|NCBI-based data acquisition pipeline (taxonomy tree + RefSeq proteomes + reciprocal BLAST orthology)|✅ written, documented, **must be run outside this sandbox** (see Section 6)|
|Bayesian MCMC tree-uncertainty analysis (BayesPhylogenies)|❌ out of scope — single ML/taxonomy tree used instead, as the paper itself notes is a defensible simplification|
|Full MIPS-scale validation (10,551 pairs)|❌ out of scope for a portfolio project — demonstrated instead on a handful of well-characterised gene pairs|

## 3\. Repository structure

```
phylo-gene-links/
├── README.md
├── requirements.txt
├── src/
│   ├── discrete\_model.py       # Pagel's Discrete method: Q matrix, pruning
│   │                           # likelihood, ML fitting, LR test
│   ├── across\_species.py       # naive Fisher's-exact baseline
│   ├── null\_simulation.py      # empirical null LR distribution by simulation
│   ├── validate\_figure1.py     # validation against paper's Figure 1 logic
│   ├── reproduce\_figure2.py    # reproduction of paper's Figure 2 real example
│   ├── data\_acquisition.py     # NCBI pipeline (tree + proteomes + orthology)
│   └── run\_analysis.py         # end-to-end pipeline: tree + matrix -> results
├── data/                       # demo tree + presence/absence matrix
└── results/                    # output tables
```

## 4\. Validation 1 — does the method actually behave as the theory predicts?

Before trusting any implementation of a statistical model, you validate
it on data where you already know the right answer. `validate\_figure1.py`
builds an 8-tip tree and two scenarios that produce **the exact same tip
pattern** (4 species "11", 4 species "00"):

* **Scenario 1**: both genes lost together *once*, in a single common
ancestor (shared inheritance — a spurious-looking correlation)
* **Scenario 2**: both genes lost together *independently*, four separate
times, scattered across non-sister lineages (real repeated co-evolution)

**Result:**

||Across-species Fisher p|Phylogenetic LR p|
|-|-|-|
|Scenario 1 (shared ancestry)|0.0286|**0.196** (correctly not significant)|
|Scenario 2 (repeated independent loss)|0.0286 (*identical*)|**0.038** (correctly significant)|

This is the paper's central claim, computationally reproduced: the naive
method cannot tell these two histories apart at all (identical p-value),
while the phylogenetic method correctly distinguishes them.

## 5\. Validation 2 — reproducing the paper's own real example (Figure 2)

The paper illustrates its method with two real yeast gene pairs across
its 15-species dataset:

* **CIN4/ORC3**: naive method calls it significant (p=0.0014); the paper
argues this is a **probable false positive** (single ancestral gain,
not repeated correlated evolution) — paper's phylogenetic p = 0.13
* **L9A/L42B**: naive method calls it non-significant (p=0.23); the paper
argues this is a **probable false negative** (five independent
correlated losses) — paper's phylogenetic p = 0.035

Using the presence/absence values transcribed directly from the
paper's Figure 2, and a standard published fungal/animal phylogeny for
the same 15 taxa (topology consistent with Rokas et al. 2003, which the
paper itself cites as agreeing with its own tree):

|Gene pair|Our across-sp. p|Paper's across-sp. p|Our phylo. p|Paper's phylo. p|
|-|-|-|-|-|
|CIN4/ORC3|0.0014|0.0014|**0.14**|0.13|
|L9A/L42B|0.23|0.23|0.20|0.035|

**Our across-species baseline matches the paper exactly** (confirms the
data transcription and the Fisher's-exact implementation are correct).
**CIN4/ORC3's phylogenetic result matches almost exactly** (0.14 vs.
0.13) — a genuine, clean replication. **L9A/L42B does not fully
replicate** the paper's specific significant finding (we get 0.20, not
significant, vs. their 0.035).

### Why the L9A/L42B mismatch, honestly

Two real, identified causes, not hand-waved:

1. **Branch lengths.** The paper fits its rate model to a tree with
real, ML-estimated branch lengths (from 1,425 aligned nucleotide
sites of EF-1α/EF-2). Those exact branch lengths cannot be recovered
from a flattened published figure — we substituted plausible,
published relative divergence times instead. Pagel's LR statistic is
directly sensitive to branch lengths (they set how much "opportunity"
for change existed on each lineage), so an approximate tree will not
reproduce every reported p-value exactly, even with a correct model.
2. **A known numerical pathology.** With only 15 tips and a handful of
informative state changes, the maximum-likelihood rate parameters
for the 8-parameter dependent model can be poorly identified — the
optimiser tries to push rates toward a boundary, effectively making
transitions "instantaneous," which inflates or destabilises the
likelihood surface. We addressed this by scaling rate bounds to the
tree's branch-length scale (see `discrete\_model.py`, `fit\_model`),
which measurably improved results, but did not fully resolve it for
this specific pair. Real published implementations of this method
(Pagel's own `BayesDiscrete`) manage this with a full Bayesian
MCMC treatment across a posterior sample of trees — exactly the part
of the paper's method we deliberately scoped out (see Section 2).

This is reported here rather than hidden because a partial, well
diagnosed replication is stronger evidence of real understanding than a
suspiciously perfect one — especially for a 20-year-old paper whose
exact numerical inputs (branch lengths, MIPS database version) are not
fully recoverable today.

## 6\. Getting real NCBI data (run outside this environment)

`src/data\_acquisition.py` builds the two real inputs from NCBI, chosen
specifically for transparency and traceability:

```bash
pip install biopython ete3
# also install: NCBI Datasets CLI, BLAST+ (blastp), seqkit

python src/data\_acquisition.py --step tree        # NCBI Taxonomy -> species tree
python src/data\_acquisition.py --step proteomes   # NCBI Datasets -> RefSeq proteomes
python src/data\_acquisition.py --step orthologs --gene-set ribosomal\_large\_subunit
```

Then run the full pairwise analysis:

```bash
python src/run\_analysis.py --tree data/species\_tree\_ncbi\_taxonomy.nwk \\
                            --matrix data/presence\_absence\_ribosomal\_large\_subunit.csv \\
                            --out results/pairwise\_results.csv
```

**Note on the tree**: `step\_tree()` builds a *taxonomic* tree from NCBI's
classification, not a molecular maximum-likelihood phylogeny from
sequence alignment (which is what the paper used). This is a clearly
flagged simplification — for a closer methodological match, align a
marker gene (e.g., 18S rRNA or EF-1α, as the paper did) across species
and infer an ML tree (e.g., with IQ-TREE), then feed that Newick file
into `run\_analysis.py` instead.



\## How to Run


1\. Create and activate a Python environment



&#x20;   python -m venv venv

&#x20;   venv\\Scripts\\activate



2\. Install Python dependencies



&#x20;   pip install -r requirements.txt



3\. Run the validation



&#x20;   python src\\validate\_figure1.py



4\. Run the ribosomal gene analysis



&#x20;   python src\\run\_analysis.py --tree data\\species\_tree\_ncbi\_taxonomy.nwk --matrix data\\presence\_absence\_ribosomal\_large\_subunit.csv --out results\\pairwise\_results.csv



The results are written to:



&#x20;   results/pairwise\_results.csv





\## 7. Key statistical/algorithmic details (for methodology questions)

* **State space**: two binary traits combine into 4 joint states (00,
01, 10, 11). "Dual transitions" (00↔11, 01↔10 in a single instant)
are fixed at rate zero, matching the paper's Equation 2 — two
simultaneous substitutions in an infinitesimal instant have
negligible probability, but the model can still represent two
substitutions occurring in sequence within a longer branch.
* **Independent model**: 4 free rate parameters (with the constraint
that one gene's rate of change doesn't depend on the other gene's
state — see paper's discussion after Equation 1).
* **Dependent model**: up to 8 free rate parameters, no such constraint.
* **Likelihood**: computed via Felsenstein's pruning algorithm — a
postorder traversal that sums over *all* possible ancestral state
reconstructions, weighted by their probability (never just the single
most likely history).
* **Root state**: the paper fixes the root at "present" for genes found
on both sides of the basal split (to bias the model toward losses
rather than improbable repeated independent gains). This project
defaults to a uniform root prior for generality; both options are
exposed in `discrete\_model.fit\_model`.
* **Hypothesis test**: LR = -2(logL\_independent − logL\_dependent),
asymptotically χ² with df = 4. The paper notes this asymptotic
approximation is unreliable for small trees/low rates and instead
recommends simulating an empirical null — implemented here in
`null\_simulation.py`.

## 8\. Limitations (be upfront about these)

* Validated on a handful of hand-picked gene pairs, not the paper's
full 10,551-pair MIPS dataset (that database is a legacy resource;
a modern equivalent — STRING, KEGG, or SGD complexes — would be
needed for a large-scale reproduction).
* Uses a single fixed tree rather than a Bayesian posterior sample of
trees, so does not account for phylogenetic uncertainty (the paper
offers this as a documented, principled simplification too — see its
Discussion).
* Rate-parameter identifiability on small, sparse datasets is a genuine
open numerical issue, not fully solved here (see Section 5).
* NCBI-based data acquisition is written and documented but not
executed end-to-end in this repository (sandbox network restrictions)
— run it locally to generate a real dataset.

## 9\. Relation to published research

This project is a **from-scratch, independent reimplementation** of the
statistical method described in Barker \& Pagel (2005), built for
learning and portfolio purposes. It does not use or redistribute the
authors' original `Discrete`/`BayesDiscrete` software. All equations
implemented are cited from the published paper's Methods section, and
all real data used (the Figure 2 presence/absence values) are
transcribed from the published figure for validation purposes, with
full attribution above.



\## Current Results



The pipeline was run on the 15-species presence/absence matrix for five large-subunit ribosomal protein genes:



\- RPL9A

\- RPL42B

\- RPL30

\- RPL43A

\- RPL43B



The analysis tested all 10 pairwise combinations using:



1\. Fisher's exact test across species.

2\. Pagel's phylogenetic Discrete method implemented in this project.

3\. Benjamini-Hochberg false discovery rate (BH-FDR) correction across the 10 phylogenetic tests.



\### Pairwise Results



| Gene pair | Across-species p | Phylogenetic LR | Phylogenetic p | BH-FDR |

|---|---:|---:|---:|---:|

| RPL9A–RPL42B | 0.4857 | 6.32 | 0.1767 | 0.2209 |

| RPL9A–RPL30 | 0.0014 | 15.14 | 0.0044 | 0.0221 |

| RPL9A–RPL43A | 0.0278 | 9.28 | 0.0545 | 0.1172 |

| RPL9A–RPL43B | 0.0278 | 9.28 | 0.0545 | 0.1172 |

| RPL42B–RPL30 | 0.4667 | 8.69 | 0.0694 | 0.1172 |

| RPL42B–RPL43A | 0.1429 | 5.59 | 0.2320 | 0.2320 |

| RPL42B–RPL43B | 0.1429 | 5.59 | 0.2320 | 0.2320 |

| RPL30–RPL43A | 0.1189 | 8.27 | 0.0820 | 0.1172 |

| RPL30–RPL43B | 0.1189 | 8.27 | 0.0820 | 0.1172 |

| RPL43A–RPL43B | 0.0002 | 20.03 | 0.0005 | 0.0049 |



At BH-FDR < 0.05, two gene pairs are significant in this reconstruction:



\- RPL9A–RPL30 (FDR = 0.0221)

\- RPL43A–RPL43B (FDR = 0.0049)



The RPL9A–RPL42B pair, which is reported in Barker \& Pagel (2005) with a phylogenetic p-value of approximately 0.035, does not reproduce that result in the current implementation (p = 0.1767; BH-FDR = 0.2209).



This discrepancy is retained as a reproducibility finding rather than adjusting the implementation to force agreement with the published value.



\### Reproducibility



Benjamini-Hochberg FDR correction is now performed automatically by `run\_analysis.py`. The required Python dependencies are listed in `requirements.txt`, including `pandas` and `statsmodels`.



The current analysis therefore provides a reproducible comparison between the across-species test and the phylogenetic Discrete implementation, while documenting differences from the published Barker \& Pagel result.



## References

Barker D, Pagel M (2005) Predicting functional gene links from
phylogenetic-statistical analyses of whole genomes. *PLoS Comput Biol*
1(1): e3. https://doi.org/10.1371/journal.pcbi.0010003

Rokas A, Williams BL, King N, Carroll SB (2003) Genome-scale approaches
to resolving incongruence in molecular phylogenies. *Nature* 425:
798–804.

Pagel M (1994) Detecting correlated evolution on phylogenies: A general
method for the comparative analysis of discrete characters. *Proc R Soc
Lond B Biol Sci* 255: 37–45.

