"""
reproduce_figure2.py
=====================
Reproduces the paper's own worked example (Figure 2): two real yeast
protein pairs with presence/absence data given explicitly in the
published figure, across the same 15 eukaryote species used in the
paper.

Data source & transparency note
--------------------------------
The presence/absence values below are transcribed directly from
Barker & Pagel (2005), Figure 2 (PLoS Comp Biol 1(1): e3) -- this is
published, citable data, not fabricated.

The TREE is read by eye from the same figure: the topology and approximate
branch lengths (scale bar 0.1 changes per nucleotide = 1.0 unit) are
estimates, because the paper's exact maximum-likelihood branch lengths
(from EF-1a and EF-2 sequences) cannot be recovered from the figure.
Results therefore depend on these estimates; sensitivity() shows how the
p-values change when every branch length is randomly perturbed.

P-values are reported two ways: from chi-square with 4 degrees of freedom,
and from the null distribution published in the paper, gamma(1.9, 1.4)
(shape, scale), fitted to simulated random protein pairs. With the paper's
null the likelihood ratios agree closely with the paper's p-values
(CIN4/ORC3 about 0.13, L9A/L42B about 0.03); with chi-square they do not.
See README Section 3 and results/figure2_current_output.txt.
"""

import sys
from pathlib import Path
import numpy as np
from scipy.stats import gamma
sys.path.insert(0, str(Path(__file__).resolve().parent))
from discrete_model import parse_newick, likelihood_ratio_test
from across_species import across_species_test

# Topology and branch lengths read from Figure 2 of Barker & Pagel (2005).
# Branch lengths are estimated by eye against the scale bar (0.1 changes per
# nucleotide = 1.0 unit here), so they are approximate.
SPECIES_TREE_NEWICK = (
    "((C_elegans:2.76,D_melanogaster:2.45):0.97,"
    "(C_neoformans:1.82,"
    "((A_nidulans:0.91,(M_grisea:1.24,(N_crassa:0.64,F_graminearum:0.82):0.15):0.42):0.24,"
    "(S_pombe:1.52,"
    "(C_albicans:1.15,(S_kluyveri:0.61,(S_castellii:0.73,(S_bayanus:0.55,"
    "(S_mikatae:0.33,(S_paradoxus:0.15,S_cerevisiae:0.15):0.18):0.21):0.18):0.15):0.18):3.00):1.15):0.12):1.39);"
)

# state encoding: 0=(0,0) 1=(0,1) 2=(1,0) 3=(1,1)  [gene1, gene2]
def encode(g1, g2):
    return g1 * 2 + g2  # (0,0)->0 (0,1)->1 (1,0)->2 (1,1)->3

# Transcribed exactly from Figure 2 of the paper.
# columns: (CIN4, ORC3), (L9A, L42B)
FIG2_DATA = {
    "C_elegans":      {"CIN4_ORC3": (0, 0), "L9A_L42B": (0, 1)},
    "D_melanogaster": {"CIN4_ORC3": (0, 0), "L9A_L42B": (0, 1)},
    "C_neoformans":   {"CIN4_ORC3": (0, 0), "L9A_L42B": (0, 1)},
    "A_nidulans":     {"CIN4_ORC3": (0, 0), "L9A_L42B": (0, 1)},
    "M_grisea":       {"CIN4_ORC3": (0, 0), "L9A_L42B": (1, 1)},
    "N_crassa":       {"CIN4_ORC3": (0, 0), "L9A_L42B": (0, 1)},
    "F_graminearum":  {"CIN4_ORC3": (0, 0), "L9A_L42B": (0, 1)},
    "S_pombe":        {"CIN4_ORC3": (0, 1), "L9A_L42B": (1, 1)},
    "C_albicans":     {"CIN4_ORC3": (1, 1), "L9A_L42B": (0, 0)},
    "S_kluyveri":     {"CIN4_ORC3": (1, 1), "L9A_L42B": (0, 0)},
    "S_castellii":    {"CIN4_ORC3": (1, 1), "L9A_L42B": (0, 0)},
    "S_bayanus":      {"CIN4_ORC3": (1, 1), "L9A_L42B": (0, 0)},
    "S_mikatae":      {"CIN4_ORC3": (1, 1), "L9A_L42B": (0, 0)},
    "S_paradoxus":    {"CIN4_ORC3": (1, 1), "L9A_L42B": (1, 1)},
    "S_cerevisiae":   {"CIN4_ORC3": (1, 1), "L9A_L42B": (1, 1)},
}

PAPER_REPORTED = {
    "CIN4_ORC3": {"across_species_p": 0.0014, "phylogenetic_p": 0.13,
                  "verdict": "probable FALSE POSITIVE (across-species)"},
    "L9A_L42B":  {"across_species_p": 0.23, "phylogenetic_p": 0.035,
                  "verdict": "probable FALSE NEGATIVE (across-species)"},
}


ROOT_POLICIES = {
    "uniform root": np.full(4, 0.25),
    "root fixed at 11": np.array([0.0, 0.0, 0.0, 1.0]),
}


def run():
    tree = parse_newick(SPECIES_TREE_NEWICK)

    for pair in ["CIN4_ORC3", "L9A_L42B"]:
        tip_states = {sp: encode(*d[pair]) for sp, d in FIG2_DATA.items()}

        as_res = across_species_test(tip_states)

        print("=" * 70)
        print(f"Gene pair: {pair.replace('_', ' / ')}")
        print("=" * 70)
        print(f"Our across-species Fisher exact p-value : {as_res['p_value']:.4f}")
        print(f"Paper's reported across-species p-value : {PAPER_REPORTED[pair]['across_species_p']}")
        print()

        policies = dict(ROOT_POLICIES)
        if pair == "L9A_L42B":
            policies["paper's root rule (L42B present, L9A free)"] = np.array([0.0, 0.5, 0.0, 0.5])
        for policy_name, root_prior in policies.items():
            res = likelihood_ratio_test(tree, tip_states,
                                        root_prior=root_prior,
                                        n_restarts=10)
            print(f"Phylogenetic LR test ({policy_name}):")
            print(f"    LR = {res['LR']:.3f}, df = {res['df']}, "
                  f"p = {res['p_value']:.4f}")
            print(f"    p under the paper's null, gamma(1.9, scale 1.4): "
                  f"{gamma.sf(res['LR'], 1.9, scale=1.4):.4f}")
            print(f"    hit boundary: independent={res['independent_hit_boundary']}, "
                  f"dependent={res['dependent_hit_boundary']}")
        print()
        print(f"Paper's reported phylogenetic p-value    : {PAPER_REPORTED[pair]['phylogenetic_p']}")
        print(f"Paper's verdict: {PAPER_REPORTED[pair]['verdict']}")
        print()

def sensitivity(n_reps=20, spread=0.2, seed=1):
    """
    Re-run both gene pairs on trees whose branch lengths are randomly
    perturbed by exp(U(-spread, spread)), to see how much the p-value
    depends on our by-eye branch-length estimates. Uniform root prior.
    Reports chi-square p-values and p-values under the paper's null.
    """
    from discrete_model import postorder
    rng = np.random.default_rng(seed)

    print("=" * 70)
    print(f"SENSITIVITY TO BRANCH LENGTHS ({n_reps} perturbed trees, "
          f"uniform root, spread={spread})")
    print("=" * 70)

    chi = {"CIN4_ORC3": [], "L9A_L42B": []}
    paper = {"CIN4_ORC3": [], "L9A_L42B": []}
    for rep in range(n_reps):
        tree = parse_newick(SPECIES_TREE_NEWICK)
        for node in postorder(tree):
            if node is not tree:
                node.branch_length *= float(np.exp(rng.uniform(-spread, spread)))
        for pair in chi:
            tip_states = {sp: encode(*d[pair]) for sp, d in FIG2_DATA.items()}
            res = likelihood_ratio_test(tree, tip_states,
                                        root_prior=ROOT_POLICIES["uniform root"],
                                        n_restarts=6, seed=rep)
            chi[pair].append(res["p_value"])
            paper[pair].append(gamma.sf(res["LR"], 1.9, scale=1.4))

    for label, store in [("chi-square", chi), ("paper's null", paper)]:
        for pair, vals in store.items():
            vals = np.array(vals)
            print(f"{pair} [{label}]: p min={vals.min():.3f}, "
                  f"median={np.median(vals):.3f}, max={vals.max():.3f}, "
                  f"fraction p<0.05 = {np.mean(vals < 0.05):.2f}")


FULL_NAMES = {
    "C_elegans": "Caenorhabditis_elegans",
    "D_melanogaster": "Drosophila_melanogaster",
    "C_neoformans": "Cryptococcus_neoformans",
    "A_nidulans": "Aspergillus_nidulans",
    "M_grisea": "Magnaporthe_grisea",
    "N_crassa": "Neurospora_crassa",
    "F_graminearum": "Fusarium_graminearum",
    "S_pombe": "Schizosaccharomyces_pombe",
    "C_albicans": "Candida_albicans",
    "S_kluyveri": "Saccharomyces_kluyveri",
    "S_castellii": "Saccharomyces_castellii",
    "S_bayanus": "Saccharomyces_bayanus",
    "S_mikatae": "Saccharomyces_mikatae",
    "S_paradoxus": "Saccharomyces_paradoxus",
    "S_cerevisiae": "Saccharomyces_cerevisiae",
}


def write_full_name_tree():
    """
    Write the Figure 2 tree with full species names (the names used in the
    presence/absence matrices) to data/species_tree_figure2.nwk.
    """
    import re
    tree = re.sub(r"\b[A-Z]_[a-z]+(?=:)", lambda m: FULL_NAMES[m.group()],
                  SPECIES_TREE_NEWICK)
    out = Path(__file__).resolve().parent.parent / "data" / "species_tree_figure2.nwk"
    out.write_text(tree)
    print(f"Wrote {out}")


if __name__ == "__main__":
    write_full_name_tree()
    run()
    sensitivity()