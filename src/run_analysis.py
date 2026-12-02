"""
run_analysis.py
================
End-to-end pipeline: given a species tree (Newick) and a presence/absence
matrix (CSV: species x genes, 0/1), test every pairwise combination of
genes for correlated evolution using both:
  (a) the naive across-species Fisher's exact test
  (b) Pagel's phylogenetic Discrete method (this project's reimplementation)

and write a results table comparing the two, exactly mirroring the
comparison the paper itself makes (Figure 4 / Figure 5).

Usage
-----
    python run_analysis.py --tree data/species_tree.nwk \
                            --matrix data/presence_absence.csv \
                            --out results/pairwise_results.csv
"""

import argparse
import csv
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from discrete_model import parse_newick,  postorder, likelihood_ratio_test
from across_species import across_species_test


def load_presence_absence(csv_path):
    """Returns (species_list, gene_list, matrix dict[species][gene] -> 0/1/None)"""
    with open(csv_path) as f:
        reader = csv.reader(f)
        header = next(reader)
        genes = header[1:]
        data = {}
        for row in reader:
            species = row[0]
            data[species] = {}
            for gene, val in zip(genes, row[1:]):
                data[species][gene] = int(val) if val != "" else None
    return list(data.keys()), genes, data


def encode_pair(data, species_list, gene_a, gene_b):
    tip_states = {}
    for sp in species_list:
        a = data[sp].get(gene_a)
        b = data[sp].get(gene_b)
        if a is None or b is None:
            tip_states[sp] = None
        else:
            tip_states[sp] = a * 2 + b
    return tip_states


ROOT_PRIOR = np.full(4, 0.25)   # uniform root, same policy as the null simulation


def check_names(tree, species_list):
    """
    Compare species names in the tree and the matrix. Warn about every
    mismatch and return the species present in both.
    """
    tree_leaves = {n.name for n in postorder(tree) if n.is_leaf}
    shared = [sp for sp in species_list if sp in tree_leaves]

    only_matrix = sorted(set(species_list) - tree_leaves)
    only_tree = sorted(tree_leaves - set(species_list))

    if only_matrix:
        print(f"WARNING: in matrix but not in tree (ignored): {only_matrix}")
    if only_tree:
        print(f"WARNING: in tree but not in matrix (treated as missing): {only_tree}")
    if not shared:
        sys.exit("ERROR: no species names match between tree and matrix.")

    print(f"{len(shared)} species shared between tree and matrix.")
    return shared


def filter_genes(genes, data, species_list):
    """
    Drop genes that are constant across species (nothing to test) and
    genes whose presence/absence profile is identical to an earlier gene
    (they would be duplicate tests).
    """
    kept = []
    seen_profiles = {}
    for gene in genes:
        profile = tuple(data[sp].get(gene) for sp in species_list)
        observed = {v for v in profile if v is not None}
        if len(observed) < 2:
            print(f"Skipping {gene}: constant across species")
            continue
        if profile in seen_profiles:
            print(f"Skipping {gene}: identical profile to {seen_profiles[profile]}")
            continue
        seen_profiles[profile] = gene
        kept.append(gene)
    return kept


def run_pairwise_analysis(tree_path, matrix_path, out_path, n_restarts=6):
    with open(tree_path) as f:
        tree = parse_newick(f.read())
    species_list, genes, data = load_presence_absence(matrix_path)

    species_list = check_names(tree, species_list)
    genes = filter_genes(genes, data, species_list)
    print(f"Testing {len(genes)} genes: {genes}\n")

    rows = []
    for k, (gene_a, gene_b) in enumerate(itertools.combinations(genes, 2)):
        tip_states = encode_pair(data, species_list, gene_a, gene_b)
        valid_states = [s for s in tip_states.values() if s is not None]
        if len(set(valid_states)) < 2:
            print(f"Skipping {gene_a} vs {gene_b}: no variation in joint state")
            continue

        as_res = across_species_test(
            {sp: s for sp, s in tip_states.items() if s is not None}
        )
        phylo_res = likelihood_ratio_test(
            tree, tip_states,
            root_prior=ROOT_PRIOR,
            n_restarts=n_restarts,
            seed=1000 * k,
        )

        rows.append({
            "gene_a": gene_a,
            "gene_b": gene_b,
            "across_species_p": as_res["p_value"],
            "phylogenetic_LR": phylo_res["LR"],
            "phylogenetic_p": phylo_res["p_value"],
            "negative_LR": phylo_res["negative_LR"],
            "optimizer_ok": phylo_res["independent_success"] and phylo_res["dependent_success"],
            "independent_hit_boundary": phylo_res["independent_hit_boundary"],
            "dependent_hit_boundary": phylo_res["dependent_hit_boundary"],
        })
        print(f"{gene_a} vs {gene_b}: across-sp p={as_res['p_value']:.4f}, "
              f"phylo LR={phylo_res['LR']:.2f}, phylo p={phylo_res['p_value']:.4f}")

    # Benjamini-Hochberg FDR correction
    if rows:
        p_values = [row["phylogenetic_p"] for row in rows]
        _, fdr_values, _, _ = multipletests(p_values, method="fdr_bh")
        for row, fdr in zip(rows, fdr_values):
            row["phylogenetic_FDR"] = fdr

    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else [])
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nWrote {len(rows)} pairwise results to {out_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", required=True)
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--out", default="results/pairwise_results.csv")
    parser.add_argument("--n-restarts", type=int, default=6)
    args = parser.parse_args()

    run_pairwise_analysis(args.tree, args.matrix, args.out, args.n_restarts)
