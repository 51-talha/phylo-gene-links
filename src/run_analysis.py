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
from discrete_model import parse_newick, likelihood_ratio_test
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


def run_pairwise_analysis(tree_path, matrix_path, out_path, n_restarts=6):
    tree = parse_newick(open(tree_path).read())
    species_list, genes, data = load_presence_absence(matrix_path)

    rows = []
    for gene_a, gene_b in itertools.combinations(genes, 2):
        tip_states = encode_pair(data, species_list, gene_a, gene_b)
        valid_states = [s for s in tip_states.values() if s is not None]
        if len(set(valid_states)) < 2:
            continue  # no variation, cannot test

        as_res = across_species_test(
            {sp: s for sp, s in tip_states.items() if s is not None}
        )
        phylo_res = likelihood_ratio_test(
            tree, tip_states,
            root_prior=np.array([0.25, 0.25, 0.25, 0.25]),
            n_restarts=n_restarts,
        )

        rows.append({
            "gene_a": gene_a,
            "gene_b": gene_b,
            "across_species_p": as_res["p_value"],
            "phylogenetic_LR": phylo_res["LR"],
            "phylogenetic_p": phylo_res["p_value"],
            "n_events_evidence": "high" if phylo_res["LR"] > 9.73 else
                                  ("moderate" if phylo_res["LR"] > 5 else "low"),
        })
        print(f"{gene_a} vs {gene_b}: across-sp p={as_res['p_value']:.4f}, "
              f"phylo LR={phylo_res['LR']:.2f}, phylo p={phylo_res['p_value']:.4f}")


    # Benjamini-Hochberg FDR correction
    if rows:
        p_values = [row["phylogenetic_p"] for row in rows]
        _, fdr_values, _, _ = multipletests(
            p_values,
            method="fdr_bh"
        )

        for row, fdr in zip(rows, fdr_values):
            row["phylogenetic_FDR"] = fdr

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
