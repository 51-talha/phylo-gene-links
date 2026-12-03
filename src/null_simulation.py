"""
null_simulation.py
==================
Parametric-bootstrap p-values for the Pagel likelihood-ratio test.

The chi-square(4) approximation is unreliable on small trees (see
validate_figure1.py). Instead, for each gene pair:
  1. fit the INDEPENDENT model to the observed data,
  2. simulate N datasets under that fitted model on the same tree
     (same root prior, same missing species),
  3. refit both models to each simulated dataset and record the LR,
  4. p = (1 + #{LR_sim >= LR_obs}) / (1 + N).

This is a standard parametric bootstrap. Barker & Pagel (2005) instead
built a pooled null from thousands of random gene pairs matched on tip
frequencies; with only a handful of pairs we cannot do that.
"""

import argparse
import csv
import itertools
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from discrete_model import (build_q_matrix, parse_newick, postorder,
                            likelihood_ratio_test)
from run_analysis import (load_presence_absence, encode_pair, check_names,
                          filter_genes, ROOT_PRIOR)
from across_species import across_species_test


def simulate_joint_states(tree_root, params, dependent, root_prior, rng):
    """Simulate one gene pair down the tree. Returns {leaf_name: state 0-3}."""
    Q = build_q_matrix(params, dependent)
    P_cache = {}
    states = {id(tree_root): int(rng.choice(4, p=root_prior))}

    def recurse(node):
        parent_state = states[id(node)]
        for child in node.children:
            bl = max(child.branch_length, 1e-8)
            if bl not in P_cache:
                P_cache[bl] = expm(Q * bl)
            p = np.clip(P_cache[bl][parent_state], 0, None)
            states[id(child)] = int(rng.choice(4, p=p / p.sum()))
            recurse(child)

    recurse(tree_root)
    return {n.name: states[id(n)] for n in postorder(tree_root) if n.is_leaf}


def root_posterior(tree_root, tip_states, params, dependent, root_prior):
    """
    Probability of each root state given the observed tip data under the
    fitted model (pruning algorithm, then normalise root_prior * root likelihood).
    """
    Q = build_q_matrix(params, dependent)
    P_cache = {}
    partial = {}
    for node in postorder(tree_root):
        if node.is_leaf:
            L = np.zeros(4)
            s = tip_states.get(node.name)
            if s is None:
                L[:] = 1.0
            else:
                L[s] = 1.0
        else:
            L = np.ones(4)
            for child in node.children:
                bl = max(child.branch_length, 1e-8)
                if bl not in P_cache:
                    P_cache[bl] = expm(Q * bl)
                L = L * (P_cache[bl] @ partial[id(child)])
        partial[id(node)] = L
    post = root_prior * partial[id(tree_root)]
    return post / post.sum()


def bootstrap_p_value(tree, tip_states, observed, n_sim, n_restarts, seed):
    """Parametric-bootstrap p-value for one gene pair."""
    rng = np.random.default_rng(seed)
    ind_params = observed["independent"]["params"]

    leaves = {n.name for n in postorder(tree) if n.is_leaf}
    known = {sp for sp, s in tip_states.items() if s is not None}
    masked = leaves - known   # species with missing data in the real analysis

    root_post = root_posterior(tree, tip_states, ind_params, False, ROOT_PRIOR)
    print("    root posterior:", np.round(root_post, 3))


    null_lr = []
    for i in range(n_sim):
        sim = simulate_joint_states(tree, ind_params, False, root_post, rng)
        for sp in masked:
            sim[sp] = None
        res = likelihood_ratio_test(tree, sim, root_prior=ROOT_PRIOR,
                                    n_restarts=n_restarts,
                                    seed=seed + 1 + 1000 * i)
        null_lr.append(res["LR"])

    null_lr = np.array(null_lr)
    count = int(np.sum(null_lr >= observed["LR"] - 1e-9))
    return (1 + count) / (1 + n_sim), null_lr


def run(tree_path, matrix_path, out_path, n_sim, n_restarts):
    with open(tree_path) as f:
        tree = parse_newick(f.read())
    species_list, genes, data = load_presence_absence(matrix_path)
    species_list = check_names(tree, species_list)
    genes = filter_genes(genes, data, species_list)
    print(f"Testing {len(genes)} genes: {genes}\n")

    rows = []
    for k, (gene_a, gene_b) in enumerate(itertools.combinations(genes, 2)):
        tip_states = encode_pair(data, species_list, gene_a, gene_b)
        valid = [s for s in tip_states.values() if s is not None]
        if len(set(valid)) < 2:
            continue

        as_res = across_species_test(
            {sp: s for sp, s in tip_states.items() if s is not None})

        # same seed and settings as run_analysis.py, so observed LRs match it
        observed = likelihood_ratio_test(tree, tip_states, root_prior=ROOT_PRIOR,
                                         n_restarts=n_restarts, seed=1000 * k)

        print(f"{gene_a} vs {gene_b}: observed LR={observed['LR']:.2f}, "
              f"chi-square p={observed['p_value']:.4f}; running {n_sim} bootstrap runs...")

        print("    fitted independent rates:",
              np.round(observed["independent"]["params"], 4),
              "| hit lower bound:", observed["independent_hit_lower"])

        boot_p, null_lr = bootstrap_p_value(tree, tip_states, observed, n_sim,
                                            n_restarts, seed=1_000_000 * (k + 1))
        print(f"    bootstrap p={boot_p:.4f} "
              f"(null LR mean={null_lr.mean():.2f}, 95th pct={np.percentile(null_lr, 95):.2f})")

        rows.append({
            "gene_a": gene_a,
            "gene_b": gene_b,
            "across_species_p": as_res["p_value"],
            "phylogenetic_LR": observed["LR"],
            "chi_square_p": observed["p_value"],
            "bootstrap_p": boot_p,
            "n_sim": n_sim,
            "null_LR_mean": float(null_lr.mean()),
            "null_LR_95th": float(np.percentile(null_lr, 95)),
        })

    if rows:
        _, fdr, _, _ = multipletests([r["bootstrap_p"] for r in rows], method="fdr_bh")
        for row, f in zip(rows, fdr):
            row["bootstrap_FDR"] = f

    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()) if rows else [])
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nWrote {len(rows)} results to {out_path}")
    print(f"Smallest possible bootstrap p-value with n_sim={n_sim}: {1/(1+n_sim):.4f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", required=True)
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--out", default="results/bootstrap_results.csv")
    parser.add_argument("--n-sim", type=int, default=200)
    parser.add_argument("--n-restarts", type=int, default=6)
    args = parser.parse_args()
    run(args.tree, args.matrix, args.out, args.n_sim, args.n_restarts)