"""
calibrate_bootstrap.py
======================
Calibration check: simulate gene pairs that are truly independent
(losses only, root at 11, like the RNAi data) on the real tree, run the
full procedure on each, and count how often p < 0.05. A well-calibrated
test rejects about 5% of the time.
"""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from discrete_model import parse_newick, likelihood_ratio_test
from null_simulation import simulate_joint_states, bootstrap_p_value
from run_analysis import ROOT_PRIOR

# [q12, q13, q31, q21]: small gain rates, larger loss rates; independent by construction
TRUE_PARAMS = [0.02, 0.02, 0.07, 0.14]
TRUE_ROOT = np.array([0.0, 0.0, 0.0, 1.0])


def run(tree_path, n_datasets, n_sim, n_restarts):
    with open(tree_path) as f:
        tree = parse_newick(f.read())
    rng = np.random.default_rng(2024)

    used = attempts = chi_rej = boot_rej = 0
    while used < n_datasets and attempts < 20 * n_datasets:
        attempts += 1
        tips = simulate_joint_states(tree, TRUE_PARAMS, False, TRUE_ROOT, rng)

        gene_a = {s // 2 for s in tips.values()}
        gene_b = {s % 2 for s in tips.values()}
        if len(gene_a) < 2 or len(gene_b) < 2:
            continue   # run_analysis.py would skip these too

        obs = likelihood_ratio_test(tree, tips, root_prior=ROOT_PRIOR,
                                    n_restarts=n_restarts, seed=used)
        boot_p, _ = bootstrap_p_value(tree, tips, obs, n_sim, n_restarts,
                                      seed=10_000_000 + 1000 * used)
        used += 1
        chi_rej += obs["p_value"] < 0.05
        boot_rej += boot_p < 0.05
        print(f"dataset {used}/{n_datasets}: LR={obs['LR']:.2f}, "
              f"chi-square p={obs['p_value']:.3f}, bootstrap p={boot_p:.3f} | "
              f"rejections so far: chi-square {chi_rej}, bootstrap {boot_rej}")

    print(f"\nTrue model: independent, rates {TRUE_PARAMS}, root 11")
    print(f"Datasets analysed: {used} (skipped {attempts - used} with a constant gene)")
    print(f"Chi-square rejects at 0.05: {chi_rej}/{used} = {chi_rej/used:.2f}")
    print(f"Bootstrap rejects at 0.05:  {boot_rej}/{used} = {boot_rej/used:.2f}")
    print("Well-calibrated tests should reject about 0.05.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", required=True)
    parser.add_argument("--n-datasets", type=int, default=50)
    parser.add_argument("--n-sim", type=int, default=49)
    parser.add_argument("--n-restarts", type=int, default=6)
    args = parser.parse_args()
    run(args.tree, args.n_datasets, args.n_sim, args.n_restarts)
