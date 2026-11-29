"""
validate_figure1.py
====================

Validation experiment for the phylogenetic gene association model.

We will simulate gene pairs under two evolutionary scenarios:

1. Independent evolution:
   The evolutionary rate of each gene does not depend
   on the state of the other gene.

2. Dependent evolution:
   The evolutionary rate of each gene can depend
   on the state of the other gene.

We will then use the likelihood-ratio test to investigate
whether the model can distinguish these scenarios.

The model observes the phylogenetic tree and tip states.
It does not directly observe historical evolutionary events.
"""

import numpy as np
from scipy.linalg import expm

from discrete_model import (
    build_q_matrix,
    postorder,
    likelihood_ratio_test,
    parse_newick,
    log_likelihood
)

def make_figure1_tree():
    """
    Create a simple balanced tree with eight species.
    """

    newick = "((((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1):1);"

    return parse_newick(newick)

def simulate_gene_pair(tree_root, params, dependent, root_state, rng):
    """
    Simulate a pair of genes evolving down a phylogenetic tree.

    Each node receives a state (00, 01, 10, or 11).
    Child states are randomly selected using transition
    probabilities calculated from the Q matrix.
    """

    Q = build_q_matrix(params, dependent)

    states = {id(tree_root): root_state}

    def recurse(node):
        parent_state = states[id(node)]

        for child in node.children:
            branch_length = max(child.branch_length, 1e-8)

            P = expm(Q * branch_length)

            child_state = rng.choice(
                [0, 1, 2, 3],
                p=P[parent_state]
            )

            states[id(child)] = child_state

            recurse(child)

    recurse(tree_root)

    tip_states = {}

    for node in postorder(tree_root):
        if node.is_leaf:
            tip_states[node.name] = states[id(node)]

    return tip_states

def make_balanced_tree(depth):
    """
    Balanced binary tree with 2**depth tips, every branch length 1.
    depth=3 gives 8 tips, depth=5 gives 32 tips.
    """
    counter = [0]

    def build(d):
        if d == 0:
            counter[0] += 1
            return f"t{counter[0]}:1"
        return f"({build(d - 1)},{build(d - 1)}):1"

    return parse_newick(build(depth) + ";")


ROOT_PRIOR = np.array([0.0, 0.0, 0.0, 1.0])  # root fixed at state 3 (11), same as the simulation


def run():
    """
    Run a basic simulation under independent and dependent evolution.
    """

    rng = np.random.default_rng(42)

    print("=" * 60)
    print("PHYLOGENETIC MODEL VALIDATION")
    print("=" * 60)

    tree = make_balanced_tree(5)

    scenarios = [
        {
            "name": "Independent evolution",
            "dependent": False,
            "params": [0.2, 0.3, 0.25, 0.15],
        },
        {
            "name": "Dependent evolution",
            "dependent": True,
             "params": [0.1, 0.1, 2.0, 3.0, 2.0, 3.0, 0.1, 0.1],
        },
    ]

    n_simulations = 30
    rate_bounds = [20.0]

    for scenario in scenarios:

        # Generate the datasets once, so every rate bound sees the same data
        simulated_datasets = []
        for i in range(n_simulations):
            tip_states = simulate_gene_pair(
                tree,
                scenario["params"],
                scenario["dependent"],
                root_state=3,
                rng=rng,
            )
            simulated_datasets.append(tip_states)

        for rate_bound in rate_bounds:

            significant_results = 0
            lr_values = []
            negative_lr_count = 0
            independent_failures = 0
            dependent_failures = 0
            boundary_hits = 0
            upper_boundary_hits = 0
            lower_boundary_hits = 0

            for i, tip_states in enumerate(simulated_datasets):

                result = likelihood_ratio_test(
                    tree,
                    tip_states,
                    root_prior=ROOT_PRIOR,
                    n_restarts=10,
                    seed=42 + i,
                    rate_bound=rate_bound,
                )

                lr_values.append(result["LR"])

                if result["negative_LR"]:
                    negative_lr_count += 1

                if not result["independent_success"]:
                    independent_failures += 1

                if not result["dependent_success"]:
                    dependent_failures += 1

                if (result["independent_hit_boundary"]
                        or result["dependent_hit_boundary"]):
                    boundary_hits += 1

                if (result["independent_hit_upper"]
                        or result["dependent_hit_upper"]):
                    upper_boundary_hits += 1

                if (result["independent_hit_lower"]
                        or result["dependent_hit_lower"]):
                    lower_boundary_hits += 1

                if result["p_value"] < 0.05:
                    significant_results += 1

            print(f"\nUpper bound: {rate_bound}")
            print(f"Scenario: {scenario['name']}")
            print(f"Mean LR: {np.mean(lr_values):.3f}")
            print(f"Significant results: {significant_results}/{n_simulations}")
            print(f"Negative raw LR (optimizer failure): {negative_lr_count}")
            print(f"Independent optimizer failures: {independent_failures}")
            print(f"Dependent optimizer failures: {dependent_failures}")
            print(f"Simulations with boundary hits: {boundary_hits}")
            print(f"Upper boundary hits: {upper_boundary_hits}")
            print(f"Lower boundary hits: {lower_boundary_hits}")


if __name__ == "__main__":
    run()