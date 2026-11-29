"""
discrete_model.py
==================
Reimplementation of Pagel (1994) "Discrete" method for detecting correlated
evolution of two binary traits on a phylogeny, applied here to gene
presence/absence data as in Barker & Pagel (2005).

Core idea
---------
Two binary traits (gene A present/absent, gene B present/absent) combine
into 4 joint states: 00, 01, 10, 11.

INDEPENDENT model: A and B evolve independently -> rate matrix has the
constraint that A's rate of change does not depend on B's state, and
vice versa. This requires only 4 free rate parameters.

DEPENDENT model: no such constraint -> up to 8 free rate parameters
(dual/simultaneous transitions, e.g. 00->11, are disallowed/fixed at 0,
exactly as in the paper, because two changes in an infinitesimal
instant have probability ~0).

We compute the likelihood of the observed tip data under each model using
Felsenstein's pruning algorithm on the tree, find max-likelihood rate
parameters via numerical optimisation, and compare model fit with a
likelihood-ratio (LR) test:

    LR = -2 * (logL_independent - logL_dependent)

LR ~ chi-square with df = (params_dependent - params_independent) = 4
under the null hypothesis of independent evolution (paper's Materials
and Methods, "Hypothesis testing").
"""

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.stats import chi2
from dataclasses import dataclass, field


# ---------------------------------------------------------------------------
# State encoding: 0 = (0,0), 1 = (0,1), 2 = (1,0), 3 = (1,1)
# matches the paper's Equation 1 / Equation 2 layout.
# ---------------------------------------------------------------------------

STATE_NAMES = ["00", "01", "10", "11"]


def build_q_matrix(params, dependent):
    """
    Build the 4x4 instantaneous rate matrix Q.

    Parameters
    ----------
    params : array-like
        If dependent=False: [q12, q13, q31, q21]   (4 free params;
            q13=q24, q42=q31, q43=q21, q12=q34 by the independence
            constraint -- see paper Eq. 1 discussion)
            Here we parameterise directly with the 4 independent-model
            rates and derive the other 4 by the equality constraints.
        If dependent=True: [q12, q13, q21, q24, q31, q34, q42, q43]
            all 8 rates free.

    dependent : bool
        Whether to build the unconstrained (dependent) or constrained
        (independent) model.

    Returns
    -------
    Q : (4,4) ndarray
        Row-sums are zero. Off-diagonal q_ij = instantaneous rate of
        transitioning from state i to state j. Dual transitions
        (00<->11, 01<->10) are fixed at zero, matching the paper.
    """
    Q = np.zeros((4, 4))

    if dependent:
        q12, q13, q21, q24, q31, q34, q42, q43 = params
    else:
        # independent model: only 4 free params, with the
        # equality constraints from the paper:
        # q13 = q24 ; q42 = q31 ; q43 = q21 ; q12 = q34
        q12, q13, q31, q21 = params
        q34 = q12
        q24 = q13
        q42 = q31
        q43 = q21

    # state indices: 0=00, 1=01, 2=10, 3=11
    Q[0, 1] = q12
    Q[0, 2] = q13
    Q[1, 0] = q21
    Q[1, 3] = q24
    Q[2, 0] = q31
    Q[2, 3] = q34
    Q[3, 1] = q42
    Q[3, 2] = q43

    # diagonal = -row sum (dual transitions 0<->3 and 1<->2 stay at 0)
    for i in range(4):
        Q[i, i] = -Q[i].sum()

    return Q


# ---------------------------------------------------------------------------
# Tree representation
# ---------------------------------------------------------------------------

@dataclass
class Node:
    name: str = ""
    branch_length: float = 0.0
    children: list = field(default_factory=list)
    parent: "Node" = None
    is_leaf: bool = False


def parse_newick(newick_str):
    """
    Minimal Newick parser (no external dependency), sufficient for
    strictly bifurcating/multifurcating trees with branch lengths.
    Returns the root Node.
    """
    newick_str = newick_str.strip().rstrip(";")
    pos = [0]

    def parse_node():
        node = Node()
        if newick_str[pos[0]] == "(":
            pos[0] += 1
            while True:
                child = parse_node()
                child.parent = node
                node.children.append(child)
                if newick_str[pos[0]] == ",":
                    pos[0] += 1
                    continue
                elif newick_str[pos[0]] == ")":
                    pos[0] += 1
                    break
        else:
            node.is_leaf = True

        # read name
        start = pos[0]
        while pos[0] < len(newick_str) and newick_str[pos[0]] not in ":,()":
            pos[0] += 1
        node.name = newick_str[start:pos[0]]

        # read branch length
        if pos[0] < len(newick_str) and newick_str[pos[0]] == ":":
            pos[0] += 1
            start = pos[0]
            while pos[0] < len(newick_str) and newick_str[pos[0]] not in ",()":
                pos[0] += 1
            node.branch_length = float(newick_str[start:pos[0]])

        return node

    root = parse_node()
    return root


def postorder(node):
    """Yield nodes in postorder (children before parents)."""
    for child in node.children:
        yield from postorder(child)
    yield node


# ---------------------------------------------------------------------------
# Felsenstein pruning likelihood for the 4-state joint character
# ---------------------------------------------------------------------------

def log_likelihood(params, tree_root, tip_states, dependent, root_prior=None,
                    min_branch=1e-8):
    """
    Compute log-likelihood of observed tip states under a given Q matrix,
    via Felsenstein's pruning algorithm (sum over all ancestral state
    reconstructions, as described in the paper's Materials and Methods).

    Parameters
    ----------
    params : rate parameters (see build_q_matrix)
    tree_root : Node, root of the phylogeny
    tip_states : dict {leaf_name: state_index (0-3) or None if missing}
    dependent : bool, which model to fit
    root_prior : (4,) array or None
        Prior probability of each state at the root. If None, defaults to a uniform prior over all four states. Pass np.array([0,0,0,1]) to fix the root at 11. ("11", both genes
        present), matching the paper's choice to fix the root at
        "present" for genes found on both sides of the basal split
        (see Materials and Methods, penultimate paragraph).
    """
    Q = build_q_matrix(params, dependent)

    if root_prior is None:
        root_prior = np.full(4, 0.25)  # uniform; pass [0,0,0,1] to fix the root at 11

    # partial likelihoods, keyed by id(node) -> (4,) array
    partial = {}
    P_cache = {}

    for node in postorder(tree_root):
        if node.is_leaf:
            L = np.zeros(4)
            state = tip_states.get(node.name, None)
            if state is None:
                L[:] = 1.0  # missing data -> integrate over all states
            else:
                L[state] = 1.0
            partial[id(node)] = L
        else:
            L = np.ones(4)
            for child in node.children:
                bl = max(child.branch_length, min_branch)
                if bl not in P_cache:
                    P_cache[bl] = expm(Q * bl)
                P = P_cache[bl]  # transition probability matrix over branch
                child_L = partial[id(child)]
                # sum_j P(i->j) * L_child(j), for each parent state i
                L = L * (P @ child_L)
            partial[id(node)] = L

    root_L = partial[id(tree_root)]
    total = np.dot(root_prior, root_L)

    if total <= 0 or not np.isfinite(total):
        return -1e10
    return np.log(total)


def _neg_log_likelihood(params, tree_root, tip_states, dependent, root_prior):
    if np.any(np.array(params) < 0):
        return 1e10
    ll = log_likelihood(params, tree_root, tip_states, dependent, root_prior)
    return -ll


def _mean_branch_length(tree_root):
    lengths = [n.branch_length for n in postorder(tree_root) if n is not tree_root]
    lengths = [l for l in lengths if l > 0]
    return np.mean(lengths) if lengths else 1.0



def fit_model(tree_root, tip_states, dependent, root_prior=None,
              n_restarts=6, seed=0, rate_bound=None, extra_starts=None):
    """
    Maximum-likelihood fit with multiple restarts and diagnostics.
    extra_starts: optional list of starting parameter vectors to try
    in addition to the random ones.
    """
    n_params = 4 if not dependent else 8
    rng = np.random.default_rng(seed)

    if rate_bound is None:
        rate_bound = 20.0 / _mean_branch_length(tree_root)

    lower_bound = 1e-6
    bounds = [(lower_bound, rate_bound)] * n_params

    starts = [np.clip(np.asarray(s, float), lower_bound, rate_bound)
              for s in (extra_starts or [])]
    for _ in range(n_restarts):
        # same range for every rate_bound >= 4, so bound sweeps are comparable
        starts.append(rng.uniform(0.01, min(1.0, rate_bound / 4), size=n_params))

    best = None
    restart_results = []

    for i, x0 in enumerate(starts):
        res = minimize(
            _neg_log_likelihood,
            x0,
            args=(tree_root, tip_states, dependent, root_prior),
            method="L-BFGS-B",
            bounds=bounds,
        )

        hit_upper = bool(np.any(np.isclose(res.x, rate_bound, rtol=1e-3)))
        hit_lower = bool(np.any(np.isclose(res.x, lower_bound,
                                           rtol=1e-3, atol=1e-9)))

        restart_results.append({
            "restart": i + 1,
            "params": res.x.copy(),
            "logL": -res.fun,
            "success": bool(res.success),
            "message": str(res.message),
            "iterations": res.nit,
            "hit_upper_boundary": hit_upper,
            "hit_lower_boundary": hit_lower,
            "gradient": res.jac.copy() if res.jac is not None else None,
        })

        if best is None or res.fun < best.fun:
            best = res

    hit_upper_boundary = bool(np.any(np.isclose(best.x, rate_bound, rtol=1e-3)))
    hit_lower_boundary = bool(np.any(np.isclose(best.x, lower_bound,
                                                rtol=1e-3, atol=1e-9)))
    logL = -best.fun

    return {
        "params": best.x,
        "logL": logL,
        "n_params": n_params,
        "aic": 2 * n_params - 2 * logL,
        "hit_boundary": hit_upper_boundary or hit_lower_boundary,
        "rate_bound": rate_bound,
        "optimizer_success": bool(best.success),
        "optimizer_message": str(best.message),
        "iterations": best.nit,
        "hit_upper_boundary": hit_upper_boundary,
        "hit_lower_boundary": hit_lower_boundary,
        "restart_results": restart_results,
    }


def likelihood_ratio_test(tree_root, tip_states, root_prior=None,
                          n_restarts=6, seed=0, rate_bound=None):
    """
    Fit both models and compute the LR statistic and chi-square p-value.

        LR = -2 * (logL_independent - logL_dependent),  df = 4

    The dependent fit also starts from the independent solution, so
    logL_dependent >= logL_independent always holds (nested models).
    LR_raw is the unclipped value; negative_LR flags optimiser failure.
    """
    fit_ind = fit_model(tree_root, tip_states, dependent=False,
                        root_prior=root_prior, n_restarts=n_restarts,
                        seed=seed, rate_bound=rate_bound)

    # independent order [q12, q13, q31, q21] -> dependent order
    # [q12, q13, q21, q24, q31, q34, q42, q43]
    p = fit_ind["params"]
    nested_start = [p[0], p[1], p[3], p[1], p[2], p[0], p[2], p[3]]

    fit_dep = fit_model(tree_root, tip_states, dependent=True,
                        root_prior=root_prior, n_restarts=n_restarts,
                        seed=seed + 1, rate_bound=rate_bound,
                        extra_starts=[nested_start])

    LR_raw = -2 * (fit_ind["logL"] - fit_dep["logL"])
    LR = max(LR_raw, 0.0)
    df = fit_dep["n_params"] - fit_ind["n_params"]
    p_value = chi2.sf(LR, df)

    return {
        "independent": fit_ind,
        "dependent": fit_dep,
        "LR": LR,
        "LR_raw": LR_raw,
        "negative_LR": LR_raw < -1e-6,
        "df": df,
        "p_value": p_value,
        "independent_success": fit_ind["optimizer_success"],
        "dependent_success": fit_dep["optimizer_success"],
        "independent_iterations": fit_ind["iterations"],
        "dependent_iterations": fit_dep["iterations"],
        "independent_hit_boundary": fit_ind["hit_boundary"],
        "dependent_hit_boundary": fit_dep["hit_boundary"],
        "independent_hit_upper": fit_ind["hit_upper_boundary"],
        "independent_hit_lower": fit_ind["hit_lower_boundary"],
        "dependent_hit_upper": fit_dep["hit_upper_boundary"],
        "dependent_hit_lower": fit_dep["hit_lower_boundary"],
    }