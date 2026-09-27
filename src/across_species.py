"""
across_species.py
==================
The "naive" baseline method the paper compares against: a simple
across-species correlation using Fisher's exact test on the 2x2
contingency table of gene-pair presence/absence across tip species.

This method ignores the phylogeny entirely -- it treats every species
as an independent data point, which is exactly the flaw Barker & Pagel
(2005) demonstrate (shared ancestry inflates false positives).
"""

from scipy.stats import fisher_exact
import numpy as np


def across_species_test(tip_states):
    """
    tip_states : dict {species_name: state_index in {0,1,2,3}}
        0=00 (both absent), 1=01, 2=10, 3=11 (both present)

    Returns
    -------
    dict with the 2x2 table and Fisher's exact p-value.
    Table layout:
                    gene B present   gene B absent
        gene A present     n11            n10
        gene A absent      n01            n00
    """
    counts = {0: 0, 1: 0, 2: 0, 3: 0}
    for s in tip_states.values():
        if s is not None:
            counts[s] += 1

    n00, n01, n10, n11 = counts[0], counts[1], counts[2], counts[3]

    table = np.array([[n11, n10],
                       [n01, n00]])

    odds_ratio, p_value = fisher_exact(table)

    return {
        "table": table,
        "odds_ratio": odds_ratio,
        "p_value": p_value,
    }
