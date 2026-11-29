import numpy as np
from discrete_model import build_q_matrix, likelihood_ratio_test, parse_newick

# Check 1: the independent-to-dependent parameter mapping gives the same Q matrix
p = np.array([0.2, 0.3, 0.25, 0.15])
nested = [p[0], p[1], p[3], p[1], p[2], p[0], p[2], p[3]]
assert np.allclose(build_q_matrix(p, False), build_q_matrix(nested, True))
print("Check 1 passed: parameter mapping is correct")

# Check 2: the dependent model never fits worse than the independent one
tree = parse_newick("((((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1):1);")
tips = dict(zip("ABCDEFGH", [3, 3, 0, 0, 3, 0, 3, 0]))
r = likelihood_ratio_test(tree, tips, n_restarts=6)
assert r["dependent"]["logL"] >= r["independent"]["logL"] - 1e-6, r["LR_raw"]
print("Check 2 passed: dependent logL >= independent logL")
print("LR =", r["LR"], "| p =", r["p_value"], "| negative_LR =", r["negative_LR"])