# import numpy as np
# import pandas as pd

# # log-spaced values
# k_decay_vals = np.logspace(-2, 1, 9)          # 0.01 → 10
# diff_vals    = np.logspace(-5, -1, 9)          # 1e-5 → 1e-1

# # all combinations
# rows = [(k, d) for k in k_decay_vals for d in diff_vals]

# df = pd.DataFrame(rows, columns=["k_decay", "diffusion_ratio"])

# df.to_csv("param_sweep_refined.csv", index=False)

# print(df)

import csv
from itertools import product

def generate_param_sweep_csv(
    filename="param_sweep.csv",
    k_decay_vals=None,
    diffusion_ratio_vals=None
):
    """
    Generate a CSV with all combinations of k_decay and diffusion_ratio.
    Values are chosen as round, geometrically spaced numbers.
    """

    # Default values (paper-friendly)
    if k_decay_vals is None:
        k_decay_vals = [0.01, 0.05, 0.1, 0.5, 1.0, 5.0, 10.0]

    if diffusion_ratio_vals is None:
        diffusion_ratio_vals = [0.00001, 0.00005, 0.0001, 0.0005, 0.001, 0.005, 0.001]

    with open(filename, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["k_decay", "diffusion_ratio"])
        for k, d in product(k_decay_vals, diffusion_ratio_vals):
            writer.writerow([k, d])

    print(f"CSV written to '{filename}'")
    print(f"Total simulations: {len(k_decay_vals) * len(diffusion_ratio_vals)}")
generate_param_sweep_csv("param_sweep_nbp.csv")