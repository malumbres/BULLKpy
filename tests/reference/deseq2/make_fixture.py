"""Write the small count matrix that make_reference.R analyzes with DESeq2. Run once; outputs are committed."""
from pathlib import Path

import numpy as np
import pandas as pd

here = Path(__file__).parent
rng = np.random.default_rng(20261227)
G, per = 500, 8
group = np.repeat(["alpha", "beta", "gamma"], per)
n = len(group)
batch = np.tile(["b1", "b2"], n // 2)
purity = rng.uniform(0.3, 0.95, n).round(3)
mu = np.exp(rng.normal(4.5, 1.6, G))
disp = np.exp(rng.normal(np.log(0.05 + 3 / mu), 0.4))
lfc = np.zeros((G, n))
lfc[:60, group == "beta"] = rng.choice([-1, 1], 60)[:, None] * rng.uniform(0.7, 3, 60)[:, None]
lfc[40:90, group == "gamma"] = rng.choice([-1, 1], 50)[:, None] * rng.uniform(0.7, 3, 50)[:, None]
lfc[90:140, batch == "b2"] += 1.0
lfc[140:180] += (purity - purity.mean()) * 3
sf = np.exp(rng.normal(0, 0.3, n))
m = mu[:, None] * 2**lfc * sf
r = 1 / disp[:, None]
Y = rng.negative_binomial(r, r / (r + m))
Y[490:495] = 0  # never detected
Y[495:498, group != "gamma"] = 0  # only in gamma
Y[495:498, group == "gamma"] += 20
Y[200, 0] = 60000  # one extreme outlier
samples = [f"S{i:02d}" for i in range(n)]
pd.DataFrame(Y, index=[f"g{i:03d}" for i in range(G)], columns=samples).to_csv(here / "counts.csv")
pd.DataFrame({"group": group, "batch": batch, "purity": purity}, index=samples).to_csv(here / "coldata.csv")
