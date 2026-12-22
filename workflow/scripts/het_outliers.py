import sys, pandas as pd
het, sd, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
d = pd.read_csv(het, sep=r"\s+")
d["HET_RATE"] = (d["N(NM)"] - d["O(HOM)"]) / d["N(NM)"]
m, s = d.HET_RATE.mean(), d.HET_RATE.std()
d[(d.HET_RATE < m - sd * s) | (d.HET_RATE > m + sd * s)][["FID", "IID"]].to_csv(out, sep=" ", header=False, index=False)
