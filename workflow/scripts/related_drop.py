import sys, pandas as pd
genome, imiss, out = sys.argv[1:]
g = pd.read_csv(genome, sep=r"\s+"); miss = pd.read_csv(imiss, sep=r"\s+").set_index("IID")["F_MISS"]
drop = set()
for _, r in g.iterrows():
    if r.IID1 in drop or r.IID2 in drop: continue
    drop.add(r.IID1 if miss.get(r.IID1, 0) >= miss.get(r.IID2, 0) else r.IID2)
pd.DataFrame({"FID": sorted(drop), "IID": sorted(drop)}).to_csv(out, sep=" ", header=False, index=False)
