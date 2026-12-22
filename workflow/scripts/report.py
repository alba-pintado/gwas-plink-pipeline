"""QC funnel, PCA, Manhattan, QQ (λGC) and a Markdown summary."""
import json, pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import chi2
PINK, DEEP, GREY = "#EC6C97", "#7A2048", "#C9B3BD"
S = snakemake; cfg = S.params.cfg; raw = S.params.raw_prefix
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 10})

def n_lines(f): return sum(1 for _ in open(f))
def load(f):
    d = pd.read_csv(f, sep="\t"); d = d[d.TEST == "ADD"].dropna(subset=["P"])
    return d.rename(columns={"#CHROM": "CHR"})
def lam(p): return float(np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1))

# ── QC funnel ────────────────────────────────────────────────────────────────
steps = ["Raw", "Missingness", "Sex check", "MAF + HWE (autosomes)", "Heterozygosity", "Relatedness"]
samples = [n_lines(raw + ".fam")] + [n_lines(f) for f in S.input.fams]
snps = [n_lines(raw + ".bim")] + [n_lines(f) for f in S.input.bims]

# ── association ──────────────────────────────────────────────────────────────
un, ad = load(S.input.raw), load(S.input.adj)
lam_un, lam_ad = lam(un.P), lam(ad.P)
ad = ad.sort_values(["CHR", "POS"]).reset_index(drop=True)

# Manhattan
fig, ax = plt.subplots(figsize=(11, 3.8)); off, ticks = 0, []
for c, g in ad.groupby("CHR"):
    x = g.POS + off; ax.scatter(x, -np.log10(g.P), s=5, c=PINK if c % 2 else DEEP, lw=0)
    ticks.append((off + g.POS.max() / 2, c)); off += g.POS.max()
ax.axhline(-np.log10(cfg["gw_threshold"]), c="crimson", lw=.8, ls="--")
ax.axhline(-np.log10(cfg["suggestive"]), c=GREY, lw=.8, ls=":")
ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks], fontsize=7)
ax.set_xlabel("Chromosome"); ax.set_ylabel(r"$-\log_{10}(p)$"); ax.set_title("Manhattan plot · logistic regression adjusted for sex + PCs")
fig.tight_layout(); fig.savefig(S.output.man, dpi=150); plt.close(fig)

# QQ
fig, ax = plt.subplots(figsize=(4.6, 4.4))
for d, c, lab in [(un, GREY, f"unadjusted  λ = {lam_un:.2f}"), (ad, PINK, f"sex + PCs   λ = {lam_ad:.2f}")]:
    o = -np.log10(np.sort(d.P.values)); e = -np.log10((np.arange(1, len(o) + 1) - .5) / len(o))
    ax.scatter(e, o, s=5, c=c, lw=0, label=lab)
m = ax.get_xlim()[1]; ax.plot([0, m], [0, m], c="k", lw=.8)
ax.set_xlabel(r"Expected $-\log_{10}(p)$"); ax.set_ylabel(r"Observed $-\log_{10}(p)$"); ax.legend(frameon=False, fontsize=8)
ax.set_title("QQ plot"); fig.tight_layout(); fig.savefig(S.output.qq, dpi=150); plt.close(fig)

# PCA
pcs = pd.read_csv(S.input.pcs, sep="\t").rename(columns={"#FID": "FID"})
popf = pathlib.Path(raw + ".pop.tsv")
fig, ax = plt.subplots(figsize=(4.8, 4.2))
if popf.exists():
    pcs = pcs.merge(pd.read_csv(popf, sep="\t"), on="IID", how="left")
    for k, c in zip(sorted(pcs.population.dropna().unique()), [DEEP, PINK]):
        g = pcs[pcs.population == k]; ax.scatter(g.PC1, g.PC2, s=6, c=c, lw=0, label=f"population {k}")
    ax.legend(frameon=False, fontsize=8)
else:
    ax.scatter(pcs.PC1, pcs.PC2, s=6, c=PINK, lw=0)
ev = [float(x) for x in open(S.input.pcs.replace("eigenvec", "eigenval"))]
ax.set_xlabel(f"PC1 ({ev[0]/sum(ev):.0%} of top-PC variance)"); ax.set_ylabel(f"PC2 ({ev[1]/sum(ev):.0%})")
ax.set_title("Population structure (PCA)"); fig.tight_layout(); fig.savefig(S.output.pca, dpi=150); plt.close(fig)

# Top hits: best SNP per locus (±500 kb)
sig = ad[ad.P < cfg["gw_threshold"]].sort_values("P"); hits = []
for _, r in sig.iterrows():
    if not any(h.CHR == r.CHR and abs(h.POS - r.POS) < 5e5 for h in hits): hits.append(r)
hits = pd.DataFrame(hits)
cols = ["CHR", "POS", "ID", "A1", "A1_FREQ", "OR", "P"]
(hits[cols] if len(hits) else pd.DataFrame(columns=cols)).to_csv(S.output.hits, sep="\t", index=False)

# Truth (synthetic cohort only)
truth = pathlib.Path(raw + ".truth.json"); bench = ""
if truth.exists():
    t = json.load(open(truth)); causal = set(t["causal_snps"]); bim = pd.read_csv(raw + ".bim", sep="\t", header=None, index_col=1)
    found = sum(any(h.CHR == bim.loc[c, 0] and abs(h.POS - bim.loc[c, 3]) < 5e5 for _, h in hits.iterrows()) for c in causal)
    false_loci = sum(not any(r.CHR == bim.loc[c, 0] and abs(r.POS - bim.loc[c, 3]) < 5e5 for c in causal) for _, r in hits.iterrows())
    removed = {k: v for k, v in t.items() if k.startswith("samples_")}
    final = set(pd.read_csv(S.input.fams[-1], sep=r"\s+", header=None)[1])
    caught = {k: f"{sum(s not in final for s in v)}/{len(v)}" for k, v in removed.items()}
    dup_caught = sum((a not in final) ^ (b not in final) for a, b in t["duplicated_pairs"])
    bench = ("\n## Benchmark against the simulated truth\n\n| Check | Result |\n|---|---|\n"
             f"| Causal loci recovered (p < {cfg['gw_threshold']:.0e}) | **{found}/{len(causal)}** |\n"
             f"| Genome-wide loci that are not causal | {false_loci} |\n"
             + "".join(f"| Planted {k.replace('samples_', '').replace('_', ' ')} samples removed | {v} |\n" for k, v in caught.items())
             + f"| Duplicated pairs resolved (one copy kept) | {dup_caught}/{len(t['duplicated_pairs'])} |\n")

with open(S.output.md, "w") as f:
    f.write("# GWAS summary\n\n## Quality control\n\n| Step | Samples | SNPs |\n|---|---|---|\n")
    for s_, a_, b_ in zip(steps, samples, snps): f.write(f"| {s_} | {a_:,} | {b_:,} |\n")
    f.write(f"\n## Association\n\n- Genomic inflation **λGC = {lam_un:.2f}** unadjusted → **{lam_ad:.2f}** with sex + {cfg['n_pcs']} PCs.\n")
    f.write(f"- **{len(hits)}** independent genome-wide significant loci (p < {cfg['gw_threshold']:.0e}).\n\n")
    if len(hits):
        f.write("| CHR | POS | SNP | A1 | A1 freq | OR | p |\n|---|---|---|---|---|---|---|\n")
        for _, r in hits.iterrows(): f.write(f"| {r.CHR} | {r.POS:,} | {r.ID} | {r.A1} | {r.A1_FREQ:.2f} | {r.OR:.2f} | {r.P:.1e} |\n")
    f.write(bench)
    f.write("\n![Manhattan](manhattan.png)\n\n![QQ](qq.png) ![PCA](pca.png)\n")
