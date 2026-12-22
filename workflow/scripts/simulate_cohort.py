#!/usr/bin/env python3
"""Simulate a SYNTHETIC case-control GWAS cohort in PLINK binary format (.bed/.bim/.fam).

Nothing here comes from real people. The cohort is designed to exercise every QC step:
  * two sub-populations (Balding-Nichols, Fst = 0.05) with different disease prevalence
    → population stratification that inflates the test statistics unless PCs are used;
  * causal SNPs inside small LD blocks → realistic Manhattan peaks;
  * planted problems: SNPs with high missingness, rare SNPs, SNPs out of HWE in controls,
    samples with high missingness, contaminated (high heterozygosity) samples,
    sex mismatches and duplicated samples.
A truth table with every planted feature is written next to the data.
"""
import argparse, json, pathlib
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True); ap.add_argument("--seed", type=int, default=2026)
ap.add_argument("--n", type=int, default=2000); ap.add_argument("--snps", type=int, default=20000)
a = ap.parse_args(); rng = np.random.default_rng(a.seed)
out = pathlib.Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)

N, M_AUTO, M_X, FST = a.n, a.snps, 800, 0.05
pop = (rng.random(N) < 0.35).astype(int)                      # 0 = pop A, 1 = pop B
sex = rng.integers(1, 3, N)                                   # 1 male, 2 female

# ── SNP map: 22 autosomes + X ────────────────────────────────────────────────
chroms = np.concatenate([np.repeat(np.arange(1, 23), M_AUTO // 22 + 1)[:M_AUTO], np.full(M_X, 23)])
M = len(chroms); pos = np.zeros(M, int)
for c in np.unique(chroms):
    idx = np.where(chroms == c)[0]; pos[idx] = np.sort(rng.choice(np.arange(10_000, 150_000_000), len(idx), replace=False))

p_anc = rng.uniform(0.05, 0.95, M)
rare = rng.choice(M_AUTO, 300, replace=False); p_anc[rare] = rng.uniform(0.001, 0.008, len(rare))
def bn(p):  # Balding-Nichols drift
    k = p * (1 - FST) / FST; return np.clip(rng.beta(k, (1 - p) * (1 - FST) / FST), 0.0005, 0.9995)
p_pop = np.vstack([bn(p_anc), bn(p_anc)])

# ── haplotypes, with LD blocks around causal SNPs ───────────────────────────
hap = (rng.random((2, N, M)) < p_pop[pop][None, :, :]).astype(np.int8)
auto_common = np.where((chroms < 23) & (p_anc > 0.2) & (p_anc < 0.5))[0]
causal = np.sort(rng.choice(auto_common[(auto_common > 20) & (auto_common < M_AUTO - 20)], 10, replace=False))
for c in causal:                                              # neighbours copy the causal haplotype (r ≈ 0.7-0.95)
    for off in [o for o in range(-8, 9) if o]:
        j = c + off
        if chroms[j] != chroms[c]: continue
        keep = rng.random((2, N)) < 0.95 - 0.03 * abs(off)
        hap[:, :, j] = np.where(keep, hap[:, :, c], hap[:, :, j])
        pos[j] = pos[c] + off * 5_000                          # LD block spans ±40 kb
geno = hap.sum(0).astype(np.int8)                             # ALT allele count
xi = np.where(chroms == 23)[0]
geno[np.ix_(sex == 1, xi)] = 2 * hap[0][np.ix_(sex == 1, xi)]  # males are hemizygous on X

# ── phenotype: liability model, pop B has a higher baseline risk ─────────────
log_or = rng.uniform(np.log(1.7), np.log(2.3), len(causal))
liab = geno[:, causal] @ log_or + 0.8 * pop + rng.logistic(0, 1, N)
case = liab > np.quantile(liab, 0.5)

# ── planted QC problems ──────────────────────────────────────────────────────
G = geno.astype(np.int16)
bad_snp_miss = rng.choice(np.setdiff1d(np.arange(M_AUTO), causal), 200, replace=False)
for j in bad_snp_miss: G[rng.random(N) < rng.uniform(0.08, 0.3), j] = -1
hwe_bad = rng.choice(np.setdiff1d(np.arange(M_AUTO), np.r_[causal, bad_snp_miss, rare]), 30, replace=False)
for j in hwe_bad:                                              # heterozygote deficit in everyone
    het = np.where(G[:, j] == 1)[0]; G[het[: int(.8 * len(het))], j] = rng.choice([0, 2], int(.8 * len(het)))
G[rng.random(G.shape) < 0.002] = -1                           # background missingness
bad_ind_miss = rng.choice(N, 12, replace=False)
for i in bad_ind_miss: G[i, rng.random(M) < 0.08] = -1
contam = rng.choice(np.setdiff1d(np.arange(N), bad_ind_miss), 10, replace=False)
for i in contam:
    sel = (rng.random(M) < 0.3) & (G[i] != -1) & (chroms < 23); G[i, sel] = 1
sex_mismatch = rng.choice(np.setdiff1d(np.arange(N), np.r_[bad_ind_miss, contam]), 8, replace=False)
fam_sex = sex.copy(); fam_sex[sex_mismatch] = 3 - sex[sex_mismatch]

dups = rng.choice(np.setdiff1d(np.arange(N), np.r_[bad_ind_miss, contam, sex_mismatch]), 6, replace=False)
G = np.vstack([G, G[dups]]); flip = rng.random((len(dups), M)) < 0.003
G[N:][flip] = rng.integers(0, 3, flip.sum())
ids = [f"S{i+1:04d}" for i in range(N)] + [f"S{i+1:04d}_dup" for i in dups]
fam_sex = np.r_[fam_sex, fam_sex[dups]]; case = np.r_[case, case[dups]]; pop_all = np.r_[pop, pop[dups]]

# ── write PLINK binary files (SNP-major) ─────────────────────────────────────
code = {2: 0b00, 1: 0b10, 0: 0b11, -1: 0b01}                  # bed codes with A1 = ALT
with open(f"{a.out}.bed", "wb") as f:
    f.write(bytes([0x6C, 0x1B, 0x01])); n = G.shape[0]; pad = (-n) % 4
    lut = np.zeros(4, np.uint8); [lut.__setitem__(k + 1, v) for k, v in code.items()]
    for j in range(M):
        c = lut[np.r_[G[:, j], np.full(pad, -1)] + 1].reshape(-1, 4)
        f.write((c[:, 0] | c[:, 1] << 2 | c[:, 2] << 4 | c[:, 3] << 6).astype(np.uint8).tobytes())
bases = np.array(list("ACGT")); ref = rng.integers(0, 4, M); alt = (ref + rng.integers(1, 4, M)) % 4
snp_ids = [f"rs{1000000 + j}" for j in range(M)]
with open(f"{a.out}.bim", "w") as f:
    for j in range(M): f.write(f"{chroms[j]}\t{snp_ids[j]}\t0\t{pos[j]}\t{bases[alt[j]]}\t{bases[ref[j]]}\n")
with open(f"{a.out}.fam", "w") as f:
    for i, s in enumerate(ids): f.write(f"{s}\t{s}\t0\t0\t{fam_sex[i]}\t{2 if case[i] else 1}\n")
with open(f"{a.out}.pop.tsv", "w") as f:
    f.write("FID\tIID\tpopulation\n"); [f.write(f"{s}\t{s}\t{'AB'[pop_all[i]]}\n") for i, s in enumerate(ids)]

truth = {"causal_snps": [snp_ids[j] for j in causal], "causal_or": np.exp(log_or).round(2).tolist(),
         "snps_high_missing": len(bad_snp_miss), "snps_rare": len(rare), "snps_hwe": len(hwe_bad),
         "samples_high_missing": [ids[i] for i in bad_ind_miss], "samples_contaminated": [ids[i] for i in contam],
         "samples_sex_mismatch": [ids[i] for i in sex_mismatch], "duplicated_pairs": [[ids[i], f"{ids[i]}_dup"] for i in dups]}
json.dump(truth, open(f"{a.out}.truth.json", "w"), indent=1)
print(f"{G.shape[0]} samples ({case.sum()} cases) × {M} SNPs → {a.out}.bed/.bim/.fam")
