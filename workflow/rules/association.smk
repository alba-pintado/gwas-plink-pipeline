rule pca:
    input: bed=multiext("results/06_related/qc5", ".bed", ".bim", ".fam"), prune="results/04_prune/indep.prune.in"
    output: "results/07_pca/pca.eigenvec", "results/07_pca/pca.eigenval"
    params: n=config["association"]["n_pcs"]
    log: "logs/pca.log"
    conda: "../envs/plink.yaml"
    shell: "plink2 --bfile results/06_related/qc5 --extract {input.prune} --pca {params.n} --out results/07_pca/pca > {log} 2>&1"

rule glm:
    """Logistic regression: unadjusted and adjusted for sex + PCs (to show the effect of stratification)."""
    input: bed=multiext("results/06_related/qc5", ".bed", ".bim", ".fam"), pcs="results/07_pca/pca.eigenvec"
    output: raw="results/08_assoc/unadjusted.PHENO1.glm.logistic.hybrid", adj="results/08_assoc/adjusted.PHENO1.glm.logistic.hybrid"
    log: "logs/glm.log"
    conda: "../envs/plink.yaml"
    shell:
        """
        (plink2 --bfile results/06_related/qc5 --glm allow-no-covars hide-covar --out results/08_assoc/unadjusted
         plink2 --bfile results/06_related/qc5 --covar {input.pcs} --glm sex hide-covar \
                --covar-variance-standardize --out results/08_assoc/adjusted) > {log} 2>&1
        """

rule report:
    input:
        raw=rules.glm.output.raw, adj=rules.glm.output.adj, pcs="results/07_pca/pca.eigenvec",
        logs=expand("logs/{s}.log", s=["qc1_missingness", "qc2_sex", "qc3_maf_hwe", "qc4_het", "qc5_relatedness"]),
        fams=["results/01_missing/qc1.fam", "results/02_sex/qc2.fam", "results/03_maf_hwe/qc3.fam", "results/05_het/qc4.fam", "results/06_related/qc5.fam"],
        bims=["results/01_missing/qc1.bim", "results/02_sex/qc2.bim", "results/03_maf_hwe/qc3.bim", "results/05_het/qc4.bim", "results/06_related/qc5.bim"],
    output: md="results/report/summary.md", man="results/report/manhattan.png", qq="results/report/qq.png", pca="results/report/pca.png", hits="results/report/top_hits.tsv"
    params: raw_prefix=RAW, cfg=config["association"]
    conda: "../envs/plink.yaml"
    script: "../scripts/report.py"
