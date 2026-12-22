BIN = ["bed", "bim", "fam"]

rule simulate:
    """Synthetic cohort (only used when config['input'] is empty)."""
    output: multiext("results/00_raw/cohort", ".bed", ".bim", ".fam", ".pop.tsv", ".truth.json")
    params: **config["simulate"]
    log: "logs/simulate.log"
    conda: "../envs/plink.yaml"
    shell: "python workflow/scripts/simulate_cohort.py --out results/00_raw/cohort --n {params.n} --snps {params.snps} --seed {params.seed} > {log} 2>&1"

rule qc1_missingness:
    """Loose then strict filters; always SNPs before individuals."""
    input: multiext(RAW, ".bed", ".bim", ".fam")
    output: multiext("results/01_missing/qc1", ".bed", ".bim", ".fam")
    params: i=RAW, o="results/01_missing"
    log: "logs/qc1_missingness.log"
    conda: "../envs/plink.yaml"
    shell:
        """
        (plink --bfile {params.i} --geno {QC[geno_loose]} --make-bed --out {params.o}/a
         plink --bfile {params.o}/a --mind {QC[mind_loose]} --make-bed --out {params.o}/b
         plink --bfile {params.o}/b --geno {QC[geno]} --make-bed --out {params.o}/c
         plink --bfile {params.o}/c --mind {QC[mind]} --make-bed --out {params.o}/qc1) > {log} 2>&1
        """

rule qc2_sex:
    """Remove samples whose reported sex disagrees with X-chromosome homozygosity (F)."""
    input: multiext("results/01_missing/qc1", ".bed", ".bim", ".fam")
    output: multiext("results/02_sex/qc2", ".bed", ".bim", ".fam"), problems="results/02_sex/sex_problems.txt", sexcheck="results/02_sex/sex.sexcheck"
    log: "logs/qc2_sex.log"
    conda: "../envs/plink.yaml"
    shell:
        """
        (plink --bfile results/01_missing/qc1 --check-sex --out results/02_sex/sex
         awk 'NR>1 && $5=="PROBLEM" {{print $1, $2}}' {output.sexcheck} > {output.problems}
         plink --bfile results/01_missing/qc1 --remove {output.problems} --make-bed --out results/02_sex/qc2) > {log} 2>&1
        """

rule qc3_maf_hwe:
    """Autosomes only, MAF filter, then HWE in controls."""
    input: multiext("results/02_sex/qc2", ".bed", ".bim", ".fam")
    output: multiext("results/03_maf_hwe/qc3", ".bed", ".bim", ".fam")
    log: "logs/qc3_maf_hwe.log"
    conda: "../envs/plink.yaml"
    shell:
        """
        (plink --bfile results/02_sex/qc2 --autosome --maf {QC[maf]} --make-bed --out results/03_maf_hwe/a
         plink --bfile results/03_maf_hwe/a --hwe {QC[hwe]} --make-bed --out results/03_maf_hwe/qc3) > {log} 2>&1
        """

rule prune:
    """LD-pruned SNP set for heterozygosity, IBD and PCA."""
    input: multiext("results/03_maf_hwe/qc3", ".bed", ".bim", ".fam")
    output: "results/04_prune/indep.prune.in"
    log: "logs/prune.log"
    conda: "../envs/plink.yaml"
    shell: "plink --bfile results/03_maf_hwe/qc3 --indep-pairwise {QC[prune]} --out results/04_prune/indep > {log} 2>&1"

rule qc4_het:
    """Remove heterozygosity outliers (mean ± het_sd SD): contamination or inbreeding."""
    input: bed=multiext("results/03_maf_hwe/qc3", ".bed", ".bim", ".fam"), prune="results/04_prune/indep.prune.in"
    output: multiext("results/05_het/qc4", ".bed", ".bim", ".fam"), het="results/05_het/het.het", outliers="results/05_het/het_outliers.txt"
    log: "logs/qc4_het.log"
    conda: "../envs/plink.yaml"
    shell:
        """
        (plink --bfile results/03_maf_hwe/qc3 --extract {input.prune} --het --out results/05_het/het
         python workflow/scripts/het_outliers.py {output.het} {QC[het_sd]} {output.outliers}
         plink --bfile results/03_maf_hwe/qc3 --remove {output.outliers} --make-bed --out results/05_het/qc4) > {log} 2>&1
        """

rule qc5_relatedness:
    """IBD on pruned SNPs; from each pair with PI_HAT > threshold drop the sample with more missing data."""
    input: bed=multiext("results/05_het/qc4", ".bed", ".bim", ".fam"), prune="results/04_prune/indep.prune.in"
    output: multiext("results/06_related/qc5", ".bed", ".bim", ".fam"), genome="results/06_related/ibd.genome", drop="results/06_related/related_drop.txt"
    log: "logs/qc5_relatedness.log"
    conda: "../envs/plink.yaml"
    shell:
        """
        (plink --bfile results/05_het/qc4 --extract {input.prune} --genome --min {QC[pi_hat]} --out results/06_related/ibd
         plink --bfile results/05_het/qc4 --missing --out results/06_related/miss
         python workflow/scripts/related_drop.py {output.genome} results/06_related/miss.imiss {output.drop}
         plink --bfile results/05_het/qc4 --remove {output.drop} --make-bed --out results/06_related/qc5) > {log} 2>&1
        """
