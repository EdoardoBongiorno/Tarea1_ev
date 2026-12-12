rule subsample:
    input:
        metadata=config["raw_data"]["metadata"]
    output:
        samples="results/n{n}_s{seed}/samples.tsv"
    params:
        condition_column=config["design"]["condition_column"],
        test=config["design"]["test"],
        reference=config["design"]["reference"],
        plate_column="plate",
        plate_strategy=config["deseq2"]["plate_strategy"],
        n=lambda wildcards: wildcards.n,
        seed=lambda wildcards: wildcards.seed
    wildcard_constraints:
        n=r"[0-9]+",
        seed=r"[0-9]+"
    log:
        "logs/subsample_n{n}_s{seed}.log"
    conda:
        "../envs/deseq2.yaml"
    script:
        "../scripts/subsample.py"


rule aggregate_n_de:
    input:
        expand(
            "results/n{n}_s{seed}/de_genes.tsv",
            n=config["subsampling"]["sizes"],
            seed=config["subsampling"]["seeds"],
        )
    output:
        "results/summary/n_de.tsv"
    log:
        "logs/aggregate_n_de.log"
    conda:
        "../envs/deseq2.yaml"
    script:
        "../scripts/aggregate_n_de.py"
        
rule summary_metrics:
    input:
        full_de="results/full/de_genes.tsv",
        full_all="results/full/deseq2_results.tsv",
        sub_de=expand(
            "results/n{n}_s{seed}/de_genes.tsv",
            n=config["subsampling"]["sizes"],
            seed=config["subsampling"]["seeds"],
        ),
        sub_all=expand(
            "results/n{n}_s{seed}/deseq2_results.tsv",
            n=config["subsampling"]["sizes"],
            seed=config["subsampling"]["seeds"],
        ),
    output:
        tsv="results/summary/metrics.tsv",
        png="results/summary/metrics.png",
    log:
        "logs/summary_metrics.log",
    conda:
        "../envs/deseq2.yaml"
    script:
        "../scripts/compute_metrics.py"


rule plot_benchmarks:
    input:
        benchmarks=expand(
            "benchmarks/deseq2_n{n}_s{seed}.tsv",
            n=config["subsampling"]["sizes"],
            seed=config["subsampling"]["seeds"],
        ),
    output:
        png="results/summary/benchmark.png",
    log:
        "logs/plot_benchmarks.log",
    conda:
        "../envs/deseq2.yaml"
    script:
        "../scripts/plot_benchmarks.py"