# Differential abundance with linear LBP on its original scale.
CONTINUOUS_DA_DATASETS = config["analysis"]["da_datasets"]
CONTINUOUS_DA_MARKER = "lpb"
CONTINUOUS_DA_TABLES = ["models", "deseq2", "maaslin2", "overlap"]


rule PrepareContinuousDa:
    input:
        ps="<temp>/ps/ps_{dataset}.rds",
        helpers="workflow/scripts/association_utils.R",
    output:
        bundle="<temp>/da/continuous/{dataset}/prepared.rds",
        samples="<results>/da/{dataset}/continuous/samples.tsv",
        models="<results>/da/{dataset}/continuous/models.tsv",
        scaling="<results>/da/{dataset}/continuous/scaling.tsv",
    wildcard_constraints:
        dataset="|".join(CONTINUOUS_DA_DATASETS),
    conda:
        "../envs/prep-ps.yaml"
    resources:
        mem_mb=lambda wc: MEM_MB.get(wc.dataset, MEM_MB_DEFAULT),
    params:
        markers={CONTINUOUS_DA_MARKER: {"label": "LBP", "transform": "NONE"}},
        integer_counts=lambda wc: wc.dataset in ASSOCIATION_INTEGER_DATASETS,
        covariates=config["analysis"]["covariates"],
        categorical_covariates=ASSOCIATIONS["categorical_covariates"],
    script:
        "../scripts/prepare_associations.R"


rule ContinuousDaDESeq2:
    input:
        bundle=rules.PrepareContinuousDa.output.bundle,
        helpers="workflow/scripts/association_utils.R",
    output:
        rds="<temp>/da/continuous/{dataset}/deseq2.rds",
        tsv="<temp>/da/continuous/{dataset}/deseq2.tsv",
    log:
        "<logs>/da/continuous/{dataset}/deseq2.log",
    conda:
        "../envs/da-deseq2.yaml"
    resources:
        mem_mb=lambda wc: MEM_MB.get(wc.dataset, MEM_MB_DEFAULT),
    params:
        marker=CONTINUOUS_DA_MARKER,
        alpha=config["analysis"]["alpha"],
    script:
        "../scripts/da_continuous_deseq2.R"


rule ContinuousDaMaaslin2:
    input:
        bundle=rules.PrepareContinuousDa.output.bundle,
        helpers="workflow/scripts/association_utils.R",
    output:
        tsv="<temp>/da/continuous/{dataset}/maaslin2/{run}/results.tsv",
    log:
        "<logs>/da/continuous/{dataset}/maaslin2/{run}.log",
    wildcard_constraints:
        run="|".join(ASSOCIATION_RUNS),
    conda:
        "../envs/da-maaslin2.yaml"
    threads: 1
    resources:
        mem_mb=lambda wc: MEM_MB.get(wc.dataset, MEM_MB_DEFAULT),
    params:
        marker=CONTINUOUS_DA_MARKER,
        model=lambda wc: ASSOCIATION_RUNS[wc.run]["model"],
        normalization=lambda wc: ASSOCIATION_RUNS[wc.run]["normalization"],
        transform=lambda wc: ASSOCIATION_RUNS[wc.run]["transform"],
        seed=config["rand_seed"],
        outdir=lambda wc, output: f"{subpath(output.tsv, parent= True)}/maaslin2",
    script:
        "../scripts/association_maaslin2.R"


rule ContinuousDaSummary:
    input:
        deseq2=rules.ContinuousDaDESeq2.output.tsv,
        maaslin2=expand("<temp>/da/continuous/{{dataset}}/maaslin2/{run}/results.tsv", run=ASSOCIATION_RUNS),
        helpers="workflow/scripts/association_summary_utils.R",
    output:
        deseq2="<results>/da/{dataset}/continuous/deseq2.tsv",
        maaslin2="<results>/da/{dataset}/continuous/maaslin2.tsv",
        overlap="<results>/da/{dataset}/continuous/overlap.tsv",
    conda:
        "../envs/prep-ps.yaml"
    params:
        runs=list(ASSOCIATION_RUNS),
        alpha=config["analysis"]["alpha"],
    script:
        "../scripts/da_continuous_summary.R"
