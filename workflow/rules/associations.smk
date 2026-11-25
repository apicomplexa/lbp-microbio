# Continuous associations of feature tables (genus, KEGG pathways, ...) with markers; the exploratory HAllA target
# is genus-only and is run separately.
ASSOCIATIONS = config["analysis"]["associations"]
ASSOCIATION_MARKERS = list(ASSOCIATIONS["markers"])
unknown_runs = set(ASSOCIATIONS["exclude_maaslin2_runs"]) - MAASLIN2_RUNS.keys()
if unknown_runs:
    raise ValueError(f"Unknown excluded MaAsLin2 runs: {sorted(unknown_runs)}")
ASSOCIATION_RUNS = {
    name: method for name, method in MAASLIN2_RUNS.items() if name not in ASSOCIATIONS["exclude_maaslin2_runs"]
}
if not ASSOCIATION_RUNS:
    raise ValueError("At least one MaAsLin2 run is required for continuous associations")
# dataset -> marker ids tested on it ("all" = every marker)
ASSOCIATION_DATASET_MARKERS = {
    dataset: ASSOCIATION_MARKERS if markers == "all" else list(markers)
    for dataset, markers in ASSOCIATIONS["datasets"].items()
}
for dataset, markers in ASSOCIATION_DATASET_MARKERS.items():
    if dataset not in DATASETS:
        raise ValueError(f"Unknown association dataset: {dataset}")
    if set(markers) - set(ASSOCIATION_MARKERS):
        raise ValueError(
            f"Unknown markers for association dataset {dataset}: {sorted(set(markers) - set(ASSOCIATION_MARKERS))}"
        )
ASSOCIATION_DATASETS = list(ASSOCIATION_DATASET_MARKERS)
# Feature noun used in plots/nodes and the annotation column holding readable feature names (None = feature id)
ASSOCIATION_FEATURES = {"genus": ("Genus", None), "kegg": ("Pathway", "Pathway")}
# Datasets whose abundances are real integer counts; the others (PICRUSt2 predictions) are truncated for DESeq2
ASSOCIATION_INTEGER_DATASETS = ["asv", "genus"]


rule PrepareAssociations:
    input:
        ps="<temp>/ps/ps_{dataset}.rds",
        helpers="workflow/scripts/association_utils.R",
    output:
        bundle="<temp>/associations/{dataset}/prepared.rds",
        samples="<results>/associations/{dataset}/samples.tsv",
        models="<results>/associations/{dataset}/models.tsv",
        scaling="<results>/associations/{dataset}/scaling.tsv",
    wildcard_constraints:
        dataset="|".join(ASSOCIATION_DATASETS),
    conda:
        "../envs/prep-ps.yaml"
    resources:
        mem_mb=1500,
    params:
        markers=lambda wc: {m: ASSOCIATIONS["markers"][m] for m in ASSOCIATION_DATASET_MARKERS[wc.dataset]},
        integer_counts=lambda wc: wc.dataset in ASSOCIATION_INTEGER_DATASETS,
        covariates=ASSOCIATIONS["covariates"],
        categorical_covariates=ASSOCIATIONS["categorical_covariates"],
    script:
        "../scripts/prepare_associations.R"


rule AssociationDESeq2:
    input:
        bundle=rules.PrepareAssociations.output.bundle,
        helpers="workflow/scripts/association_utils.R",
    output:
        rds="<temp>/associations/{dataset}/deseq2/{marker}.rds",
        tsv="<temp>/associations/{dataset}/deseq2/{marker}.tsv",
    log:
        "<logs>/associations/{dataset}/deseq2/{marker}.log",
    wildcard_constraints:
        dataset="|".join(ASSOCIATION_DATASETS),
        marker="|".join(ASSOCIATION_MARKERS),
    conda:
        "../envs/da-deseq2.yaml"
    resources:
        mem_mb=1500,
    params:
        marker=lambda wc: wc.marker,
        alpha=config["analysis"]["alpha"],
    script:
        "../scripts/association_deseq2.R"


rule AssociationMaaslin2:
    input:
        bundle=rules.PrepareAssociations.output.bundle,
        helpers="workflow/scripts/association_utils.R",
    output:
        tsv="<temp>/associations/{dataset}/maaslin2/{marker}/{run}/results.tsv",
    log:
        "<logs>/associations/{dataset}/maaslin2/{marker}/{run}.log",
    wildcard_constraints:
        dataset="|".join(ASSOCIATION_DATASETS),
        marker="|".join(ASSOCIATION_MARKERS),
        run="|".join(ASSOCIATION_RUNS),
    conda:
        "../envs/da-maaslin2.yaml"
    threads: 1
    resources:
        mem_mb=1500,
    params:
        marker=lambda wc: wc.marker,
        model=lambda wc: ASSOCIATION_RUNS[wc.run]["model"],
        normalization=lambda wc: ASSOCIATION_RUNS[wc.run]["normalization"],
        transform=lambda wc: ASSOCIATION_RUNS[wc.run]["transform"],
        seed=config["rand_seed"],
        outdir=lambda wc, output: f"{subpath(output.tsv, parent= True)}/maaslin2",
    script:
        "../scripts/association_maaslin2.R"


rule AssociationSummary:
    input:
        bundle=rules.PrepareAssociations.output.bundle,
        deseq2=lambda wc: expand(
            "<temp>/associations/{dataset}/deseq2/{marker}.tsv",
            dataset=wc.dataset,
            marker=ASSOCIATION_DATASET_MARKERS[wc.dataset],
        ),
        maaslin2=lambda wc: expand(
            "<temp>/associations/{dataset}/maaslin2/{marker}/{run}/results.tsv",
            dataset=wc.dataset,
            marker=ASSOCIATION_DATASET_MARKERS[wc.dataset],
            run=ASSOCIATION_RUNS,
        ),
        helpers="workflow/scripts/association_summary_utils.R",
    output:
        deseq2="<results>/associations/{dataset}/deseq2.tsv",
        maaslin2="<results>/associations/{dataset}/maaslin2.tsv",
        pairs="<results>/associations/{dataset}/all_pairs.tsv",
        edges="<results>/associations/{dataset}/edges.tsv",
        nodes="<results>/associations/{dataset}/nodes.tsv",
        counts="<results>/associations/{dataset}/test_counts.tsv",
    wildcard_constraints:
        dataset="|".join(ASSOCIATION_DATASETS),
    conda:
        "../envs/prep-ps.yaml"
    resources:
        mem_mb=1500,
    params:
        runs=list(ASSOCIATION_RUNS),
        markers=lambda wc: ASSOCIATION_DATASET_MARKERS[wc.dataset],
        feature_type=lambda wc: ASSOCIATION_FEATURES.get(wc.dataset, (wc.dataset, None))[0],
        label_column=lambda wc: ASSOCIATION_FEATURES.get(wc.dataset, (wc.dataset, None))[1],
        alpha=config["analysis"]["alpha"],
    script:
        "../scripts/association_summary.R"


rule AssociationPlots:
    input:
        pairs=rules.AssociationSummary.output.pairs,
        edges=rules.AssociationSummary.output.edges,
        nodes=rules.AssociationSummary.output.nodes,
        helpers=["workflow/scripts/plots/associations.R", "workflow/scripts/plots/save_figure.R"],
    output:
        network_png="<results>/associations/{dataset}/network.png",
        network_pdf="<results>/associations/{dataset}/network.pdf",
        heatmap_png="<results>/associations/{dataset}/heatmap.png",
        heatmap_pdf="<results>/associations/{dataset}/heatmap.pdf",
    wildcard_constraints:
        dataset="|".join(ASSOCIATION_DATASETS),
    conda:
        "../envs/report.yaml"
    resources:
        mem_mb=1500,
    params:
        feature_type=lambda wc: ASSOCIATION_FEATURES.get(wc.dataset, (wc.dataset, None))[0],
    script:
        "../scripts/association_plots.R"


rule ContinuousAssociations:
    input:
        expand(
            [
                *rules.PrepareAssociations.output,
                *rules.AssociationSummary.output,
                *rules.AssociationPlots.output,
            ],
            dataset=ASSOCIATION_DATASETS,
        ),


rule PrepareHalla:
    input:
        bundle="<temp>/associations/genus/prepared.rds",
        helpers="workflow/scripts/association_utils.R",
    output:
        genera="<results>/associations/genus/halla_input/genera.tsv",
        markers="<results>/associations/genus/halla_input/markers.tsv",
        samples="<results>/associations/genus/halla_input/samples.tsv",
    conda:
        "../envs/prep-ps.yaml"
    resources:
        mem_mb=1500,
    script:
        "../scripts/prepare_halla.R"


rule HallaAssociations:
    input:
        genera=rules.PrepareHalla.output.genera,
        markers=rules.PrepareHalla.output.markers,
        samples=rules.PrepareHalla.output.samples,
    output:
        results=directory("<results>/associations/genus/halla"),
    log:
        "<logs>/associations/halla.log",
    conda:
        "../envs/halla.yaml"
    threads: 1
    resources:
        mem_mb=2000,
    params:
        metric=ASSOCIATIONS["halla"]["metric"],
        fnr_threshold=ASSOCIATIONS["halla"]["fnr_threshold"],
        alpha=config["analysis"]["alpha"],
        seed=config["rand_seed"],
    script:
        "../scripts/association_halla.py"
