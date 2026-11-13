# Continuous genus associations; the exploratory HAllA target is run separately.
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


rule PrepareAssociations:
    input:
        ps="<temp>/ps/ps_genus.rds",
        helpers="workflow/scripts/association_utils.R",
    output:
        bundle="<temp>/associations/genus/prepared.rds",
        samples="<results>/associations/genus/samples.tsv",
        models="<results>/associations/genus/models.tsv",
        scaling="<results>/associations/genus/scaling.tsv",
    conda:
        "../envs/prep-ps.yaml"
    resources:
        mem_mb=1500,
    params:
        markers=ASSOCIATIONS["markers"],
        covariates=ASSOCIATIONS["covariates"],
        categorical_covariates=ASSOCIATIONS["categorical_covariates"],
    script:
        "../scripts/prepare_associations.R"


rule AssociationDESeq2:
    input:
        bundle=rules.PrepareAssociations.output.bundle,
        helpers="workflow/scripts/association_utils.R",
    output:
        rds="<temp>/associations/genus/deseq2/{marker}.rds",
        tsv="<temp>/associations/genus/deseq2/{marker}.tsv",
    log:
        "<logs>/associations/deseq2/{marker}.log",
    wildcard_constraints:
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
        tsv="<temp>/associations/genus/maaslin2/{marker}/{run}/results.tsv",
    log:
        "<logs>/associations/maaslin2/{marker}/{run}.log",
    wildcard_constraints:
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
        deseq2=expand("<temp>/associations/genus/deseq2/{marker}.tsv", marker=ASSOCIATION_MARKERS),
        maaslin2=expand(
            "<temp>/associations/genus/maaslin2/{marker}/{run}/results.tsv",
            marker=ASSOCIATION_MARKERS,
            run=ASSOCIATION_RUNS,
        ),
        helpers="workflow/scripts/association_summary_utils.R",
    output:
        deseq2="<results>/associations/genus/deseq2.tsv",
        maaslin2="<results>/associations/genus/maaslin2.tsv",
        pairs="<results>/associations/genus/all_pairs.tsv",
        edges="<results>/associations/genus/edges.tsv",
        nodes="<results>/associations/genus/nodes.tsv",
        counts="<results>/associations/genus/test_counts.tsv",
    conda:
        "../envs/prep-ps.yaml"
    resources:
        mem_mb=1500,
    params:
        runs=list(ASSOCIATION_RUNS),
        markers=ASSOCIATION_MARKERS,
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
        network_png="<results>/associations/genus/network.png",
        network_pdf="<results>/associations/genus/network.pdf",
        heatmap_png="<results>/associations/genus/heatmap.png",
        heatmap_pdf="<results>/associations/genus/heatmap.pdf",
    conda:
        "../envs/report.yaml"
    resources:
        mem_mb=1500,
    script:
        "../scripts/association_plots.R"


rule ContinuousAssociations:
    input:
        rules.PrepareAssociations.output,
        rules.AssociationSummary.output,
        rules.AssociationPlots.output,


rule PrepareHalla:
    input:
        bundle=rules.PrepareAssociations.output.bundle,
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
