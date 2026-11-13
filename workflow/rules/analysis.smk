# Downstream statistics: per-dataset phyloseq objects, VST distances and differential abundance.
# Cheap steps (PERMANOVA, alpha diversity, plots) run inside the report, see report.smk.

DATASETS = ["asv", "genus", "ko", "metacyc", "kegg"]
# design wildcard -> grouping column of the recoded sample_data (see prepare_phyloseqs.R)
DESIGNS = {"tertile": "lbp_tertile", "binary": "lbp_normal"}
MAASLIN2_RUNS = {
    f"{grid['model']}_{norm}_{tr}": {"model": grid["model"], "normalization": norm, "transform": tr}
    for grid in config["analysis"]["maaslin2_grid"]
    for norm in grid["normalization"]
    for tr in grid["transform"]
}
DA_TABLES = ["deseq2", "maaslin2", "n_significant", "overlap", "overlap_features"]
# Peak memory per R process (measured); KO (~7.5k features) is by far the largest table.
MEM_MB = {"ko": 2000}
MEM_MB_DEFAULT = 1500


wildcard_constraints:
    dataset="|".join(DATASETS),
    design="|".join(DESIGNS),
    run="|".join(MAASLIN2_RUNS),


rule KeggHierarchy:
    input:
        config["resources"]["kegg_ko"],
    output:
        ko="<resources>/ko_meta.tsv",
        pathways="<resources>/kegg_meta.tsv",
        ko_pathway="<resources>/keg2ko.tsv",
    script:
        "../scripts/construct_path2keg_map.py"


rule PreparePhyloseqs:
    input:
        ps_raw="<temp>/ps_raw.rds",
        ko="<results>/picrust2/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz",
        metacyc="<results>/picrust2/pathways_out/path_abun_unstrat.tsv.gz",
        ko_pathway="<resources>/keg2ko.tsv",
        kegg_meta="<resources>/kegg_meta.tsv",
        ko_meta="<resources>/ko_meta.tsv",
    output:
        **{f"ps_{dataset}": f"<temp>/ps/ps_{dataset}.rds" for dataset in DATASETS},
    conda:
        "../envs/prep-ps.yaml"
    params:
        core_detection=config["analysis"]["core"]["detection"],
        core_prevalence=config["analysis"]["core"]["prevalence"],
        lbp_labels=config["analysis"]["lbp_labels"],
        lbp_reference=config["analysis"]["lbp_reference"],
        kegg_exclude_categories=config["analysis"]["kegg_exclude_categories"],
    script:
        "../scripts/prepare_phyloseqs.R"


rule VstDistance:
    input:
        ps="<temp>/ps/ps_{dataset}.rds",
    output:
        vst="<temp>/beta/vst_{dataset}.rds",
    conda:
        "../envs/da-deseq2.yaml"
    script:
        "../scripts/vst_distance.R"


rule DmmEnterotypes:
    input:
        ps="<temp>/ps/ps_genus.rds",
    output:
        rds="<temp>/dmm/analysis.rds",
        ps="<temp>/dmm/ps_genus.rds",
        scores="<results>/dmm/model_scores.tsv",
        assignments="<results>/dmm/assignments.tsv",
        tests="<results>/dmm/association_tests.tsv",
    conda:
        "../envs/dmm.yaml"
    resources:
        mem_mb=1500,
    params:
        seed=config["rand_seed"],
        detection=config["analysis"]["core"]["detection"],
        prevalence=config["analysis"]["core"]["prevalence"],
        max_components=8,
        chi_replicates=2000,
    script:
        "../scripts/dmm_analysis.R"


rule DmmVstDistance:
    input:
        ps="<temp>/dmm/ps_genus.rds",
    output:
        vst="<temp>/dmm/vst_genus.rds",
    conda:
        "../envs/da-deseq2.yaml"
    script:
        "../scripts/vst_distance.R"


rule DESeq2:
    input:
        ps="<temp>/ps/ps_{dataset}.rds",
    output:
        rds="<temp>/da/deseq2/{dataset}_{design}.rds",
        tsv="<results>/da/{dataset}/{design}/deseq2.tsv",
    conda:
        "../envs/da-deseq2.yaml"
    resources:
        mem_mb=lambda wc: MEM_MB.get(wc.dataset, MEM_MB_DEFAULT),
    params:
        group_var=lambda wc: DESIGNS[wc.design],
        reference=config["analysis"]["lbp_reference"],
        covariates=config["analysis"]["covariates"],
    script:
        "../scripts/da_deseq2.R"


rule Maaslin2:
    input:
        ps="<temp>/ps/ps_{dataset}.rds",
    output:
        tsv="<temp>/da/maaslin2/{dataset}/{design}/{run}/results.tsv",
    conda:
        "../envs/da-maaslin2.yaml"
    # MaAsLin2 starts a ~1.3 GB PSOCK worker per extra core; parallelism comes from running many runs at once instead
    threads: 1
    resources:
        mem_mb=lambda wc: MEM_MB.get(wc.dataset, MEM_MB_DEFAULT),
    params:
        group_var=lambda wc: DESIGNS[wc.design],
        reference=config["analysis"]["lbp_reference"],
        covariates=config["analysis"]["covariates"],
        model=lambda wc: MAASLIN2_RUNS[wc.run]["model"],
        normalization=lambda wc: MAASLIN2_RUNS[wc.run]["normalization"],
        transform=lambda wc: MAASLIN2_RUNS[wc.run]["transform"],
        seed=config["rand_seed"],
        outdir=lambda wc, output: f"{subpath(output.tsv, parent= True)}/maaslin2",
    script:
        "../scripts/da_maaslin2.R"


rule DaSummary:
    input:
        deseq2="<results>/da/{dataset}/{design}/deseq2.tsv",
        maaslin2=expand("<temp>/da/maaslin2/{{dataset}}/{{design}}/{run}/results.tsv", run=MAASLIN2_RUNS),
    output:
        **{table: f"<results>/da/{{dataset}}/{{design}}/{table}.tsv" for table in DA_TABLES if table != "deseq2"},
    conda:
        "../envs/prep-ps.yaml"
    params:
        runs=list(MAASLIN2_RUNS),
        alpha=config["analysis"]["alpha"],
    script:
        "../scripts/da_summary.R"
