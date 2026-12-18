# Final Quarto report (HTML + Typst PDF): the last step of the pipeline.
# render_report.R saves the `snakemake` object to <temp>/report/snakemake.rds and renders
# workflow/reports/report.qmd with it, so chapters read `sm$input$...` / `sm$params$...` like rule scripts do.


def report_inputs(wildcards):
    files = {
        "ps_raw": "<temp>/ps_raw.rds",
        "reads_loss": "<results>/reads_loss_summary.tsv",
        "dmm": "<temp>/dmm/analysis.rds",
        "dmm_vst": "<temp>/dmm/vst_genus.rds",
        "kegg_ko": config["resources"]["kegg_ko"],
        "association_pairs": "<results>/associations/genus/all_pairs.tsv",
        "association_edges": "<results>/associations/genus/edges.tsv",
        "association_models": "<results>/associations/genus/models.tsv",
        "association_counts": "<results>/associations/genus/test_counts.tsv",
        "association_network": "<results>/associations/genus/network.png",
        "association_heatmap": "<results>/associations/genus/heatmap.png",
        "association_kegg_pairs": "<results>/associations/kegg/all_pairs.tsv",
        "association_kegg_models": "<results>/associations/kegg/models.tsv",
        "association_kegg_counts": "<results>/associations/kegg/test_counts.tsv",
        "association_kegg_deseq2": "<results>/associations/kegg/deseq2.tsv",
    }
    files |= {f"ps_{dataset}": f"<temp>/ps/ps_{dataset}.rds" for dataset in DATASETS}
    files |= {f"vst_{dataset}": f"<temp>/beta/vst_{dataset}.rds" for dataset in DATASETS}
    files |= {
        f"da_{dataset}_{design}_{table}": f"<results>/da/{dataset}/{design}/{table}.tsv"
        for dataset in config["analysis"]["da_datasets"]
        for design in DESIGNS
        for table in DA_TABLES
    }
    files |= {
        f"da_continuous_{dataset}_{table}": f"<results>/da/{dataset}/continuous/{table}.tsv"
        for dataset in CONTINUOUS_DA_DATASETS
        for table in CONTINUOUS_DA_TABLES
    }
    return files


rule RenderReport:
    input:
        unpack(report_inputs),
        qmd="workflow/reports/report.qmd",
        # chapters are `{{< include >}}`d partials; listed so that editing one re-renders the report
        chapters=sorted(str(path) for path in Path("workflow/reports").glob("_*.qmd")),
        da_helpers=["workflow/scripts/da_report.R", "workflow/scripts/plots/da_panels.R"],
        dmm_helpers=["workflow/scripts/plots/dmm.R", "workflow/scripts/plots/pcoa.R"],
    output:
        html="<reports>/report.html",
        pdf="<reports>/report.pdf",
        figures=directory("<figures>/report"),
        snakemake="<temp>/report/snakemake.rds",
    log:
        "<logs>/report.log",
    conda:
        "../envs/report.yaml"
    params:
        designs={name: design["variable"] for name, design in DESIGNS.items()},
        da_datasets=config["analysis"]["da_datasets"],
        references={name: design["reference"] for name, design in DESIGNS.items()},
        covariates=config["analysis"]["covariates"],
        core=config["analysis"]["core"],
        alpha=config["analysis"]["alpha"],
        lfc_threshold=config["analysis"]["lfc_threshold"],
        permutations=config["analysis"]["permutations"],
        top_n=config["analysis"]["top_n"],
        maaslin2_runs=list(MAASLIN2_RUNS),
        association_covariates=ASSOCIATIONS["covariates"],
        association_markers=ASSOCIATIONS["markers"],
        association_runs=list(ASSOCIATION_RUNS),
        association_halla=ASSOCIATIONS["halla"],
        seed=config["rand_seed"],
        dmm_chi_replicates=config["analysis"]["dmm"]["chi_replicates"],
        # upstream settings quoted in the methods text
        batch_size=config["batch_size"],
        trimming=config["trimming"],
        dada2=config["dada2"],
        picrust2_nsti=rules.FunctionalAnalysis.params.nsti,
        kegg_exclude_categories=config["analysis"]["kegg_exclude_categories"],
    script:
        "../scripts/render_report.R"
