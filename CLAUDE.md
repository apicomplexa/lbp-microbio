# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

Snakemake workflow analysing how the gut microbiome relates to lipopolysaccharide-binding protein (LBP) levels. Input is paired-end 16S rRNA V3–V4 amplicon data from SRA (PRJNA1225157). The pipeline downloads reads, trims primers, runs DADA2 to infer ASVs, assigns taxonomy with DECIPHER IdTaxa against SILVA r138.2, builds a phyloseq object, and predicts function with PICRUSt2. Downstream statistics (DESeq2 / MaAsLin2 differential abundance, VST distances) run as rules, and everything ends in a Quarto report (HTML + Typst PDF). Exploration still happens in notebooks. The roadmap in `README.md` shows what is done and what is planned.

## Commands

All tooling comes from pixi. Always run commands from the repo root, because `configfile:`, pathvars and notebook/Quarto working dirs all assume it.

```bash
pixi install
pixi run dry-run                 # snakemake --dry-run (re-exports envs first)
pixi run workflow [--cores 16]   # extra args go to snakemake
pixi run workflow <target-file-or-RuleName>   # build a single output / rule
pixi run assign-batches          # snakemake AssignBatches: config/samples_no_batch.tsv -> config/samples.tsv
pixi run unlock | dag | sm-report
pixi run fmt                     # ruff + snakefmt + air (R)
pixi run lint                    # ruff, snakefmt --check, snakemake --lint, lintr
pixi run hooks                   # pre-commit + nbstripout
pixi run kernels                 # Jupyter kernels bound to eda-and-dev env
```

There is no test suite. Validate changes with `pixi run dry-run` or `pixi run lint`.

## Environments

`pixi.toml` is the single source of truth for software. Each non-interactive pixi environment, such as `load-samples`, `dada2-pipe`, `dada2-save`, `func` or `save-func`, is a rule environment. `utils/export_envs.py` (`pixi run export-envs`) exports each one to `workflow/envs/<env>.yaml` plus `<env>.linux-64.pin.txt`, and rules reference them with `conda: "../envs/<env>.yaml"`.

- **Never edit `workflow/envs/*` by hand.** To add a package, run `pixi add --feature <feature> <pkg>` and then `pixi run export-envs`. Commit `pixi.toml`, `pixi.lock` and `workflow/envs/` together. The pre-commit hook re-exports automatically and fails the commit if the envs changed.
- A new rule environment needs a `[feature.X]` plus an entry under `[environments]` with `no-default-feature = true`. Put it in `solve-group = "main"` unless it conflicts with other environments. `func` (PICRUSt2) is outside the group because it conflicts.
- `eda-and-dev` is the interactive env for notebooks, editors and linters. `default` only runs Snakemake. Neither is exported.

## Workflow architecture

- `workflow/Snakefile` is the entry point. It includes the `rules/*.smk` modules in order: `common`, `resources`, `load_and_filter`, `dada2`, `fa`, `analysis`, `report`, and `notify`, which is optional and controlled by `config.notify.telegram`. `rule all` targets the rendered report `<reports>/report.{html,pdf}`.
- `rules/common.smk` validates `config/config.yaml` and the sample sheet against `workflow/schemas/`. It loads `SAMPLES` (indexed by the `Run` column, which holds SRR IDs), sets `sample`/`batch` wildcard constraints, and provides helpers like `samples_by_group`. If `config/samples.tsv` is missing, `SAMPLES = []`, so only `AssignBatches` can run.
- **Paths use Snakemake pathvars**, written as `"<results>/x"`, `"<temp>/x"`, `"<samples>/x"`, `"<figures>/x"`, `"<reports>/x"`, `"<logs>/x"`. They are defined under `pathvars:` in `config/config.yaml`. Use them instead of hard-coded directories.
- Data flow: SRA `fasterq-dump` → gzip → cutadapt (primers hard-coded in `load_and_filter.smk`) → DADA2 filterAndTrim → error models learned per read direction across all samples → **ASV calling per batch**, using the `batch` column assigned randomly by `AssignBatches` → merge batches → chimera removal → IdTaxa → `SaveResults`. `SaveResults` writes `results/ASVs.fa`, `ASVs_counts.tsv`, `ASVs_taxa.tsv`, the reads-loss summary and `data/temp/ps_raw.rds` (the phyloseq object with sample metadata). PICRUSt2 reads `ASVs.fa` and `ASVs_counts.tsv`.
- The SILVA IdTaxa training set is downloaded by `resources.smk` through `snakemake-storage-plugin-http` and checked with `ensure(sha256=...)`. The URL and hash are in `config.resources`. The KEGG Orthology hierarchy (`ko00001.keg`) is fetched the same way by `DownloadKeggHierarchy`, but without a checksum because KEGG rebuilds it daily; `KeggHierarchy` parses it into the KO/pathway tables.
- PICRUSt2 runs with `PYTHONPATH` pointing at `workflow/scripts/picrust2/`. The `sitecustomize.py` there raises Python's recursion limit, which dendropy needs for deep trees. Keep this when changing the rule.
- Rule scripts are R files in `workflow/scripts/` that read inputs and params from the injected `snakemake` S4 object, such as `snakemake@input$seqtab`. `workflow/scripts/plots/*.R` and `asv_vst_normalization.R` are helper libraries that notebooks load with `source("workflow/scripts/...")`. They are not rule scripts.
- Execution settings are kept separate from analysis parameters. Cores, memory and conda settings live in `workflow/profiles/default/config.yaml`, which Snakemake picks up automatically. Analysis parameters live in `config/config.yaml`, and a new key there must also be added to `workflow/schemas/config.schema.yaml`.
- Telegram notifications read `TG_BOT_TOKEN` / `TG_CHAT_ID` from the environment or from an untracked `.env`.

## Notebooks and reports

- `analysis.smk` builds the analysis datasets (`<temp>/ps/ps_{asv,genus,ko,metacyc,kegg}.rds`, with the groups of each design from `analysis.designs` in config, columns defined in `workflow/notebooks/_eda_meta.py.ipynb`), VST distances, DESeq2 and a grid of MaAsLin2 runs per `{dataset}`/`{design}`; `DaSummary` writes counts and DESeq2/MaAsLin2 overlaps to `results/da/`. Analysis parameters live under `analysis:` in `config/config.yaml`.
- `report.smk` renders `workflow/reports/report.qmd`. `render_report.R` saves `list(input, output, params)` of the rule to `<temp>/report/snakemake.rds`, and the report reads it as `sm$input$...` / `sm$params$...` (never hard-code paths or parameters in chapters). Chapters are `_NN_*.qmd` partials pulled in with `{{< include >}}`. Text is methods only; conclusions are written by the author. Figures are saved through `plots/save_figure.R` to `<figures>/report/` as PNG + PDF. Re-render by hand after one workflow run with `pixi run -e eda-and-dev quarto render workflow/reports/report.qmd`.
- `workflow/notebooks/` holds exploratory notebooks outside the DAG. They are named `_eda_<topic>.(r.)ipynb` or `_dev_<rule>.(r.)ipynb`, and nbstripout removes their outputs on commit. They run from the repo root. Stable code moves into `workflow/scripts/` plus a rule, and deliverables become `.qmd` files rendered into `results/reports/` (`_quarto.yml` sets `execute-dir: project`).

## Conventions

- Line length is 120 for Python (ruff), Snakemake (snakefmt) and R. R is formatted with air using 2-space indentation and linted with `.lintr`. Ruff and lintr both treat `snakemake` as a known global.
- Rule names are PascalCase.
- `data/`, `resources/`, `results/`, `logs/` and `config/samples*.tsv` are git-ignored. The sample sheet contains clinical metadata, so never commit it.
