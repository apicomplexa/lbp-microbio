# Configuration

Everything a user of this workflow is expected to edit lives here.

| File | Purpose |
|---|---|
| `config.yaml` | Analysis parameters and directory layout (`pathvars`). Validated against `workflow/schemas/config.schema.yaml`. |
| `samples.tsv` | Sample sheet, one row per sample. Validated against `workflow/schemas/samples.schema.yaml`. |

## `config.yaml` keys

| Key | Description |
|---|---|
| `samples` | Path to the sample sheet. |
| `pathvars.*` | Directories referenced in rules as `<name>` (e.g. `<results>/table.tsv`). |
| `notify.telegram` | Send start/success/failure messages to Telegram (needs `TG_BOT_TOKEN`, `TG_CHAT_ID`). |
| `resources.kegg_ko`, `resources.kegg_ko_url` | KEGG Orthology hierarchy (`ko00001.keg`), downloaded when missing. |
| `analysis.core` | `microbiome::core()` detection / prevalence thresholds defining the core ASVs. |
| `analysis.lbp_labels`, `analysis.lbp_reference` | Sample-sheet LBP tertile levels -> English labels; the reference level of every contrast. |
| `analysis.covariates` | Covariates of every model (DESeq2, MaAsLin2, PERMANOVA); single-level ones are dropped. |
| `analysis.kegg_exclude_categories` | KEGG top-level categories removed from the pathway table. |
| `analysis.alpha` | One significance threshold (padj / q-value) for the whole report. |
| `analysis.lfc_threshold`, `analysis.top_n` | Volcano-plot guides; rows of significant-feature tables in the report. |
| `analysis.permutations` | PERMANOVA permutations. |
| `analysis.da_datasets` | Datasets tested for differential abundance (`asv`, `genus`, `ko`, `kegg`). |
| `analysis.maaslin2_grid` | MaAsLin2 runs: every model x normalization x transform combination of each entry. |
| `example.*` | Parameters of the example module — remove together with it. |

## `samples.tsv` columns

| Column | Description |
|---|---|
| `sample_id` | Unique sample name (letters, digits, `_`, `-`); becomes the `{sample}` wildcard. |
| `group` | Experimental group. |

Execution settings (cores, memory, conda, cluster executor) are **not**
configured here — see `workflow/profiles/`.
