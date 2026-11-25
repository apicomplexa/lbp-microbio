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
| `analysis.designs` | Tested designs: name (the `{design}` wildcard) -> sample-sheet `variable`, factor `levels` and contrast `reference`. |
| `analysis.covariates` | Covariates of every model (DESeq2, MaAsLin2, PERMANOVA); single-level ones are dropped. |
| `analysis.kegg_exclude_categories` | KEGG top-level categories removed from the pathway table. |
| `analysis.alpha` | One significance threshold (padj / q-value) for the whole report. |
| `analysis.lfc_threshold`, `analysis.top_n` | Volcano-plot guides; rows of significant-feature tables in the report. |
| `analysis.permutations` | PERMANOVA permutations. |
| `analysis.da_datasets` | Datasets tested for differential abundance (`asv`, `genus`, `ko`, `kegg`). |
| `analysis.maaslin2_grid` | MaAsLin2 runs: every model x normalization x transform combination of each entry. |
| `analysis.associations.datasets` | Feature tables tested against the markers: dataset (`genus`, `kegg`, ...) mapped to a list of marker ids or `all`. Results go to `results/associations/<dataset>/`; PICRUSt2 (non-integer) abundances are truncated to integers for DESeq2, MaAsLin2 gets them as is. HAllA stays genus-only. |
| `analysis.associations.markers` | Explicit continuous predictor columns with English `label` and `transform` (`NONE` or natural `LOG`); all predictors are standardized to one SD after sample selection. |
| `analysis.associations.covariates` | Covariates for continuous associations; the predictor itself and constant covariates are omitted. `Host_age` is used instead of its integer counterpart `personage2357`. |
| `analysis.associations.categorical_covariates` | Covariates treated as factors; the others must be numeric and are centered/scaled. |
| `analysis.associations.exclude_maaslin2_runs` | Existing MaAsLin2 grid entries excluded only from continuous associations (`LM_CLR_LOG` is undefined for negative CLR values). |
| `analysis.associations.halla` | Exploratory, unadjusted Spearman block associations: `metric` and `fnr_threshold`. |
| `example.*` | Parameters of the example module — remove together with it. |

## `samples.tsv` columns

| Column | Description |
|---|---|
| `sample_id` | Unique sample name (letters, digits, `_`, `-`); becomes the `{sample}` wildcard. |
| `group` | Experimental group. |

Execution settings (cores, memory, conda, cluster executor) are **not**
configured here — see `workflow/profiles/`.

## Continuous associations

`pixi run workflow ContinuousAssociations` computes the configured laboratory and anthropometric
associations and exports results under `results/associations/<dataset>/` for every dataset in `analysis.associations.datasets`.
The same results and figures are also required by the main report.
Use a dry run before executing explicit workflow targets.

Each predictor is tested separately with sex, age at sampling, BMI and batch as configured covariates.
BMI is not adjusted for itself; other anthropometric associations are conditional on BMI.
Missing/nonfinite values are excluded per predictor on a shared sample set for both methods;
invalid or censored numeric strings fail explicitly rather than being imputed.
`samples.tsv`, `models.tsv` and `scaling.tsv` record preparation.

`deseq2.tsv` and `maaslin2.tsv` retain native package adjusted values and add `q_global`:
BH across all tested genus × predictor pairs, separately for DESeq2 and each MaAsLin2 run.
Failed tests remain NA and count in the family size. `all_pairs.tsv` records all tests and method support;
`edges.tsv` requires DESeq2 `q_global < analysis.alpha` and at least one significant MaAsLin2 run with
the same nonzero sign. `direction_conflict` records opposite significant effects in other runs.
This agreement is not independent replication and does not guarantee nominal FDR for the final intersection/union rule.
`nodes.tsv`, `network.{png,pdf}` and `heatmap.{png,pdf}` support graph inspection and export.

`pixi run workflow HallaAssociations` runs the additional HAllA analysis in its isolated pinned environment.
It uses genus relative abundance and the configured continuous predictors, without covariate adjustment,
on the joint complete-case set. Outputs are in `results/associations/genus/halla/`.
The `fnr_threshold` permits individually nonsignificant pairs within accepted blocks;
these blocks do not add consensus graph edges.
