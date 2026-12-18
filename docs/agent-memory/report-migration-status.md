---
name: report-migration-status
description: State on 2026-11-11 of moving EDA notebooks into Snakemake rules + Quarto report; open questions and next steps
metadata:
  node_type: memory
  type: project
  originSessionId: 2309da59-3039-4c79-8400-1b320f346ffd
  modified: 2026-11-11T15:04:01.583Z
---

On 2026-11-11 the EDA notebooks (`_eda_taxa`, `_eda_da`, `_eda_fa`, `_eda_meta`) were ported into rules and a Quarto report. Nothing has been committed yet; the user decides on commits.

**Done (verified: `pixi run workflow` finished, dry-run "Nothing to be done"):**
- `workflow/rules/analysis.smk`: KeggHierarchy, PreparePhyloseqs (asv/genus/ko/metacyc/kegg), VstDistance, DESeq2, Maaslin2 (grid from `config.analysis.maaslin2_grid`, 7 runs), DaSummary -> `results/da/<dataset>/<design>/`.
- `workflow/rules/report.smk` + `scripts/render_report.R`: `workflow/reports/report.qmd` + chapters `_01.._05_*.qmd` -> `results/reports/report.{html,pdf}` (Typst), figures in `results/figures/report/` (PNG+PDF).
- `resources.smk`: DownloadKeggHierarchy (storage.http, no sha256: KEGG rebuilds ko00001.keg daily).
- New plot functions: `plots/da_dotchart.R`, `volcano.R`, `save_figure.R`; helpers `beta_stats.R`, `model_utils.R`, `da_report.R`.
- Agreed methodology changes: explicit DESeq2 contrasts vs "Normal LBP" (the notebooks took the default last coefficient, i.e. sex); one `alpha`; 9999 permutations; batch as covariate (dropped while there is 1 level); taxa DA on core; genus with `NArm = FALSE` + "Unclassified <rank>"; designs tertile + binary (`lbp_normal`) everywhere; DA only for asv/genus/ko/kegg (MetaCyc diversity only); English labels Low/Normal/High LBP.

**Open questions for the user:**
- Many KOs have Symbol/Name = NA: `construct_path2keg_map.py` only stores KOs that sit inside KEGG pathways.
- The KO dot chart is coloured by contrast, so its legend tells nothing; maybe colour by something else.
- Chapter 4 (`_04_functional_diversity.qmd`) was finished by an agent that was OOM-killed; it renders, but review it more carefully.
- The README roadmap checkboxes are not updated (left to the user).
- Commit: `pixi.toml`, `pixi.lock` and `workflow/envs/` go together.

**Next steps:** the user reviews the report and writes conclusions; fix the points above if asked; commit.

See [[workflow-run-pitfalls]], [[report-collaboration-preferences]].
