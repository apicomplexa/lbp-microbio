# Project memory imported from Claude Code

Imported on 2026-11-12 from
`~/.config/claude/projects/-home-apicomplexa-Documents-projects-lbp-microbio/memory/`.
The three topic files below are verbatim copies of the saved memories dated 2026-11-11.
Session transcripts, clinical data and secrets were not imported.

Read these notes before analysis, report changes or workflow execution:

- [Report collaboration preferences](report-collaboration-preferences.md)
- [Workflow run pitfalls](workflow-run-pitfalls.md)
- [Report migration status](report-migration-status.md)

## Applying these notes in Codex

- Reply in Russian. Keep exploratory notebooks read-only. Report prose is English and methods only;
  the author writes conclusions and interpretation.
- Study existing material before editing analysis/report code. Clarify unresolved methodology and
  notebook bugs with the user before changing them. Previously agreed methodology is recorded in the migration note.
- Feed report paths and parameters through `sm$input` / `sm$params`; put plot helpers in
  `workflow/scripts/plots/`.
- Dry-run and inspect the job list before executing workflow targets. For development without conda use
  explicit targets and `--workflow-profile none --rerun-triggers mtime`, as described in the pitfalls note.
  Respect memory limits; the current default profile caps `mem_mb` at 10000 and MaAsLin2 uses one thread.
- Migration status, prior successful validation, open questions, timing, machine memory and backup
  availability describe the source session. Recheck current files and outputs before treating them as current facts.
  Importing these notes did not rerun the workflow or validate the report.
- The Sonnet delegation preference describes the Claude workflow. Preserve it as historical context;
  follow current Codex delegation/model instructions and available capabilities without silently substituting a model.
- Do not create commits without the user's instruction. Existing uncommitted work belongs to the user.

At import, the current source confirmed explicit DESeq2 contrasts, `NArm = FALSE`, single-level covariate
handling, `alpha: 0.05`, 9999 permutations, the report chapter files, and the one-thread MaAsLin2 rule.
