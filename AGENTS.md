# Repository Guidelines

## Project Structure & Module Organization

This repository analyzes gut microbiome associations with LBP using 16S rRNA data. `workflow/Snakefile` orchestrates processing, statistical analysis, and HTML/PDF reports.

- `workflow/rules/`: modular Snakemake rules; `workflow/scripts/`: R/Python analysis and plotting helpers.
- `workflow/reports/`: Quarto report and `_NN_*.qmd` chapter partials; `workflow/notebooks/`: exploratory work outside the workflow DAG.
- `config/`: analysis settings and local sample sheets; `workflow/schemas/`: configuration validation.
- `workflow/profiles/`: execution settings; `workflow/envs/`: generated rule environments.
- `data/` and `resources/`: inputs and references; `results/` and `logs/`: generated outputs.

## Build, Test, and Development Commands

Run commands from the repository root on Linux x86-64:

- `pixi install`: install the default workflow runner.
- `pixi run dry-run`: validate workflow planning and show pending jobs.
- `pixi run workflow --cores 16`: execute the pipeline; append a target file or rule to run a subset.
- `pixi run dag`: generate `results/reports/workflow-dag.pdf`.
- `pixi run -e eda-and-dev fmt`: format Python, Snakemake, and R sources.
- `pixi run -e eda-and-dev lint`: run Ruff, snakefmt checks, Snakemake lint, and lintr.
- `pixi run -e eda-and-dev hooks`: install pre-commit hooks and notebook output stripping.

## Coding Style & Naming Conventions

Use four-space indentation for Python and Snakemake, two spaces for R, and a 120-character line limit. Follow Ruff, snakefmt, and Air formatting. Use descriptive `snake_case` script/function names and PascalCase rule names. Reference configured Snakemake pathvars such as `<results>` and `<temp>` rather than hard-coded output directories.

## Testing Guidelines

There is no automated test suite or coverage requirement. Validate code changes with linting and a workflow dry run. For analysis changes, execute the affected target with available local inputs and inspect tables, logs, and report figures. Document validation commands and missing-data limitations in the PR.

## Commit & Pull Request Guidelines

History favors short, descriptive subjects with action verbs, such as `Add`, `Fix`, or `Refactor`; no enforced prefix scheme is evident. Keep commits focused. PRs should explain the analysis or behavior change, link relevant issues, record validation, and include report screenshots when presentation changes.

## Environments & Data Handling

Change dependencies in `pixi.toml`, run `pixi run export-envs`, and commit the manifest, lockfile, and generated environments together. Never hand-edit generated environment specifications. Keep clinical sample sheets, raw data, reference databases, outputs, and `.env` secrets out of commits.

## Project Memory and Collaboration

Read [project memory](docs/agent-memory/MEMORY.md) before analysis/report work or workflow execution.
It indexes the Claude Code memories imported on 2026-11-12, including agreed methodology,
workflow execution pitfalls, report status, and collaboration preferences. Treat dated status as historical;
check the current source and outputs before relying on it.

- Reply to the user in Russian. Keep `workflow/notebooks/` read-only.
- Study existing analysis before editing; ask about unresolved methodology and notebook bugs before changing them.
- Write report prose in English, methods only; the author supplies conclusions and interpretation.
- Always dry-run and inspect planned jobs before executing workflow targets. For development runs without conda,
  use explicit targets and `--workflow-profile none --rerun-triggers mtime`; respect configured memory limits.
- Create commits only when the user requests them.
