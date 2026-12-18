---
name: workflow-run-pitfalls
description: "How to run lbp-microbio Snakemake rules safely during development (metadata, rerun triggers, memory)"
metadata:
  node_type: memory
  type: project
  originSessionId: 2309da59-3039-4c79-8400-1b320f346ffd
  modified: 2026-11-11T15:04:08.111Z
---

- Running `snakemake --workflow-profile none` (no conda) without `--rerun-triggers mtime` makes Snakemake think upstream envs changed. It then starts `LoadFastqBySRR`/`CutAdapters`, deletes their outputs (cutadapt JSON reports) and overwrites metadata. On 2026-11-11 this lost 5 cutadapt reports (regenerated and verified). The cleanup was `snakemake --cleanup-metadata <files>`.
- Always dry-run first and check the job list before a real run. Dev runs in the eda-and-dev env: `pixi run -e eda-and-dev snakemake --workflow-profile none --rerun-triggers mtime ... <explicit targets>`.
- The `func` (PICRUSt2) conda env cannot be rebuilt offline: its post-link script downloads from GitHub.
- The machine has ~14 GB RAM. MaAsLin2 with cores > 1 starts a ~1.3 GB PSOCK worker per core, which caused an OOM. The rule is now `threads: 1` with `mem_mb` (KO ~0.8 GB real). Pass `--resources mem_mb=<limit>`. A full DA run takes ~1.5 h, mostly the KO CPLM runs (~12 min each).
- A user `result.zip` from the docker branch holds a full earlier run and can be used to restore lost outputs.

**Why:** these cost a session crash and lost files. **How to apply:** before any Snakemake run here, dry-run, use mtime triggers for no-conda runs, and cap memory.
