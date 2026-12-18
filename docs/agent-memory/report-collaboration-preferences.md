---
name: report-collaboration-preferences
description: "How the user wants analysis/report work organised in lbp-microbio (delegation, methodology, text)"
metadata:
  node_type: memory
  type: feedback
  originSessionId: 2309da59-3039-4c79-8400-1b320f346ffd
  modified: 2026-11-11T15:04:13.156Z
---

- Before editing, study the material, then ask about unclear details; start writing only after answers. The user answers in batches and expects a review of their answers plus follow-up questions.
- Large tasks: isolated code goes to Sonnet subagents; the main agent only integrates (rules, config, reviewing and testing what the agents produce).
- Never change methodology without asking. Bugs found in notebooks are raised as questions; the user decides.
- EDA notebooks in `workflow/notebooks/` are read-only.
- Quarto report: English, methods only, no conclusions or interpretation (the user writes those). Report paths and params come from Snakemake (`sm$input` / `sm$params`), never hard-coded. Plot code goes to `workflow/scripts/plots/` in the existing style.
- The user writes in Russian; reply in Russian.

**Why:** stated explicitly by the user on 2026-11-11. **How to apply:** for any further report or analysis work in this repo.
