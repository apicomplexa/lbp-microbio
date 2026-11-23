#!/usr/bin/env python
"""Add the LBP design columns to existing sample sheets without reassigning batches.

workflow/notebooks/_eda_meta.py.ipynb defines lbp_tertile / lbp_normal for new sample sheets.
This script applies the same rule to sheets made before that, so `pixi run assign-batches`
(which shuffles batches at random and so re-runs DADA2) is not needed. Every other cell is
copied unchanged; the original file is kept as <file>.bak.

Usage: python utils/add_lbp_groups.py config/samples_no_batch.tsv config/samples.tsv
"""

import shutil
import sys
from pathlib import Path

import pandas as pd

# keep in sync with workflow/notebooks/_eda_meta.py.ipynb
LBP_LABELS = {"Низкий ЛПБ": "Low LBP", "Средний ЛПБ": "Normal LBP", "Высокий ЛПБ": "High LBP"}


def add_lbp_groups(path: Path) -> None:
    # strings only, so that numbers and empty cells are written back exactly as they were read
    sheet = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    tertile = sheet["lpb_tertile"].map(LBP_LABELS)
    if tertile.isna().any():
        unknown = sorted(set(sheet.loc[tertile.isna(), "lpb_tertile"]))
        sys.exit(f"{path}: lpb_tertile level(s) missing from LBP_LABELS: {unknown}")
    sheet["lbp_tertile"] = tertile
    sheet["lbp_normal"] = tertile.where(tertile == "Normal LBP", "Abnormal LBP")
    shutil.copy2(path, path.with_name(path.name + ".bak"))
    sheet.to_csv(path, sep="\t", index=False)
    print(f"{path}: {pd.crosstab(sheet['lbp_tertile'], sheet['lbp_normal']).to_dict()}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for arg in sys.argv[1:]:
        add_lbp_groups(Path(arg))
