"""Run exploratory HAllA in a fresh output directory, including an empty-result figure."""

import importlib.metadata
import json
import os
import subprocess
import tempfile
from pathlib import Path


def run_halla(sm):
    output = Path(sm.output.results)
    output.mkdir(parents=True, exist_ok=True)
    environment = dict(os.environ, MPLBACKEND="Agg")
    with tempfile.TemporaryDirectory(prefix="halla-", dir=output.parent) as temporary:
        result = Path(temporary) / "results"
        command = [
            "halla",
            "-x",
            str(sm.input.genera),
            "-y",
            str(sm.input.markers),
            "-o",
            str(result),
            "-m",
            sm.params.metric,
            "--fdr_alpha",
            str(sm.params.alpha),
            "--fdr_method",
            "fdr_bh",
            "--fnr_thresh",
            str(sm.params.fnr_threshold),
            "--seed",
            str(sm.params.seed),
            "--num_threads",
            str(sm.threads),
            "--no_progress",
            "--no_hallagram",
        ]
        with open(sm.log[0], "w") as log:
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT, env=environment)
        # Generate using HAllA's own pairwise matrix and cluster output.
        with open(sm.log[0], "a") as log:
            subprocess.run(
                [
                    "hallagram",
                    "-i",
                    str(result),
                    "-o",
                    "hallagram.pdf",
                    "--x_dataset_label",
                    "Genus",
                    "--y_dataset_label",
                    "Laboratory and anthropometric markers",
                    "--cbar_label",
                    "Spearman rho",
                ],
                check=True,
                stdout=log,
                stderr=subprocess.STDOUT,
                env=environment,
            )
        if not list(result.glob("hallagram.*")):
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            figure, axis = plt.subplots(figsize=(9, 4))
            axis.text(0.5, 0.5, "No associated blocks meet the HAllA criterion", ha="center", va="center")
            axis.set_axis_off()
            figure.savefig(result / "hallagram.pdf", bbox_inches="tight")
            plt.close(figure)
        for filename in ("sig_clusters.txt", "all_associations.txt"):
            if not (result / filename).is_file():
                raise RuntimeError(f"HAllA did not produce {filename}")
        (result / "run.json").write_text(
            json.dumps(
                {
                    "halla_version": importlib.metadata.version("HAllA"),
                    "command": command,
                    "covariate_adjustment": False,
                    "note": "Block membership does not imply individual pairwise significance.",
                },
                indent=2,
            )
            + "\n"
        )
        for path in result.iterdir():
            path.rename(output / path.name)


if __name__ == "__main__":
    run_halla(snakemake)  # noqa: F821 -- supplied by Snakemake
