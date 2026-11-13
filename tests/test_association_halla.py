"""Exercise HAllA wrapper with associated blocks and an empty block result."""

import csv
import importlib.util
import random
import tempfile
from pathlib import Path
from types import SimpleNamespace


def test_halla():
    spec = importlib.util.spec_from_file_location("association_halla", "workflow/scripts/association_halla.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    rng = random.Random(194)
    with tempfile.TemporaryDirectory(prefix="test-halla-") as temporary:
        root = Path(temporary)
        samples = [f"s{i}" for i in range(40)]
        signal = [rng.gauss(0, 1) for _ in samples]
        x_path = root / "x.tsv"
        y_path = root / "y.tsv"
        for path, names in ((x_path, ["g1", "g2", "g3"]), (y_path, ["m1", "m2", "m3"])):
            with path.open("w") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["feature", *samples])
                for name in names:
                    values = (
                        [v + rng.gauss(0, 0.15) for v in signal]
                        if name.endswith("1")
                        else [rng.gauss(0, 1) for _ in samples]
                    )
                    writer.writerow([name, *values])
        for name, alpha in (("associated", 0.05), ("empty", 1e-100)):
            output = root / name
            sm = SimpleNamespace(
                input=SimpleNamespace(genera=x_path, markers=y_path),
                output=SimpleNamespace(results=output),
                params=SimpleNamespace(metric="spearman", alpha=alpha, fnr_threshold=0.2, seed=194),
                threads=1,
                log=[root / f"{name}.log"],
            )
            try:
                module.run_halla(sm)
            except Exception:
                print(Path(sm.log[0]).read_text())
                raise
            assert (output / "hallagram.pdf").stat().st_size > 1000
            assert (output / "all_associations.txt").is_file()
            with (output / "sig_clusters.txt").open() as handle:
                blocks = list(csv.DictReader(handle, delimiter="\t"))
            assert bool(blocks) == (name == "associated")
    print("HAllA associated-block and empty-result tests passed.")


if __name__ == "__main__":
    test_halla()
