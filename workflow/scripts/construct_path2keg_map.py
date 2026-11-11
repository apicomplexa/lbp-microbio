import re

KEG_RE = re.compile(
    r"""
    ^(?P<level>[ABCD])\s*                 # Hierarchy level
    (?P<id>K?\d{5})\s+                    # 09101 / 00010 / K00844
    (?:(?P<gene>[^;\[\]]+?);\s*)?         # Gene symb before ';' (only for D)
    (?P<name>.*?)                         # name
    (?:\s*\[PATH:(?P<path>[^\]]+)\])?     # [PATH:ko00010] (for C)
    (?:\s*\[EC:(?P<ec>[^\]]+)\])?         # [EC:2.7.1.1] (for D)
    \s*$
""",
    re.VERBOSE,
)

KO_HEADER = ["KO ID", "KO name", "Gene symbol", "EC ID"]
PATHWAY_HEADER = [
    "Pathway ID",
    "Pathway name",
    "Pathway ID2",
    "Category ID",
    "Category name",
    "Subcategory ID",
    "Subcategory name",
]
MAP_HEADER = ["KO ID", "Pathway ID"]


def write_tsv(path: str, header: list[str], rows) -> None:
    with open(path, "w") as f:
        f.write("\t".join(header) + "\n")
        for row in rows:
            f.write("\t".join(row) + "\n")


def construct(keg_file_path: str, ko_file_path: str, pathway_file_path: str, map_file_path: str):
    """Split the KEGG Orthology hierarchy (ko00001.keg) into three TSV files.

    - ko_file_path: one row per KO (ID, name, gene symbol, EC numbers)
    - pathway_file_path: one row per pathway (ID, name, ko-prefixed ID, category and subcategory)
    - map_file_path: one row per (KO, pathway) pair, since a KO may belong to several pathways

    KOs listed under C-level entries without a [PATH:...] tag (e.g. BRITE hierarchies, "Global maps only")
    are skipped. Dicts are used as ordered sets to drop duplicates.
    """
    kos: dict[str, list[str]] = {}
    pathways: dict[str, list[str]] = {}
    pairs: dict[tuple[str, str], None] = {}

    category_id = category_name = subcategory_id = subcategory_name = ""
    pathway_id = None

    with open(keg_file_path) as keg:
        for line in keg:
            m = KEG_RE.match(line)
            if m is None:  # '+D', '#', '!' and bare 'B' lines
                continue
            level, id_, name = m["level"], m["id"], m["name"].strip()
            if level != "D" and m["gene"]:  # ';' is only a gene separator on D lines
                name = f"{m['gene']}; {name}"

            match level:
                case "A":
                    category_id, category_name = id_, name
                    subcategory_id = subcategory_name = ""
                    pathway_id = None
                case "B":
                    subcategory_id, subcategory_name = id_, name
                    pathway_id = None
                case "C":
                    # C entries without [PATH:...] are not KEGG pathways
                    if m["path"]:
                        pathway_id = id_
                        pathways.setdefault(
                            id_,
                            [id_, name, m["path"], category_id, category_name, subcategory_id, subcategory_name],
                        )
                    else:
                        pathway_id = None
                case "D":
                    if pathway_id is None:
                        continue
                    kos.setdefault(id_, [id_, name, (m["gene"] or "").strip(), m["ec"] or ""])
                    pairs[(id_, pathway_id)] = None

    write_tsv(ko_file_path, KO_HEADER, kos.values())
    write_tsv(pathway_file_path, PATHWAY_HEADER, pathways.values())
    write_tsv(map_file_path, MAP_HEADER, pairs)


if __name__ == "__main__":
    if "snakemake" in globals():
        construct(snakemake.input[0], *snakemake.output)
    else:
        import sys

        construct(*sys.argv[1:5])
