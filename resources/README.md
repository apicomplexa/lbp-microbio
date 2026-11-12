# resources/

Reference data the workflow reads but does not produce: reference databases,
genomes, annotation files, external metadata. Everything here except this
README is git-ignored.

Document every file you put here (source URL, version, date, checksum) in the
table below — or better, download it with a rule so the workflow can rebuild it.

| File | Source / version | Obtained |
|---|---|---|
| `SILVA_SSU_r138.2_v2.RData` | DECIPHER IdTaxa training set, SILVA SSU r138.2 ([decipher.codes/Downloads](https://decipher.codes/Downloads.html), Google Drive). Downloaded by rule `DownloadSilva`; SHA-256 in `config/config.yaml` | automatically |
| `ko00001.keg` | KEGG Orthology (BRITE ko00001) hierarchy, htext ([kegg.jp](https://www.kegg.jp/kegg-bin/get_htext?ko00001)). Downloaded by rule `DownloadKeggHierarchy` when missing; no checksum (KEGG rebuilds it daily), the version is its `#Last updated` line. Parsed by rule `KeggHierarchy` into `ko_meta.tsv`, `kegg_meta.tsv`, `keg2ko.tsv` | automatically |
