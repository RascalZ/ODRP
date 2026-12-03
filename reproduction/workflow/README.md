# Frozen workflow sources

These are the project-authored scripts behind the external benchmark, the native tests, the cell-state and covariate analyses, and the research modules illustrated in the article. The original directory layout is retained for inspection and reuse with the corresponding source data. The running website supplies its application shell, quality-control releases, indexed expression matrices and server-side data store.

For the GDSC2 analysis, the main entry point under `02_数据质控与准入/二维到PDO迁移试点` is `benchmark.py`. The two sensitivity steps are `ridge_features.py` and `ridge_paired_intervals.py`. These research scripts read GDSC2 release 8.5, the Cell Model Passports expression matrix, the named PDO expression matrices and the curated assignment tables from the original release layout. Study-level sources include GSE103990, GSE280749, GSE194249/HRA002013 and Tiriac et al. (doi:10.1158/2159-8290.CD-18-0349). Source repositories supply the original files and their access terms. The package provides the portable, directly runnable [table replay](../README.md) for use from a standard checkout.

`source-sha256.json` identifies each source file as frozen in the project. The manuscript and the complete implementation distinguish score calculation and retrospective ranking from clinical validation.
