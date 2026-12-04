# Organoid Drug Response Portal reproducibility files

The [Organoid Drug Response Portal](https://odrp.oncobio.site) links published organoid screens to expression measurements. This directory accompanies data release `odrp-P2-20261203-r2`. The [site/public directory](../site/public) contains the previously released public edition and its source-access catalogue.

## Reproduce the main comparison

From this directory, run `python reproduce.py`. It reconstructs the three rows of Table S3b from all 198 protocol-by-feature-count estimates, checks the published medians and replicated-gain counts, and reports donor ranges and interval widths by study. A group receives equal weight in the across-protocol medians. A replicated gain requires the lower paired interval to exceed zero in two distinct studies of the same compound.

To recalculate all 198 protocol estimates and their 2,000 donor-cluster bootstrap intervals directly from per-line outcomes and predictions, extract S3d.csv from the article’s supplementary data, then run `python reproduce.py --predictions PATH/TO/S3d.csv`. The primary tables can be checked with Python, pandas and NumPy. The line-level replay also imports scikit-learn, SciPy and threadpoolctl. The original benchmark used Python 3.11.8, NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3 and scikit-learn 1.8.0.

## Analysis implementations

- `model_fitting.py` includes fold-local feature selection, standardisation, penalty selection for Ridge and elastic net, Rank50 derivation and donor-paired testing. The regression inputs are training samples by common genes, with within-sample percentile ranks, a sensitivity-oriented response vector and the source-patient grouping key. Rank50 uses a gene-by-line expression data frame.
- `native_association.py` computes the within-protocol donor-level Spearman tests with exhaustive or sampled permutations in small groups and feature-family BH adjustment.
- `cell_scores.py` implements the two rank-based single-cell scores and stratified state contrasts. `hallmark_adjustment.py` computes raw and covariate-adjusted effects on common barcodes. `signature_scorer.py` contains the online scorer's arm-level mapping/detection rules, normalisation and donor-level summary statistics.
- `data/` contains aggregate electronic Tables S3a–c and S3e–f, plus the eight-drug arm register. S3a contains the six method-by-training-lineage combinations. S3e records penalties, S3f across-protocol intervals. `source_files.json` records SHA-256 provenance for extracted implementations. The functions are taken from the scripts used for the frozen analysis, with portable imports in place of local data loaders.

The trained models, donor-level expression matrices and original third-party screening files are obtained through their respective source releases. The source projects retain their own access and redistribution terms. Study identifiers, protocols and versioned input descriptions are documented in the article and the atlas. No original patient sequencing reads are required for the table replay.

The [original workflow sources](workflow/README.md) include the full multi-drug training, feature sensitivity and paired-interval drivers and the project-authored research-view implementations.
