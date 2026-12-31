# Data guide

The tables are tab-separated. Gzip files can be read directly with pandas. Use `pd.read_csv(path, sep="\t", float_precision="round_trip")` for exact cutoff comparisons. Score tables are sorted by logit. They omit identifiers, barcodes, native expression matrices and original row order. They support pooled calculations. Patient-equal estimates are provided in the summary tables.

| File | Unit and intended use |
|---|---|
| [cohorts.tsv](cohorts.tsv) | One study per row. Across 22 pairs, 478,148 cells include 22,393 malignant references. The adjacent hepatic pool has 7,392 cells before qualification and 7,179 after. |
| [tumor_flows.tsv](tumor_flows.tsv) and [adjacent_flows.tsv](adjacent_flows.tsv) | Counts by evidence state for 240,765 tumour and 237,383 adjacent cells. A and C have hepatic support. Fingerprint exclusion is supported for A and uncertain for C. B and D lack hepatic support. |
| [reference_expression.tsv.gz](reference_expression.tsv.gz) | One row per scoring gene. For each development class, the number of cells with nonzero counts and the unweighted cell mean of log1p(counts per 10,000) over all 11,996 malignant or 6,069 adjacent reference cells. These descriptive means do not use model fitting weights. |
| [development_scores.tsv.gz](development_scores.tsv.gz) | Held-out window margins and calls for all 57,647 DEV16 evaluation cells. Each patient was scored only by the fit trained on the other 15 patients. |
| [development_calibration.tsv](development_calibration.tsv) | Sixteen leave-one-patient-out summaries across eight strata, with and without the lineage veto at the fixed zero cutoff. |
| [development_cv.tsv](development_cv.tsv) | Nested leave-one-dataset-out results for 25 configurations on DEV16 and four held-out studies. These 125 aggregate rows describe a separate experiment. |
| [GSE282701_scores.tsv.gz](GSE282701_scores.tsv.gz) | All 137,357 application cells scored by the frozen 16-fold ensemble. |
| [application.tsv](application.tsv) | Counts and rates for GSE282701 and GSE65364, with and without the lineage veto. Strata overlap. Empty strata have no rate. |
| [auc_pooled.tsv](auc_pooled.tsv) and [auc_patient_equal.tsv](auc_patient_equal.tsv) | GSE282701 pre-veto AUROCs against other-lineage tumour cells. Tasks c_all, c_hep and c_mixed use all, hepatocyte-like and mixed-lineage malignant references, respectively. |

## Frozen model tables

`supported_M` denotes a malignant reference. The Hep and Mixed flags identify two subsets. `KNOWN_OTHER` denotes other-lineage cells. `qualified_AC` marks qualified adjacent hepatic references independently of the evaluation group. Q_FP and Q_CONTEXT mark adjacent cells with fingerprint or clonal context support.

`window_logit` is the continuous raw margin. A native call requires a margin strictly above zero. The `plus_C` configuration also requires no lineage veto. `C_veto` is independent of the score and `positive` is the final decision. In the application summary, `n_applied_veto` counts veto flags when the rule is enabled. Compare the two positive counts to measure how many calls changed.

Rates in the frozen model tables are fractions. Patient-equal rates average patients with nonempty strata. Pooled rates divide total positives by the number of cells in the group. The configuration labels `native` and `plus_C` refer to the classifier rule. Adjacent quadrant C is a separate annotation.

## Nested cross-dataset comparison

Only [development_cv.tsv](development_cv.tsv) uses percentages for rates and AUROC. Each row identifies a source study or the overall DEV16 summary. The study-level experiment refits models without the held-out study.

- `github_cv` uses the original recipe calibrated within the training folds. `github_cut` applies the original published threshold to the same scores as a sensitivity check.
- `ref_window` uses the historical four-depth window training recipe. The other `ref_` rows are corresponding fixed controls. `d_` uses default parameters and a full-depth final classifier.
- `t_` denotes fold-specific tuning. The suffixes `core`, `window`, `equal`, `multi_win`, `multi_eq`, `reconcile`, `mean_disagree` and `vote7` follow the eight tuned strategies in the [model comparison](../README.md#model-development-and-selection). `selector` allows the inner folds to choose the strategy as well.
- `All`, `Hep`, `Mixed`, `FPR`, `AC` and lineage rates are patient means. The suffixes `_n`, `_N` and `_pooled` denote calls, denominators and pooled rates. `_plus` and `_minus` count gains and losses relative to `github_cv`.
- `worst` is the minimum of the three recall measures across the included studies. `excess` sums target violations in percentage points. Precision, specificity and F1 pool malignant and other-lineage tumour references. Adjacent calls are tabulated separately. Continuous-score metrics are blank for discrete voting or review rules.

## Source studies

Original measurements are available through GEO. Follow the original study terms and cite the source publications.

| Role | GEO | Study |
|---|---|---|
| Development | [GSE242889](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242889) | [Li et al.](https://doi.org/10.1097/HEP.0000000000000673) |
| Development | [GSE290298](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE290298) | [Lu et al.](https://doi.org/10.1186/s12967-025-07056-3) |
| Development | [GSE299340](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299340) | [Hou et al.](https://doi.org/10.1186/s12967-025-06869-6) |
| Development | [GSE326201](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE326201) | [Neo et al.](https://doi.org/10.1038/s41467-026-75027-3) |
| External application | [GSE282701](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282701) | [Liu et al.](https://doi.org/10.3892/mco.2025.2871) |
| Paired RNA and DNA | [GSE65364](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65364) | [Hou et al.](https://doi.org/10.1038/cr.2016.23) |
| Liver reference | [GSE115469](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE115469) | [MacParland et al.](https://doi.org/10.1038/s41467-018-06318-7) |
| Liver reference | [GSE256398](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256398) | [Sugimoto et al.](https://doi.org/10.1038/s41586-025-08677-w) |
