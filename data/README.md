# Data guide

The tables are tab-separated. Gzip files can be read directly with pandas. Use `pd.read_csv(path, sep="\t", float_precision="round_trip")` for exact cutoff comparisons. Score tables are sorted by logit. They omit identifiers, barcodes, native expression matrices and original row order. They support pooled calculations. Patient-equal estimates are provided in the summary tables.

| File | Unit and intended use |
|---|---|
| [cohorts.tsv](cohorts.tsv) | One study per row. Across 22 pairs, 478,148 cells include 22,393 malignant references. The adjacent hepatic pool has 7,392 cells before qualification and 7,179 after. |
| [tumor_flows.tsv](tumor_flows.tsv) and [adjacent_flows.tsv](adjacent_flows.tsv) | Counts by evidence state for 240,765 tumour and 237,383 adjacent cells. A and C have hepatic support. Fingerprint exclusion is supported for A and uncertain for C. B and D lack hepatic support. |
| [reference_expression.tsv.gz](reference_expression.tsv.gz) | One row per scoring gene. For each development class, the number of cells with nonzero counts and the unweighted cell mean of log1p(counts per 10,000) over all 11,996 malignant or 6,069 adjacent reference cells. These descriptive means do not use model fitting weights. |
| [development_cv.tsv](development_cv.tsv) | Core classifier against qualified adjacent hepatic references. LOPO holds out a patient, SOURCE holds out a study. AUROC uses 12 patients with both classes. Detection uses fold-specific core thresholds. |
| [development_scores.tsv.gz](development_scores.tsv.gz) and [development_calibration.tsv](development_calibration.tsv) | Leave-one-patient-out logits for all 51,578 eligible tumour cells and 21 calibration summaries. The same predictions were used for cutoff selection and assessment. Of these cells, 14,701 lacked complete marker coverage. |
| [GSE282701_scores.tsv.gz](GSE282701_scores.tsv.gz) | All 137,357 application cells. The final call is the strict threshold result with lineage vetoes removed. |
| [application.tsv](application.tsv) | Counts and rates before and after lineage exclusion for GSE282701 and GSE65364. Strata overlap. Empty strata have no rate. |
| [auc_pooled.tsv](auc_pooled.tsv) and [auc_patient_equal.tsv](auc_patient_equal.tsv) | GSE282701 pre-veto logit AUROCs against other-lineage tumour cells. Tasks c_all, c_hep and c_mixed use all, hepatocyte-like and mixed-lineage malignant references, respectively. |

**Field definitions.** M denotes a malignant reference. BG denotes the qualified adjacent hepatic background. KNOWN_OTHER denotes other-lineage cells. The flags `hep_supported_M` and `mixed_supported_M` identify subsets of `supported_M`. Q_FP and Q_CONTEXT denote adjacent cells with fingerprint or clonal context support. These populations have uncertain malignant status. `qualified_AC` marks qualified adjacent hepatic references independently of the evaluation group.

**Operating points.** MEAN2 is the internal name for the HepSIFT score. Native means threshold alone. In the classifier tables, C denotes the lineage rule, separate from adjacent quadrant C. The development configurations compare the ungated cutoff, the application cutoff without the rule, and the application cutoff with the rule. `C_veto` records whether the lineage rule excludes the cell, regardless of the logit. In the summary, `n_applied_veto` counts veto flags when the rule is enabled. Calculate lost positives by subtracting the two positive counts. Patient-equal rates average nonempty patient strata. Pooled rates divide total positives by total cells in the stratum.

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
