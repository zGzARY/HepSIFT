# HepSIFT

[Run the frozen window model](#run-the-example) · [Cross-dataset validation](#cross-dataset-validation)

HepSIFT identifies candidate malignant cells in human hepatocellular carcinoma (HCC) and adjacent liver samples using single-cell RNA counts and a lineage rule.

## What's new

The new architecture combines **chromosome windows** with a **stacked ensemble**. Across four held-out HCC studies, it raised patient-mean overall recall from **87.22% to 95.51%** and reduced the number of missed malignant references by **64.8%**. It achieved the highest overall, hepatocyte-like (Hep) and mixed-lineage (Mixed) recall and F1 among the architectures evaluated in nested cross-validation.

> **Release candidate.** This branch runs the frozen 16-fold window ensemble evaluated on [external data](#external-evaluation-of-the-earlier-frozen-window-model). The [nested comparison](data/development_cv.tsv) below evaluates the architecture with separately tuned parameters in each fold. Those four settings do not define a single deployable model.

### Performance improvements

#### [LOPO · Leave one patient out](data/development_calibration.tsv)

| Metric | [v0.1.0](https://github.com/zGzARY/HepSIFT/blob/v0.1.0/data/development_calibration.tsv) | Frozen window | Change |
| --- | ---: | ---: | ---: |
| Overall recall | 93.70% | **97.31%** | +3.61 pp |
| Hep recall | 93.29% | **96.64%** | +3.35 pp |
| Mixed recall | 94.67% | **97.09%** | +2.42 pp |
| Other-lineage false-positive rate | 1.799% | **1.549%** | −0.250 pp |
| False positives | 734 | **588** | −19.9% |
| False negatives | 433 | **258** | −40.4% |
| Positive calls in qualified adjacent references | 14 | 14 | 0% |
| Precision | 94.03% | **95.23%** | +1.20 pp |
| Specificity | 98.15% | **98.51%** | +0.37 pp |
| F1 score | 95.20% | **96.52%** | +1.33 pp |
| AUROC (pooled) | 0.9900 | **0.9957** | +0.0058 |
| Lowest recall across cohorts and groups | 91.60% | **93.46%** | +1.86 pp |

#### [Nested LODO · Leave one dataset out](data/development_cv.tsv)

We compared the window model with the [v0.1.0 recipe](https://github.com/zGzARY/HepSIFT/tree/v0.1.0) at full sequencing depth. The released Final16 weights had seen all 16 development patients. For this comparison, we used the original experts fitted without each held-out study and calibrated the original decision threshold within each training fold.

| Metric | v0.1.0 recipe | Window + Optuna | Change |
| --- | ---: | ---: | ---: |
| Overall recall | 87.22% | **95.51%** | +8.29 pp |
| Hep recall | 86.12% | **95.12%** | +9.00 pp |
| Mixed recall | 88.89% | **96.08%** | +7.18 pp |
| Other-lineage false-positive rate | 1.621% | **1.303%** | −0.317 pp |
| False positives | 597 | **483** | −19.1% |
| False negatives | 1,056 | **372** | −64.8% |
| Positive calls in qualified adjacent references | 33 | **14** | −57.6% |
| Precision | 94.83% | **96.01%** | +1.19 pp |
| Specificity | 98.49% | **98.78%** | +0.29 pp |
| F1 score | 92.98% | **96.45%** | +3.48 pp |
| AUROC (patient mean) | 0.9719 | **0.9936** | +0.0217 |
| Lowest recall across cohorts and groups | 69.46% | **92.01%** | +22.55 pp |

Recall and false-positive rates (FPR) give each patient with eligible cells equal weight. Precision, specificity and F1 pool tumour reference cells. AUROC uses continuous scores before the lineage veto. Changes use unrounded values. The unit pp denotes percentage points.

Because the true malignancy status of adjacent hepatic reference cells is uncertain, we report positive calls in this group as a separate metric.

## Model architecture

```mermaid
flowchart TD
    A["Raw single-cell RNA counts"] --> B["Expression experts and depth · 37 features"]
    A --> C["Expression contrasts · 28 features"]
    A --> D["Chromosome windows · 93 features"]
    B --> E["158 features per cell"]
    C --> E
    D --> E
    E --> F["Logistic regression"]
    E --> G["CatBoost"]
    F --> H["Weighted logit and threshold"]
    G --> H
    A --> I["Lineage markers and veto"]
    H --> J["Final call"]
    I --> J
```

### 1. Expression experts and sequencing depth

The original ensemble uses two logistic regressions on the full expression matrix, a third on 64 principal components and a CatBoost classifier. The window model combines their predictions with auxiliary expression and contrast scores, measures of agreement and interactions with sequencing depth. Together these provide **37 features**.

### 2. Expression signatures

Seven pairwise comparisons distinguish Hep and Mixed malignant references from adjacent hepatic references and other tumour lineages. The model uses expression abundance and gene detection counts to derive **28 features**. Each training fold selects its own gene panels.

### 3. Chromosome windows

After excluding lineage-veto markers, we ordered **18,764 genes** across **22 autosomes** by genomic position using hg38 and GENCODE v44. We grouped them into **93 contiguous windows** of about 200 genes each.

For a cell with $D$ detected genes among $N$ mapped genes, window $j$ contains $n_j$ genes, of which $d_j$ are detected. The expected count $E_j$ and standardized deviation $Z_j$ are

$$
E_j = D\frac{n_j}{N}
\qquad
Z_j = \operatorname{clip}\left(\frac{d_j-E_j}{\sqrt{E_j+1}},-6,6\right).
$$

These features describe regional variation in RNA detection after accounting for the cell's overall detection rate. They do not directly measure DNA copy number.

### 4. Stacked classification

Logistic regression and CatBoost each score the same **158 features**. We combine their raw scores using

$$
S(x) = \alpha S_{\mathrm{LR}}(x) + (1-\alpha)S_{\mathrm{CatBoost}}(x).
$$

In the nested experiment, a positive call requires $S(x)>\tau$ and no lineage veto. Optuna selects the fusion weight $\alpha$ and threshold $\tau$ using only the training patients in each outer fold.

**In this checkout**, each of 16 frozen fits uses $\alpha=0.5$. We average their raw margins, apply a strict cutoff of zero and then apply the same lineage veto.

## Model development and selection

Only the tuned window and multitask window models met all recall and lineage-specific FPR targets across DEV16. The window model achieved the highest minimum recall across studies and reference groups. The multitask window model made fewer false-positive calls.

<details>
<summary>Compare the ten configurations and see why we selected the window model</summary>

| Architecture | All ↑ | Hep ↑ | Mixed ↑ | FPR ↓ | Adjacent calls ↓ | F1 ↑ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original recipe | 87.22 | 86.12 | 88.89 | 1.621 | 33 | 92.98 |
| Original + Optuna | 94.78 | 94.39 | 95.51 | 2.785 | 70 | 94.54 |
| Historical window recipe | 93.85 | 92.44 | 93.93 | 1.188 | 12 | 94.94 |
| **Window + Optuna** | **95.51** | **95.12** | **96.08** | 1.303 | 14 | **96.45** |
| Three equal-weight experts | 94.07 | 93.59 | 94.98 | 1.089 | **11** | 96.26 |
| Multitask + window | 95.18 | 95.09 | 95.69 | 1.015 | 15 | 96.39 |
| Multitask + equal-weight experts | 94.32 | 92.60 | 95.23 | **0.911** | 14 | 96.24 |
| Multitask bidirectional review | 94.78 | 93.14 | 95.62 | 1.008 | 14 | 96.33 |
| Hep-specific bidirectional review | 95.15 | 92.99 | 96.04 | 0.990 | 16 | 96.44 |
| Seven-group Hep voting | 95.13 | 92.97 | 96.03 | 0.990 | 15 | 96.43 |

Rates are percentages. The adjacent column counts positive calls among 6,069 qualified adjacent hepatic references. Eight strategies underwent fold-specific Optuna tuning. The original recipe and the historical window recipe served as controls.

### Three equal-weight experts

Three experts trained to distinguish adjacent references reduced adjacent calls to 11. All three recall measures fell below 95%, with Hep recall at 93.59%.

### Multitask learning

Multitask learning with equal-weight experts yielded the lowest FPR (0.911%). The multitask window model came closest to the window model in overall performance. It made 93 fewer false-positive calls, detected 102 fewer malignant references and called one more adjacent reference positive.

### Bidirectional review and seven-group voting

Seven groups of Hep-specific models voted on uncertain cells. Their earlier advantage in leave-one-patient-out (LOPO) evaluation did not carry over to held-out studies.

| Metric | Earlier LOPO | Nested LODO + Optuna |
|---|---:|---:|
| Overall recall | 97.39% | 95.13% |
| Hep recall | 97.82% | 92.97% |
| Mixed recall | 97.43% | 96.03% |
| Adjacent positive calls | 6 | 15 |

Hep recall differed by 4.85 percentage points. Training and tuning settings also differed between these experiments.

### Automatic architecture selection

When the inner search selected both architecture and hyperparameters, it chose a different architecture for each held-out study.

| Held-out study | Architecture selected in the inner folds |
|---|---|
| GSE242889 | Hep-specific bidirectional review |
| GSE290298 | Original recipe with a tuned threshold |
| GSE299340 | Window model |
| GSE326201 | Seven-group voting |

| Metric | Automatic selection | Fixed window architecture |
|---|---:|---:|
| Overall recall | 94.83% | **95.51%** |
| Hep recall | 94.07% | **95.12%** |
| Mixed recall | 95.89% | **96.08%** |
| FPR | 1.965% | **1.303%** |
| Adjacent positive calls | 52 | **14** |
| F1 | 95.40% | **96.45%** |

With four development studies, fixing the window architecture and tuning its fusion weight and threshold gave more consistent results.

</details>

## Cross-dataset validation

### Nested leave-one-dataset-out evaluation

DEV16 includes 16 patients from four HCC studies, with 11,996 malignant references, 39,582 other-lineage tumour cells and 6,069 qualified adjacent hepatic references. Twelve patients contributed to each recall measure and all 16 to the other-lineage FPR.

```mermaid
flowchart TD
    A["DEV16 · four studies"] --> B["Hold out one entire study"]
    A --> C["Train on the other three studies"]
    C --> D["Three inner folds grouped by patient"]
    D --> E["Fit experts and build features within each split"]
    E --> F["Tune with Optuna"]
    F --> G["Lock settings and fit on the training studies"]
    G --> H["Score the held-out study"]
    B --> H
    H --> I["Combine predictions across four outer folds"]
```

Each outer fold held out one entire study. The other three studies supplied the patients for three-fold grouped cross-validation. The held-out study contributed no data to expert fitting, feature selection, reference construction, model tuning or threshold calibration.

We ran **640 Optuna trials** across eight strategies, four outer folds and 20 trials per strategy per fold. The search varied decision and fusion parameters using models fitted within the training folds. **No external validation data were used for tuning.**

The targets were at least 95% recall for each of All, Hep and Mixed and at most 5% FPR overall and for each immune, endothelial and stromal lineage. No inner fold search met all targets. We ranked configurations by the following criteria in order.

1. Minimize the sum of percentage-point shortfalls across the targets.
2. Maximize the lowest recall across studies and reference groups.
3. Minimize the sum of the other-lineage FPR and the adjacent positive rate.
4. Maximize overall recall.

### Generalization across studies

| Held-out study | Original recall | Window recall | Change |
| --- | ---: | ---: | ---: |
| GSE242889 | 71.60% | **97.59%** | +25.99 pp |
| GSE290298 | 95.78% | **98.18%** | +2.40 pp |
| GSE299340 | 92.93% | **94.09%** | +1.16 pp |
| GSE326201 | 81.46% | **93.33%** | +11.87 pp |

The window architecture improved **all three recall measures in all four studies**. The minimum of the 12 study-by-group recall values rose from **69.46% to 92.01%**.

### Lineage-specific false-positive rates

| Lineage | Original recipe | Window + Optuna |
| --- | ---: | ---: |
| Immune | 1.377% | **1.181%** |
| Endothelial | 1.266% | **0.011%** |
| Stromal | 5.102% | **3.919%** |

GSE290298 accounted for **470 of 483 false positives**. The patient-mean stromal FPR in that study remained 15.68%. The window model met every target in the combined evaluation and in one of the four studies individually.

## External evaluation of the earlier frozen window model

We froze the earlier window ensemble's weights, fusion rule and decision threshold before external evaluation. This experiment preceded the nested Optuna search.

### GSE282701

The released v0.1.0 and the frozen ensemble scored the same 137,357 cells from 12 libraries and six patients at full sequencing depth in [GSE282701](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282701). Five patients contributed to recall and six to FPR.

| Metric | Released v0.1.0 | Earlier frozen window |
| --- | ---: | ---: |
| Overall recall | 98.38% | **99.68%** |
| Hep recall | 97.41% | **99.49%** |
| Mixed recall | 99.00% | **99.80%** |
| Other-lineage FPR | 0.45% | **0.17%** |
| F1 score | 98.24% | **99.70%** |
| Missed malignant references (10,397 cells) | 233 | **47** |
| Other-lineage false positives (24,255 cells) | 132 | **16** |
| Positive calls in qualified adjacent references (1,110 cells) | **1** | 5 |
| Positive calls in all adjacent samples (62,132 cells) | 393 | **21** |

The frozen ensemble detected **186 additional malignant references** on balance. Missed references fell by **79.8%** and false positives by **87.9%**. Positive calls fell from 393 to 21 across all adjacent cells and rose from 1 to 5 in the [qualified adjacent group](data/README.md).

### GSE306436

In a single-nucleus RNA sequencing stress test using paired tumour and adjacent liver samples from two patients with fibrolamellar carcinoma ([GSE306436](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306436)), patient-mean recall against the authors' tumour annotations fell from **89.47% to 76.50%**. The HCC recall gains did not extend to this setting.

## Limitations and release status

We used DEV16 repeatedly during model development. Nested validation reduces selection bias within this search, but the architecture choice still reflects earlier work on these studies. We tuned each outer fold separately, and performance varied by study.

A unified Optuna-tuned configuration still requires freezing and validation in a previously untouched HCC cohort. The [v0.1.0 release](https://github.com/zGzARY/HepSIFT/tree/v0.1.0) remains available separately.

---

## Frozen window inference

This branch includes the frozen window weights, Python inference code, a synthetic example, [derived data and source accessions](data/README.md), and tests. The model is a research candidate (`NOT_PROMOTED`). Its scores do not establish malignancy or provide calibrated clinical probabilities.

![Native counts feed an expression score and a separate lineage rule. A positive call requires a logit above the cutoff and no veto.](docs/workflow.png)

### Run the example

Use Python 3.13 on Linux. Inference runs on CPU. The weights are included in the checkout.

```bash
git clone --single-branch --branch docs/window-update https://github.com/zGzARY/HepSIFT.git
cd HepSIFT
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python hepsift.py --counts example/counts.npz --genes example/genes.txt --output predictions.tsv
python -m unittest discover -s tests -v
```

The five synthetic rows should yield **True, False, False, True, NA**. Row 2 (zero-based) clears the score cutoff but has a single strong immune programme. Row 3 also has strong hepatocyte support, so the rule retains it. Row 4 has zero counts. See [expected output](example/expected.tsv). The example uses simulated counts from aggregate profiles with deliberate marker edits to exercise the code.

### Score your own cells

Supply a cells-by-genes matrix of raw, finite, nonnegative integer counts and one unique, unversioned Ensembl gene ID per column. The CLI reads a SciPy sparse NPZ and a matching headerless text file. The Python function also accepts a dense NumPy array.

```python
from hepsift import predict

# counts and measured_ensembl_ids must describe the same library and column order.
result = predict(counts, measured_ensembl_ids)
```

- Pass all genuinely measured genes, including measured zeros. Process libraries with different measured gene sets separately. Never zero-fill unmeasured genes or use a highly variable gene subset.
- The scorer matches IDs to [21,507 required genes](model/genes.txt). Missing any required gene makes scores and calls unavailable for that library. A cell with zero total across those genes also receives `NA`.
- The rule checks [329 markers](model/markers.json), including 16 outside the scoring set. [The example gene list](example/genes.txt) is the full union. Incomplete marker coverage disables the veto and sets `rule_eligible=False`. Always inspect this flag alongside the call.
- Rows retain input order. `logit` is the continuous classifier output, `score` its logistic transform, `above_cut` the strict comparison and `positive` the final call. `veto` records the rule independently of score availability.

### Frozen decision rule

Each of the 16 fits used 15 development patients. Expression experts use log1p counts per 10,000 over the required genes. The window and signature features use native counts. Each fit gives equal weight to the logistic regression and CatBoost margins. The reported `logit` is the mean of these 16 combined margins.

A positive call requires a finite mean margin **strictly greater than zero** and no veto. With complete marker coverage and positive native counts, a programme is strong when at least two panel genes and three reference genes are detected. A sole strong immune, endothelial or stromal programme vetoes a call. A second strong programme blocks the veto. Erythroid/other has no panel genes and cannot meet the strong criterion.

### Verification

In [leave-one-patient-out evaluation](data/development_calibration.tsv), each DEV16 cell was scored by the fit that excluded its patient. The frozen recipe achieved 97.31% overall recall, 96.64% Hep recall and 97.09% Mixed recall. Other-lineage FPR was 1.55%, with 14 positive calls among 6,069 qualified adjacent references. These estimates use a different split from the nested study-level comparison above.

The [verification notes](docs/verification.md) describe replay against the frozen implementation. The model loads numeric arrays and native CatBoost bytes without Python pickle. This branch provides inference and derived tables. It omits the raw sequencing pipeline, training code, individual identifiers and third-party classifiers.

## Citation and licensing

Cite **HepSIFT contributors (2026). HepSIFT, frozen chromosome-window ensemble.** [Model configuration](model/application.json). Credit the relevant [original studies](data/README.md) when using their data.

Code and documentation use [MIT](LICENSE). Original model and data assets use [CC BY 4.0](LICENSE-DATA.md). The workflow illustration is original. Its input-to-annotation layout was informed by [Domínguez Conde et al., Science (2022), Fig. 1](https://pubmed.ncbi.nlm.nih.gov/35549406/).
