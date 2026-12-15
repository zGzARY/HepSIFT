# HepSIFT

HepSIFT scores individual cells in human hepatocellular carcinoma (HCC) and adjacent liver samples. It combines an expression classifier with a lineage rule to identify cells resembling the study's malignant references.

**v0.1.0** includes the fitted Final16 ensemble, Python inference code, a synthetic example, [derived data and source accessions](data/README.md), and tests. The model is a research candidate (`NOT_PROMOTED`). Its scores do not establish malignancy or provide calibrated clinical probabilities.

![Native counts feed an expression score and a separate lineage rule. A positive call requires a logit above the cutoff and no veto.](docs/workflow.png)

## Run the example

Use Python 3.12 on Linux. Inference runs on CPU. The weights are included in the checkout.

```bash
git clone --branch v0.1.0 https://github.com/zGzARY/HepSIFT.git
cd HepSIFT
sha256sum -c SHA256SUMS
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python hepsift.py --counts example/counts.npz --genes example/genes.txt --output predictions.tsv
python -m unittest discover -s tests -v
```

The five synthetic rows should yield **True, False, False, True, NA**. Row 2 (zero-based) clears the score cutoff but has a single strong immune programme. Row 3 also has strong hepatocyte support, so the rule retains it. Row 4 has zero counts. See [expected output](example/expected.tsv). The example uses simulated counts from aggregate profiles with deliberate marker edits to exercise the code.

## Score your own cells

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

## How the call is made

For each cell, scale counts across the scoring genes to 10,000 and apply the natural logarithm of one plus the scaled count. Two logistic models use the full feature space and a third uses 64 principal components. Average their sigmoid outputs, then give this mean and the CatBoost sigmoid output equal weight. Clip the result to [10⁻⁷, 1 − 10⁻⁷] before taking the logit.

A positive call requires a finite logit **strictly greater than 0.5288629687008226** and no veto. With complete marker coverage and positive native counts, a programme is strong when at least two panel genes and three reference genes are detected. A sole strong immune, endothelial or stromal programme vetoes a call. A second strong programme blocks the veto. Erythroid/other has no panel genes and cannot meet the strong criterion.

## Evidence and limitations

Four studies contributed 16 development pairs with 11,996 malignant and 6,069 qualified adjacent hepatic references. The application cutoff was selected on held-out patient predictions from this development set. The joint 95% recall target across all three malignant strata **was not met**. Adjacent hepatic comparators are operational references. RNA-derived evidence also contributes to the malignant labels.

GSE282701 informed earlier rule checks and was excluded from this fit and cutoff selection. Of 10,397 malignant references in this cohort, 10,164 were called positive (97.76% pooled, 98.38% mean across five patients with malignant references). Among 24,255 other-lineage tumour cells, 132 were positive. These counts describe the study references. Transfer to new cohorts requires independent evaluation.

The public model stores numeric arrays and a native CatBoost file. No Python pickle or original training checkout is needed. [Verification notes](docs/verification.md) describe the export and replay. This version supports inference and checks of the accompanying tables. It omits the raw sequencing pipeline, refitting code, individual identifiers, third-party classifiers and the separate compound analysis.

## Citation and licensing

Cite **HepSIFT contributors (2026). HepSIFT, version 0.1.0.** [Versioned repository](https://github.com/zGzARY/HepSIFT/tree/v0.1.0). Credit the relevant [original studies](data/README.md) when using their data.

Code and documentation use [MIT](LICENSE). Original model and data assets use [CC BY 4.0](LICENSE-DATA.md). The workflow illustration is original. Its input-to-annotation layout was informed by [Domínguez Conde et al., Science (2022), Fig. 1](https://pubmed.ncbi.nlm.nih.gov/35549406/).
