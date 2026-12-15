# Release verification

v0.1.0 distributes the research model `DEV16_ISOLATION_V0_1`, Final16, with the `MEAN2` ensemble and `FIXED_C_STRONG_ONLY` lineage rule. [Application settings](../model/application.json) record SHA-256 digests of the original fit, configuration, marker reference and gene order. The source fit was exported without retraining. R00 and R11 are full logistic models, R04 is the PCA logistic model and R07 is the CatBoost model.

The release was checked against project-held native counts on Linux with Python 3.12.3 and the versions in [requirements.txt](../requirements.txt).

| Check | Cells | Result |
|---|---:|---|
| Development reference counts over 21,507 genes, compared with original Final16 inference | 18,065 | Identical logits. This checks the export on fitting inputs. Marker coverage is incomplete on this axis. |
| GSE282701, all 12 native libraries, compared with stored predictions | 137,357 | Maximum absolute logit difference below 2 × 10⁻¹⁵. All threshold decisions, vetoes and final calls agreed. |
| GSE65364, matched RNA and DNA, one patient | 26 | All calls agreed with saved predictions. Logits matched the original inference interface. |

These checks measure implementation agreement. They do not add new independent validation cohorts. The public example exercises five deliberately constructed cases. A regression test also checks missing scoring genes when a veto is present. This release explicitly keeps a missing score's final call unavailable, including when a nullable Boolean operation in the original wrapper could turn it into False. No scored row is changed.

Run `python -m unittest discover -s tests -v` from the repository root. The public tests verify inference, order invariance, invalid input, score and marker missingness, strict ties, cohort totals, calibration counts, external calls and pooled AUROCs. Full native-count replays require the separately sourced inputs. For a fresh checkout, use `sha256sum -c SHA256SUMS` before generating any new outputs.
