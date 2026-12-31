# Frozen window verification

This branch packages the full-depth decision rule from the frozen `view_position/sqrt_pooled` experiment. Each of 16 fits used 15 DEV16 patients. No model was retrained during export. The [configuration](../model/application.json) specifies a 50:50 mixture of the linear and CatBoost margins within each fit, followed by an arithmetic mean over fits, a strict zero cutoff and the original lineage veto.

## Portable inference

[weights.npz](../model/weights.npz) contains the numeric parameters, gene indices, window assignment, expression panels and reference projections. Each valid reference profile summarizes a group of at least eight training cells. Repeated profiles are stored once. Every fit selects its own reference columns. The export excludes patient names, original cell keys and training records.

[trees.npz](../model/trees.npz) holds 64 native CatBoost models as byte arrays. Each fit has one expression tree model, two contrast models and a final stack classifier. Arrays load with pickle disabled. The code requires no access to the training repository.

## Replay on native counts

The exported Python implementation was evaluated on Linux with Python 3.13.9 and the versions in [requirements.txt](../requirements.txt). The table compares continuous margins and decisions against the frozen research implementation.

| Evaluation | Cells | Largest absolute margin difference | Changed calls |
|---|---:|---:|---:|
| DEV16, one held-out fit per patient | 57,647 | 0 | 0 |
| GSE282701, 12 libraries | 137,357 | 3.56 × 10⁻¹⁵ or less | 0 |
| GSE65364, matched RNA and DNA | 26 | 0 | 0 |
| GSE306436, single-nucleus stress test | 4,242 | 0 | 0 |

The three external replays also reproduced every lineage veto. The DEV16 comparison uses archived marker eligibility and veto flags for the held-out patients. These checks assess implementation agreement. The [nested evaluation](../data/development_cv.tsv) separately assesses cross-study generalization with a different fit in each outer fold.

## Public checks

Run `python -m unittest discover -s tests -v` from the repository root. Tests cover the frozen ensemble, sparse and dense inputs, row and gene order, missing genes and markers, strict ties, zero counts, cohort totals, nested summary counts, application calls and pooled AUROCs.

The [synthetic example](../example/expected.tsv) matches the frozen Linux implementation exactly. On macOS with Python 3.12.4, NumPy 1.26.4, SciPy 1.15.2, pandas 2.2.3 and CatBoost 1.2.10, the largest example margin difference was below 5 × 10⁻⁹. All calls agreed. The example test allows an absolute score difference of 10⁻⁷ across environments and checks decisions exactly. Native-count replay requires the original study inputs.
