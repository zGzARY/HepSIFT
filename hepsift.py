"""HepSIFT v0.1.0. Frozen Final16 inference on measured native counts."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier
from scipy import sparse
from scipy.special import expit, logit

MODEL = Path(__file__).resolve().parent / "model"
CONFIG = json.loads((MODEL / "application.json").read_text())
CUT = CONFIG["application_cut"]
GENES = (MODEL / "genes.txt").read_text().splitlines()
MARKERS = json.loads((MODEL / "markers.json").read_text())
UNION = {g for mode in MARKERS.values() for program in mode.values() for g in program}
VETO_PROGRAMS = {"IMMUNE", "ENDOTHELIAL", "STROMAL", "ERYTHROID_OR_OTHER"}


def lineage_rule(x, ids):
    """Evaluate the marker rule independently of the expression score."""
    missing = len(UNION.difference(ids))
    binary = x.copy()
    binary.data.fill(1)

    def detected(genes):
        ix = ids.get_indexer(genes)
        return binary[:, ix[ix >= 0]].sum(axis=1).A1

    n_strong = np.zeros(x.shape[0], dtype=int)
    other = np.zeros(x.shape[0], dtype=bool)
    for name, panel in MARKERS["panel"].items():
        is_strong = (detected(panel) >= 2) & (detected(MARKERS["reference"][name]) >= 3)
        n_strong += is_strong
        if name in VETO_PROGRAMS:
            other |= is_strong
    eligible = (missing == 0) & (x.getnnz(axis=1) > 0)
    veto = eligible & (n_strong == 1) & other
    return missing, eligible, veto


def _logits(x, weights, trees):
    w = weights
    full = x[:, w["R00_feature_indices"]]
    r00 = full @ (w["R00_coef"] / w["R00_scale"]) + w["R00_intercept"]
    r11 = x @ (w["R11_coef"] / w["R11_scale"]) + w["R11_intercept"]
    design = x[:, w["R04_feature_indices"]].multiply(1.0 / w["R04_scale"]).tocsr()
    basis = w["R04_components"].T
    scores = design @ basis - w["R04_pca_mean"] @ basis
    r04 = scores @ w["R04_coef"] + w["R04_intercept"]
    features = x[:, w["R07_selected"]].multiply(1.0 / w["R07_scale"]).tocsr()
    r07 = trees.predict(features, prediction_type="RawFormulaVal", thread_count=2)
    linear = np.mean([expit(r04), expit(r00), expit(r11)], axis=0)
    return logit(np.clip((linear + expit(r07)) / 2, 1e-7, 1 - 1e-7))


def calls(logits, veto):
    native = pd.array(logits > CUT, dtype="boolean")
    native[~np.isfinite(logits)] = pd.NA
    positive = native & ~veto
    # Missing scores stay unknown even when the lineage rule alone would veto.
    positive[~np.isfinite(logits)] = pd.NA
    return native, positive


def predict(counts, genes):
    """Return one row per input cell. Supply every genuinely measured gene once."""
    ids = pd.Index(genes)
    if (ids.nlevels != 1 or not ids.is_unique or
            any(not isinstance(g, str) or not g.strip() for g in ids)):
        raise ValueError("Expected unique, nonempty gene identifiers")
    if len(counts.shape) != 2 or counts.shape[1] != len(ids):
        raise ValueError("Expected a cells-by-genes matrix matching the gene list")
    if counts.dtype.kind not in "uif":
        raise ValueError("Expected numeric counts")
    values = counts.tocoo(copy=False).data if sparse.issparse(counts) else np.asarray(counts)
    if not (np.isfinite(values).all() and (values >= 0).all() and
            np.equal(values, np.floor(values)).all()):
        raise ValueError("Expected finite, nonnegative integer counts")
    x = sparse.csr_matrix(counts, dtype=np.float64, copy=True)
    x.sum_duplicates()
    x.eliminate_zeros()
    if not np.isfinite(x.sum(axis=1).A1).all():
        raise ValueError("Nonfinite native total")
    marker_missing, eligible, veto = lineage_rule(x, ids)
    ix = ids.get_indexer(GENES)
    missing = int((ix < 0).sum())
    z = np.full(x.shape[0], np.nan)
    status = np.full(len(z), "NOT_EVALUABLE_MISSING_GENES", dtype=object)
    if not missing:
        x = x[:, ix].tocsr()
        totals = x.sum(axis=1).A1
        good = np.flatnonzero(totals > 0)
        status[:] = "NOT_EVALUABLE_ZERO_INTERFACE_SUM"
        status[good] = "SCORED_NOT_PROMOTED"
        trees = CatBoostClassifier().load_model(str(MODEL / "trees.cbm"))
        with np.load(MODEL / "weights.npz", allow_pickle=False) as archive:
            weights = dict(archive)
        for start in range(0, len(good), 2048):
            rows = good[start:start + 2048]
            batch = x[rows].multiply(10000.0 / totals[rows, None]).tocsr()
            batch.data = np.log1p(batch.data)
            z[rows] = _logits(batch, weights, trees)
        if not np.isfinite(z[good]).all():
            raise ArithmeticError("Nonfinite model output")
    native, positive = calls(z, veto)
    return pd.DataFrame(dict(status=status, missing_genes=missing,
                             missing_markers=marker_missing, rule_eligible=eligible,
                             veto=veto, logit=z, score=expit(z),
                             above_cut=native, positive=positive))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True, type=Path, help="SciPy sparse NPZ")
    parser.add_argument("--genes", required=True, type=Path, help="One stable ID per line")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    frame = predict(sparse.load_npz(args.counts), args.genes.read_text().splitlines())
    frame.to_csv(args.output, sep="\t", index_label="row_0based", na_rep="NA")
