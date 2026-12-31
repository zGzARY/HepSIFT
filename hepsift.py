"""HepSIFT frozen window ensemble. Full-depth inference on measured native counts."""
import argparse
import json
from functools import lru_cache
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


@lru_cache(maxsize=1)
def _models():
    """Load numeric arrays and native CatBoost bytes once, without pickle."""
    folds = []
    with np.load(MODEL / "weights.npz", allow_pickle=False) as a, \
            np.load(MODEL / "trees.npz", allow_pickle=False) as trees:
        allowed, widths = a["allowed"], a["bin_widths"]
        windows = sparse.csr_matrix(
            (np.ones(len(a["window_rows"]), dtype=np.float32),
             (a["window_rows"], a["window_cols"])),
            shape=(len(GENES), CONFIG["windows"]))
        np.testing.assert_array_equal(windows.sum(axis=0).A1, widths)
        # Templates are shared across fits. Each fold uses only its own columns.
        templates = np.ascontiguousarray(a["templates"].reshape(len(allowed), -1))
        references = a["references"]
        for i in range(CONFIG["folds"]):
            prefix = f"f{i:02d}_"
            w = {k[len(prefix):]: a[k] for k in a.files if k.startswith(prefix)}
            for key in ("base", "adjacent", "lineage", "stack"):
                blob = trees[prefix + key].tobytes()
                w[key] = CatBoostClassifier().load_model(blob=blob)
            panels = w.pop("panels")
            genes = np.unique(panels)
            w["panel_genes"] = genes
            w["panel_map"] = (genes[:, None, None] == panels[None]).any(2).astype(np.float32)
            ids = references[i]
            w["groups"] = [col[col >= 0] for col in ids.T]
            folds.append(w)
    return allowed, templates, windows, widths, folds


def _raw(tree, x):
    return tree.predict(x, prediction_type="RawFormulaVal", thread_count=1)


def _experts(x, w):
    """Four expression margins and three auxiliary margins."""
    full = x[:, w["R00_feature_indices"]]
    r00 = full @ (w["R00_coef"] / w["R00_scale"]) + w["R00_intercept"]
    r11 = x @ (w["R11_coef"] / w["R11_scale"]) + w["R11_intercept"]
    design = x[:, w["R04_feature_indices"]].multiply(1.0 / w["R04_scale"]).tocsr()
    basis = w["R04_components"].T
    scores = design @ basis - w["R04_pca_mean"] @ basis
    r04 = scores @ w["R04_coef"] + w["R04_intercept"]
    features = x[:, w["R07_selected"]].multiply(1.0 / w["R07_scale"]).tocsr()
    r07 = _raw(w["base"], features)
    aux = x[:, w["sel"]].astype(np.float32)
    norm = np.maximum(np.sqrt(aux.power(2).sum(1).A1), 1e-4)
    extra = (aux @ w["beta"][:-1]) * (20 / norm[:, None]) + w["beta"][-1]
    return np.column_stack([r00, r11, r04, r07, extra])


def _project(x, allowed, templates):
    """Project frequency, square-root frequency and detection on reference profiles."""
    q = x[:, allowed].astype(np.float32)
    n, d = q.sum(axis=1).A1, np.diff(q.indptr)
    q = q.multiply((1.0 / np.maximum(n, 1))[:, None]).tocsr()
    projections = []
    for j in range(3):
        if j == 1:
            q.data = np.sqrt(q.data)
        elif j == 2:
            q.data.fill(1)
        y = q @ np.ascontiguousarray(templates[:, j::3])
        if j == 2:
            y /= np.sqrt(np.maximum(d, 1))[:, None]
        projections.append(y)
    depth = np.column_stack([np.log1p(n), np.log1p(d), d / np.maximum(n, 1)])
    return np.stack(projections, axis=-1), depth.astype(np.float32)


def _contrast(w, projected, depth):
    groups = [projected[:, ids, :] for ids in w["groups"]]
    parts = [depth]
    for reduce in (np.mean, np.max):
        hep, mix, adj, immune, endo, stromal = [reduce(g, axis=1) for g in groups]
        other = np.maximum.reduce([immune, endo, stromal])
        parts.extend([hep - adj, mix - adj, hep - other, mix - other, adj - other,
                      hep - mix, hep, mix, adj, other])
    f = np.hstack(parts)
    scores = np.column_stack([_raw(w[k], f) for k in ("adjacent", "lineage")])
    return scores.astype(np.float32).astype(np.float64)


def _stack_inputs(z, contrast, totals):
    linear = expit(z[:, [2, 0, 1]]).mean(axis=1)
    core = logit(np.clip((linear + expit(z[:, 3])) * 0.5, 1e-7, 1 - 1e-7))
    q = np.clip(z, -10, 10)
    u = np.clip((np.log1p(totals) - 8) / 2, -3, 3)[:, None]
    base = np.column_stack([q, np.clip(contrast, -10, 10), np.clip(core, -8, 8),
                            q[:, :4].max(axis=1), q[:, :4].min(axis=1)])
    return np.hstack([base, expit(base), u, base * u])


def _signatures(x, w):
    def compare(values):
        a, b = values[:, ::2], values[:, 1::2]
        return np.hstack([np.log((a + 1) / (b + 1)), (a - b) / np.sqrt(a + b + 1)])

    q = x[:, w["panel_genes"]].astype(np.float32)
    q.data = np.log1p(q.data)
    abundance = q @ w["panel_map"]
    q.data.fill(1)
    detected = q @ w["panel_map"]
    return np.hstack([compare(abundance), compare(detected)])


def _windows(x, windows, widths):
    hits = x.astype(np.float32, copy=True)
    hits.data.fill(1)
    observed = (hits @ windows).toarray()
    expected = observed.sum(axis=1, keepdims=True) * widths[None, :] / widths.sum()
    return np.clip((observed - expected) / np.sqrt(expected + 1), -6, 6)


def _margins(x, indices=None):
    """Return raw fold margins. Held-out replay uses just the corresponding fold."""
    allowed, templates, windows, widths, folds = _models()
    totals = x.sum(axis=1).A1
    normalized = x.multiply((10000.0 / totals)[:, None]).tocsr()
    normalized.data = np.log1p(normalized.data)
    projected, depth = _project(x, allowed, templates)
    region = _windows(x, windows, widths)
    outputs = []
    alpha = CONFIG["linear_weight"]
    for i in (range(len(folds)) if indices is None else indices):
        w = folds[i]
        z = _experts(normalized, w)
        base = _stack_inputs(z, _contrast(w, projected, depth), totals)
        features = np.hstack([base, _signatures(x, w), region])
        if features.shape[1] != CONFIG["features"] or not np.isfinite(features).all():
            raise ArithmeticError("Invalid window model features")
        linear = features @ w["coef"] + w["intercept"]
        outputs.append(alpha * linear + (1 - alpha) * _raw(w["stack"], features))
    return np.stack(outputs)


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
    x.sort_indices()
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
        x.sort_indices()
        for start in range(0, len(good), 4096):
            rows = good[start:start + 4096]
            z[rows] = _margins(x[rows]).mean(axis=0, dtype=np.float64)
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
