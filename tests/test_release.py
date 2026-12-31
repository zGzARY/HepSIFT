import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata

import hepsift as h

BASE = Path(__file__).resolve().parents[1]


def table(name):
    return pd.read_csv(BASE / "data" / name, sep="\t", float_precision="round_trip")


class Inference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.counts = sparse.load_npz(BASE / "example/counts.npz")
        cls.ids = (BASE / "example/genes.txt").read_text().splitlines()

    def test_predictions(self):
        expected = pd.read_csv(BASE / "example/expected.tsv", sep="\t", index_col=0,
                               dtype={"above_cut": "boolean", "positive": "boolean"})
        for x, ids in [(self.counts, self.ids), (self.counts[:, ::-1], self.ids[::-1])]:
            pred = h.predict(x, ids)
            pd.testing.assert_frame_equal(pred, expected, check_names=False, atol=1e-7, rtol=0)
            self.assertTrue(pd.isna(pred.positive.iloc[-1]))
            self.assertTrue(pred.veto.iloc[2] and pred.above_cut.iloc[2])
            self.assertFalse(pred.positive.iloc[2])
            self.assertTrue(pred.positive.iloc[3])

    def test_window_ensemble(self):
        allowed, templates, windows, widths, folds = h._models()
        self.assertEqual(len(folds), 16)
        self.assertEqual(h.CONFIG["linear_weight"], 0.5)
        self.assertEqual(windows.shape, (21507, 93))
        self.assertEqual(windows.nnz, 18764)
        self.assertTrue((windows.sum(axis=1).A1 <= 1).all())
        self.assertEqual(templates.shape[0], len(allowed))
        self.assertFalse(set(np.asarray(h.GENES)[allowed]) & h.UNION)
        for w in folds:
            self.assertEqual(w["coef"].shape, (158,))
            self.assertTrue(all(len(group) for group in w["groups"]))
        x = self.counts[:4, pd.Index(self.ids).get_indexer(h.GENES)].astype(float)
        raw = h._margins(x)
        self.assertEqual(raw.shape, (16, 4))
        pred = h.predict(self.counts[:4], self.ids)
        np.testing.assert_allclose(raw.mean(axis=0), pred.logit, rtol=0, atol=1e-12)

    def test_reordered_and_single_rows(self):
        order = [3, 0, 1, 2, 2]
        ref = h.predict(self.counts, self.ids).iloc[order].reset_index(drop=True)
        obs = h.predict(self.counts[order].toarray(), self.ids)
        pd.testing.assert_frame_equal(ref, obs, atol=1e-9, rtol=0)
        single = h.predict(self.counts[3:4], self.ids)
        self.assertAlmostEqual(single.logit.iloc[0], ref.logit.iloc[0], places=9)

    def test_missing(self):
        self.assertEqual((len(h.GENES), len(h.UNION), len(self.ids)), (21507, 329, 21523))
        self.assertEqual(set(self.ids), set(h.GENES) | h.UNION)
        i = next(i for i, g in enumerate(self.ids) if g not in h.UNION)
        sel = np.arange(len(self.ids)) != i
        pred = h.predict(self.counts[:, sel], np.array(self.ids)[sel])
        self.assertTrue(pred.logit.isna().all() and pred.positive.isna().all())
        self.assertTrue(pred.rule_eligible.iloc[0])
        pred = h.predict(self.counts[:, :-1], self.ids[:-1])
        self.assertFalse(pred.rule_eligible.any() or pred.veto.any())
        self.assertTrue(pred.positive.iloc[2])

    def test_strict_threshold(self):
        self.assertEqual(h.CUT, 0.0)
        _, calls = h.calls(np.array([h.CUT, np.nextafter(h.CUT, np.inf), np.nan]),
                           np.array([False, False, True]))
        self.assertEqual(calls[:2].tolist(), [False, True])
        self.assertTrue(pd.isna(calls[-1]))

    def test_invalid(self):
        for value in [-1, np.nan, np.inf, 0.5]:
            with self.assertRaises(ValueError):
                h.predict(np.array([[value]]), ["gene"])
        for ids in [["a", "a"], ["a"], ["a", ""]]:
            with self.assertRaises(ValueError):
                h.predict(np.ones((1, 2)), ids)


class Evidence(unittest.TestCase):
    def test_cohorts(self):
        d = table("cohorts.tsv")
        self.assertEqual(d.retained_cells.sum(), 478148)
        self.assertEqual(d.final_malignant.sum(), 22393)
        self.assertEqual(d.qualified_adjacent.sum(), 7179)
        for side in ["tumor", "adjacent"]:
            self.assertEqual(table(side + "_flows.tsv").cells.sum(), d[side + "_cells"].sum())
        ref = table("reference_expression.tsv.gz")
        self.assertEqual(list(ref.gene_id), h.GENES)
        for label, n in [("malignant", 11996), ("adjacent", 6069)]:
            self.assertTrue(ref[label + "_detected_cells"].between(0, n).all())

    def test_calibration(self):
        d = table("development_scores.tsv.gz")
        self.assertEqual(len(d), 57647)
        self.assertTrue(d.window_logit.is_monotonic_increasing)
        self.assertFalse((~d.C_measurement_eligible & d.C_veto).any())
        self.assertTrue(((d.window_logit > h.CUT) & ~d.C_veto).equals(d.positive))
        self.assertEqual(int(d.positive.sum()), 12340)
        summaries = table("development_calibration.tsv")
        self.assertEqual(len(summaries), 16)
        for a in summaries.itertuples():
            self.assertEqual(a.cut, h.CUT)
            col = {"SUPPORTED_M": "supported_M", "HEP_M": "hep_supported_M",
                   "MIXED_M": "mixed_supported_M", "QUALIFIED_AC": "qualified_AC"}.get(a.stratum)
            sel = d[col] if col else d.evaluation_group.eq("KNOWN_OTHER") & (
                (a.stratum == "KNOWN_OTHER") | d.frozen_lineage.eq(a.stratum))
            call = (d.window_logit > a.cut) & (~d.C_veto | (a.configuration == "native"))
            self.assertEqual((sel.sum(), (sel & call).sum()), (a.n_full, a.n_positive))
            self.assertAlmostEqual(call[sel].mean(), a.pooled, places=12)
        final = summaries.query("configuration == 'plus_C'").set_index("stratum")
        self.assertEqual(final.loc[["SUPPORTED_M", "KNOWN_OTHER", "QUALIFIED_AC"],
                                   "n_positive"].tolist(), [11738, 588, 14])

    def test_nested_comparison(self):
        rows = table("development_cv.tsv")
        self.assertEqual(len(rows), 125)
        cv = rows[rows.source == "DEV16"].set_index("model")
        self.assertEqual(sum(cv.index.str.startswith("t_")), 8)
        for name in ("github_cv", "t_window", "ref_window"):
            test = rows[(rows.model == name) & (rows.source != "DEV16")]
            self.assertEqual(test.source.nunique(), 4)
            for key in ["All_n", "Hep_n", "Mixed_n", "FPR_n", "AC_n", "FN"]:
                self.assertEqual(test[key].sum(), cv.loc[name, key])
            self.assertAlmostEqual(test[["All", "Hep", "Mixed"]].min().min(),
                                   cv.loc[name, "worst"], places=7)
        self.assertEqual(cv.loc["t_window", ["FN", "FPR_n", "AC_n"]].tolist(),
                         [372, 483, 14])
        self.assertEqual(cv.loc["github_cv", ["FN", "FPR_n", "AC_n"]].tolist(),
                         [1056, 597, 33])

    def test_external(self):
        d = table("GSE282701_scores.tsv.gz")
        self.assertEqual(len(d), 137357)
        self.assertTrue(d.window_logit.is_monotonic_increasing)
        call = (d.window_logit > h.CUT) & ~d.C_veto
        self.assertTrue(call.equals(d.positive))
        other = d.evaluation_group.eq("KNOWN_OTHER") & d.tissue_role.eq("TUMOR")
        self.assertEqual((call & d.supported_M).sum(), 10350)
        self.assertEqual((call & other).sum(), 16)
        self.assertEqual((call & d.qualified_AC).sum(), 5)
        self.assertEqual((call & d.tissue_role.eq("ADJACENT_NON_TUMOR")).sum(), 21)
        for row in table("auc_pooled.tsv").itertuples():
            pos = {"c_all": d.supported_M, "c_hep": d.hep_supported_M,
                   "c_mixed": d.mixed_supported_M}[row.task]
            n, m = pos.sum(), other.sum()
            self.assertEqual((n, m), (row.n_positive_reference, row.n_negative_reference))
            ranks = rankdata(np.r_[d.window_logit[pos], d.window_logit[other]])
            self.assertAlmostEqual((ranks[:n].sum() - n * (n + 1) / 2) / (n * m),
                                   row.AUROC, places=12)

    def test_application(self):
        app = table("application.tsv")
        self.assertEqual(len(app), 114)
        self.assertTrue((app.model.eq("WINDOW") & app.cutoff.eq(h.CUT)).all())
        d = table("GSE282701_scores.tsv.gz")
        masks = {"SUPPORTED_M": d.supported_M, "HEP_M": d.hep_supported_M,
                 "MIXED_M": d.mixed_supported_M, "QUALIFIED_AC": d.qualified_AC,
                 "KNOWN_OTHER": d.evaluation_group.eq("KNOWN_OTHER"),
                 "ALL_INPUT": np.ones(len(d), dtype=bool)}
        for r in app.itertuples():
            self.assertLessEqual(r.n_positive, r.n_full)
            if r.n_full:
                self.assertAlmostEqual(r.n_positive / r.n_full, r.pooled_full, places=12)
            if r.cohort == "GSE282701" and r.stratum in masks:
                mask = masks[r.stratum] & d.tissue_role.eq(r.tissue_role)
                call = d.positive if r.variant == "plus_C" else d.window_logit > h.CUT
                self.assertEqual((mask.sum(), (call & mask).sum()), (r.n_full, r.n_positive))
