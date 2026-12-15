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
            pd.testing.assert_frame_equal(pred, expected, check_names=False, atol=1e-10, rtol=0)
            self.assertTrue(pd.isna(pred.positive.iloc[-1]))
            self.assertTrue(pred.veto.iloc[2] and pred.above_cut.iloc[2])
            self.assertFalse(pred.positive.iloc[2])
            self.assertTrue(pred.positive.iloc[3])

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
        self.assertEqual(h.CUT, 0.5288629687008226)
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
        self.assertEqual(len(d), 51578)
        self.assertEqual((d.MEAN2_logit == h.CUT).sum(), 1)
        self.assertFalse((~d.C_measurement_eligible & d.C_veto).any())
        for a in table("development_calibration.tsv").itertuples():
            col = {"SUPPORTED_M": "supported_M", "HEP_M": "hep_supported_M",
                   "MIXED_M": "mixed_supported_M"}.get(a.stratum)
            sel = d[col] if col else d.evaluation_group.eq("KNOWN_OTHER") & (
                (a.stratum == "KNOWN_OTHER") | d.frozen_lineage.eq(a.stratum))
            call = (d.MEAN2_logit > a.cut) & (~d.C_veto | (a.configuration != "C_at_C_min"))
            self.assertEqual((sel.sum(), (sel & call).sum()), (a.n_full, a.n_positive))

    def test_external(self):
        d = table("GSE282701_scores.tsv.gz")
        self.assertEqual(len(d), 137357)
        call = (d.MEAN2_logit > h.CUT) & ~d.C_veto
        self.assertTrue(call.equals(d.MEAN2__t__plus_C))
        other = d.evaluation_group.eq("KNOWN_OTHER") & d.tissue_role.eq("TUMOR")
        self.assertEqual((call & d.supported_M).sum(), 10164)
        self.assertEqual((call & other).sum(), 132)
        for row in table("auc_pooled.tsv").itertuples():
            pos = {"c_all": d.supported_M, "c_hep": d.hep_supported_M,
                   "c_mixed": d.mixed_supported_M}[row.task]
            n, m = pos.sum(), other.sum()
            self.assertEqual((n, m), (row.n_positive_reference, row.n_negative_reference))
            ranks = rankdata(np.r_[d.MEAN2_logit[pos], d.MEAN2_logit[other]])
            self.assertAlmostEqual((ranks[:n].sum() - n * (n + 1) / 2) / (n * m),
                                   row.AUROC, places=12)
