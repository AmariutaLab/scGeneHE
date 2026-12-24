"""Checks on synthetic data. Run with python -m unittest discover -s simulations."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from gcta import read_hsq
from metrics import summarize
from permute_donors import permute
from simulate import panel, pseudobulk, simulate


class SimulationTests(unittest.TestCase):
    def test_paired_phenotypes(self):
        z, cov = panel(None, None, 32, 42)
        a, b, effects = simulate(z, cov, np.random.default_rng(1), 0.1, 5, 50, 1, 0.8)
        self.assertEqual(len(effects), 5)
        pd.testing.assert_frame_equal(a.drop(columns="sc"), b.drop(columns="sc"))
        np.testing.assert_array_equal(np.sort(a.sc), np.sort(b.sc))
        self.assertFalse(a.sc.equals(b.sc))
        self.assertTrue(((a.sc == 0).groupby(a.iid).sum() == 40).all())
        self.assertTrue((a[a.sc > 0].groupby("iid").sc.nunique() == 1).all())
        for frame in (a, b):
            sums = frame.sc.to_numpy().reshape(32, 50).sum(axis=1)
            pb = pseudobulk(frame)
            np.testing.assert_allclose(pb.expression, (sums - sums.mean()) / sums.std(ddof=1))
            self.assertEqual(list(pb.iid), list(cov.iid))

    def test_covariate_alignment(self):
        with tempfile.TemporaryDirectory() as folder:
            raw, pcs = Path(folder) / "data.raw", Path(folder) / "data.eigenvec"
            raw.write_text("FID IID PAT MAT SEX PHENOTYPE X_A Y_A\n"
                           "a 01 0 0 1 -9 2 1\nb 02 0 0 1 -9 0 1\n")
            pcs.write_text("b 02 8 0 0 0 0 0\na 01 5 0 0 0 0 0\n")
            z, cov = panel(raw, pcs, 0, 0)
            self.assertEqual(list(cov.iid), ["01", "02"])
            self.assertEqual(list(cov.PC1), [5, 8])
            self.assertEqual(list(z), ["X_A"])

    def test_shared_donor_map_in_different_orders(self):
        with tempfile.TemporaryDirectory() as folder:
            d = Path(folder)
            (d / "source.grm.id").write_text("f1 d1\nf2 d2\nf3 d3\nf4 d4\n")
            (d / "source.grm.gz").write_bytes(b"unchanged")
            ids = d / "samples"
            ids.write_text("d4\nd3\nd2\nd1\n")
            out = d / "permuted"
            permute(str(d / "source"), ids, out, 42)
            rows = (out / "null.grm.id").read_text().splitlines()
            self.assertCountEqual([r.split() for r in rows], [["f"+i, "d"+i] for i in "1234"])
            new = (out / "null.sampleIDs.txt").read_text().splitlines()
            self.assertEqual(new, [r.split()[1] for r in reversed(rows)])
            self.assertNotEqual(new, ids.read_text().splitlines())
            self.assertEqual((out / "null.grm.gz").read_bytes(), b"unchanged")

    def test_saved_mapping_with_reordered_donors(self):
        with tempfile.TemporaryDirectory() as folder:
            d = Path(folder)
            (d / "gene.grm.id").write_text("f1 a\nf2 b\nf3 c\n")
            (d / "gene.grm.gz").write_bytes(b"matrix")
            ids = d / "samples"
            ids.write_text("b\na\nc\n")
            saved = d / "assignment.tsv"
            saved.write_text("f3 c f1 a\nf1 a f2 b\nf2 b f3 c\n")
            permute(str(d / "gene"), ids, d / "both", mapping_file=saved)
            permute(None, ids, d / "single", mapping_file=saved)
            for mode in ("both", "single"):
                self.assertEqual((d / mode / "null.sampleIDs.txt").read_text(), "c\nb\na\n")
            self.assertEqual((d / "both/null.grm.id").read_text(), "f2\tb\nf3\tc\nf1\ta\n")
            self.assertFalse((d / "single/null.grm.id").exists())
            self.assertEqual(ids.read_text(), "b\na\nc\n")

    def test_invalid_mapping_stops_before_writing(self):
        with tempfile.TemporaryDirectory() as folder:
            d = Path(folder)
            ids = d / "samples"
            ids.write_text("a\nb\n")
            saved = d / "mapping"
            for lines in ("x a x a\ny b y b\n", "x a y b\ny b y b\n", "x a y b\n"):
                saved.write_text(lines)
                with self.assertRaises(ValueError):
                    permute(None, ids, d / "out", mapping_file=saved)
                self.assertFalse((d / "out").exists())

    def test_signed_test(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "fit.hsq"
            with self.assertRaisesRegex(ValueError, "stdout.log"):
                read_hsq(path, 100)
            path.write_text("V(G)/Vp -0.3 0.1\nPval 0.001\nn 100\n")
            self.assertGreater(read_hsq(path, 100)[2], 0.99)
            with self.assertRaises(ValueError):
                read_hsq(path, 101)

    def test_denominators_and_ties(self):
        rows = pd.DataFrame({"arm": ["causal"] * 3 + ["shuffled"] * 3,
                             "replicate": [0, 1, 2] * 2,
                             "estimate": [0.2, 0, np.nan, 0, -0.1, 0.3],
                             "se": [0.1, 0, np.nan, 0.1, 0.1, 0]})
        r = summarize(rows, 3)
        self.assertEqual(r["power"], 1 / 3)
        self.assertEqual(r["type_I_error"], 0)
        self.assertEqual(r["AUROC"], 3.5 / 4)
        self.assertAlmostEqual(r["AUROC_all"], 6 / 9)
        with self.assertRaises(ValueError):
            summarize(rows.iloc[1:], 3)
