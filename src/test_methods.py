"""Small regression tests of indexing, model thresholds and reproducible I/O."""

from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, main

import numpy as np
import pandas as pd
from assets import staged
from common import read, sha, write
from peptides import hla, windows
from screen import gates, rank_rows


class WindowTests(TestCase):
    def test_every_boundary(self):
        # Independent brute-force inclusion of each altered position, including short proteins.
        for size in range(1, 41):
            protein = ("ACDEFGHIKLMNPQRSTVWY" * 2)[:size]
            for length in (9, 15):
                for pos, ref in enumerate(protein, 1):
                    alt = "G" if ref != "G" else "A"
                    expected = [
                        s for s in range(1, size - length + 2) if s <= pos <= s + length - 1
                    ]
                    pairs = list(windows(protein, pos, ref, alt, length))
                    self.assertEqual([p[0] for p in pairs], expected)
                    for start, within, wt, mt, _, _ in pairs:
                        self.assertEqual(start + within - 1, pos)
                        self.assertEqual(wt, protein[start - 1 : start - 1 + length])
                        self.assertEqual(mt, wt[: within - 1] + alt + wt[within:])

    def test_context(self):
        protein = "ACDEFGHIKLMNPQRST"
        pair = list(windows(protein, 1, "A", "V", 15))[0]
        self.assertEqual(pair[4:6], ("---ACDPQRST-", "---VCDPQRST-"))
        pair = list(windows(protein, 17, "T", "V", 15))[0]
        self.assertEqual(pair[4:6], ("-ACDEFRST---", "-ACDEFRSV---"))
        pair = list(windows("U" + protein, 2, "A", "V", 15))[1]
        self.assertEqual(pair[4][:3], "--X")

    def test_reject_mismatch(self):
        for changes in [
            (0, "A", "G", 9),
            (10, "A", "G", 9),
            (1, "G", "A", 9),
            (2, "C", "C", 9),
            (4, "E", "V", 10),
        ]:
            with self.assertRaises(ValueError):
                list(windows("ACDEFGHIK", *changes))

    def test_allele_codes(self):
        self.assertEqual(hla("DRB1_04_01"), "HLA-DRB1*04:01")
        self.assertEqual(hla("A0301"), "HLA-A*03:01")


class RuleTests(TestCase):
    def test_class_i_exact_edges(self):
        base = dict(
            MTRank=0.5,
            WTRank=2.001,
            MTPrimeRank=0.5,
            MTnM=500.0,
            Fold=2.0,
            ReferenceMatch=0,
            CarrierMedianTPM=1.0,
        )
        tests = [
            {},
            dict(MTRank=0.5001),
            dict(WTRank=2.0),
            dict(MTPrimeRank=0.501),
            dict(MTnM=501.0),
            dict(Fold=1.999),
            dict(ReferenceMatch=1),
            dict(CarrierMedianTPM=0.99),
            dict(MTRank=np.nan),
        ]
        frame = pd.DataFrame([{**base, **test} for test in tests])
        self.assertEqual(
            pd.DataFrame(gates(frame, 9)).all(axis=1).tolist(),
            [True] + [False] * (len(tests) - 1),
        )

    def test_class_ii_core_and_rank(self):
        base = dict(
            MTRank=1.0,
            WTRank=5.01,
            MTCoreStart=4,
            MutPos=12,
            ReferenceMatch=0,
            CarrierMedianTPM=1.0,
        )
        tests = [
            {},
            dict(MutPos=4),
            dict(MutPos=3),
            dict(MutPos=13),
            dict(WTRank=5),
            dict(MTRank=1.01),
        ]
        frame = pd.DataFrame([{**base, **test} for test in tests])
        self.assertEqual(
            pd.DataFrame(gates(frame, 15)).all(axis=1).tolist(),
            [True, True, False, False, False, False],
        )

    def test_tie_breakers(self):
        f = pd.DataFrame(
            dict(
                MTRank=[0.1, 0.1, 0.1, 0.3],
                WTRank=[3.0, 5.0, 5.0, 6.0],
                VariantID=["A"] * 4,
                HLA=["A"] * 4,
                Start=[1, 3, 2, 4],
            )
        )
        self.assertEqual(rank_rows(f).Start.to_list(), [2, 3, 1, 4])


class FileTests(TestCase):
    def test_zero_and_missing(self):
        with TemporaryDirectory() as tmp:
            a, b = Path(tmp) / "x.tsv.gz", Path(tmp) / "y.tsv.gz"
            t = pd.DataFrame({"Measured": [0.0, np.nan, 1.0]})
            write(t, a)
            write(t, b)
            self.assertEqual(sha(a), sha(b))
            pd.testing.assert_frame_equal(read(a), t)

    def test_new_model_output_required(self):
        with TemporaryDirectory() as tmp:
            dest = Path(tmp) / "model"
            dest.write_text("old")
            with self.assertRaises(ValueError), staged(dest):
                pass
            self.assertEqual(dest.read_text(), "old")
            with staged(dest) as candidate:
                candidate.write_text("new")
            self.assertEqual(dest.read_text(), "new")


if __name__ == "__main__":
    main(verbosity=2)
