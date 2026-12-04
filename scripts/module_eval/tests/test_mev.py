import importlib.util
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("mev", HERE.parent / "mev.py")
mev = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mev)


class AdapterTests(unittest.TestCase):
    def test_orient_flips_negative_heavy_tail(self):
        x = np.array([0.1, -0.2, 0.0, 0.1, -9.0])  # heavy negative tail
        X = np.column_stack([x, -x])
        O = mev.orient(X)
        np.testing.assert_array_equal(O[:, 0], -x)
        np.testing.assert_array_equal(O[:, 1], -x)

    def test_z_pos(self):
        genes = np.array(list("abcde"))
        x = np.array([3.0, -3.0, 0.0, 0.5, 0.0])  # std = 1.9
        X = x[:, None]
        self.assertEqual(mev.z_pos(X, 1.0, genes), [["a"]])
        self.assertEqual(mev.z_pos(X, 2.0, genes), [[]])


class TrainTestTests(unittest.TestCase):
    def toy(self):
        # dataset, def, K, score; A and B have different regnets, so they cross-test each other.
        rows = {
            "A": {"minimal": [5, 3], "strict": [1, 4], "ap1": [2, 2], "ap2": [0, 8]},
            "B": {"minimal": [2, 6], "strict": [7, 0], "ap1": [1, 3], "ap2": [8, 0]},
        }
        recs = [dict(method="m", dataset=ds, regnet=ds.lower(), knownmodules=d, K=k + 1, score=s)
                for ds, defs in rows.items() for d, v in defs.items() for k, s in enumerate(v)]
        return pd.DataFrame(recs)

    def test_weights_and_scores(self):
        # minimal and strict: 2 rows each, weight 1/6; interconnected (ap1, ap2): 4 rows, weight 1/12.
        pairs = mev.train_test(self.toy(), params=["K"], score="score")
        tr = pairs[pairs.split == "training"]
        te = pairs[pairs.split == "test"]
        self.assertEqual(len(tr), 8)
        self.assertEqual(len(te), 8)
        # training: best on itself; A ap1 ties (2, 2), so K 1 is chosen (first row).
        self.assertEqual(tr.set_index(["dataset", "knownmodules"]).loc[("A", "ap1"), "K"], 1)
        # test: A minimal at B's best (K 2) = 3; B ap1 at A's best (K 1, first of the tie) = 1.
        te_i = te.set_index(["dataset", "knownmodules"])
        self.assertEqual(te_i.loc[("A", "minimal"), "score"], 3)
        self.assertEqual(te_i.loc[("B", "ap1"), "score"], 1)
        summ = mev.weighted(pairs).set_index("split")["score"]
        self.assertAlmostEqual(summ["training"], 65 / 12)
        self.assertAlmostEqual(summ["test"], 15 / 12)

    def test_same_regnet_not_paired(self):
        df = self.toy()
        df["regnet"] = "x"
        pairs = mev.train_test(df, params=["K"], score="score")
        self.assertEqual((pairs.split == "test").sum(), 0)


    def test_regnets_of_one_organism_not_paired(self):
        # yeast_x has two yeast regnets: each gets its own training row; they test only against ecoli_y.
        recs = [dict(method="m", dataset=ds, regnet=rn, knownmodules="minimal", K=k + 1, score=s)
                for ds, rn, v in (("yeast_x", "yeast_sisima", [1, 2]), ("yeast_x", "yeast_macisaac", [3, 1]),
                                  ("ecoli_y", "ecoli_regulondb", [5, 0]))
                for k, s in enumerate(v)]
        pairs = mev.train_test(pd.DataFrame(recs), params=["K"], score="score")
        tr = pairs[pairs.split == "training"].set_index("regnet")
        self.assertEqual(len(tr), 3)
        self.assertEqual(tr.loc["yeast_sisima", "score"], 2)
        self.assertEqual(tr.loc["yeast_macisaac", "score"], 3)
        te = pairs[pairs.split == "test"]
        self.assertEqual(len(te), 4)  # 2 yeast regnets x ecoli, both directions
        self.assertTrue((te.dataset != te.reference).all())
        # ecoli at sisima's best (K 2) = 0 and at macisaac's best (K 1) = 5
        self.assertEqual(sorted(te[te.dataset == "ecoli_y"].score), [0, 5])

    def test_synthetic_and_real_not_paired(self):
        recs = [dict(method="m", dataset=ds, regnet=rn, knownmodules="minimal", K=1, score=1.0)
                for ds, rn in (("synth_ecoli", "ecoli_regulondb"), ("yeast_x", "yeast_macisaac"))]
        pairs = mev.train_test(pd.DataFrame(recs), params=["K"], score="score")
        self.assertEqual((pairs.split == "test").sum(), 0)

    def test_human_pairs_across_definitions(self):
        # human (regcircuit) tests against any ecoli/yeast definition; ecoli minimal vs yeast strict does not pair.
        recs = [dict(method="m", dataset=ds, regnet=rn, knownmodules=km, K=1, score=1.0)
                for ds, rn, km in (("human_g", "regcircuit", "regcircuit"), ("ecoli_y", "ecoli_regulondb", "minimal"),
                                   ("yeast_x", "yeast_macisaac", "strict"))]
        te = mev.train_test(pd.DataFrame(recs), params=["K"], score="score").query("split == 'test'")
        self.assertEqual(sorted(zip(te.dataset, te.reference)),
                         [("ecoli_y", "human_g"), ("human_g", "ecoli_y"), ("human_g", "yeast_x"), ("yeast_x", "human_g")])

    def test_weights_per_organism(self):
        # ecoli: 1 pair scoring 1; yeast: 2 pairs scoring 3. Each organism weighs the same: mean 2, not 7/3.
        pairs = pd.DataFrame(dict(method="m", split="test", dataset=["ecoli_y", "yeast_x", "yeast_z"],
                                  knownmodules="minimal", score=[1.0, 3.0, 3.0]))
        w = mev.weighted(pairs)
        self.assertAlmostEqual(w.score.iloc[0], 2.0)
        self.assertEqual(w["class"].iloc[0], "ecoli_yeast")

if __name__ == "__main__":
    unittest.main()
