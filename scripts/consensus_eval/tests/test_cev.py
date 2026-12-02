import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial.distance import pdist
from scipy.stats import false_discovery_control, hypergeom, pearsonr

HERE = Path(__file__).resolve().parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cev = load("cev", HERE.parent / "cev.py")
# Loaded, never edited (see PLAN.md Key facts): the reference the builder must match.
metalv = load("cluster_metalv", HERE.parents[1] / "archs4/crispercas/cluster_metalv.py")


def toy_runs(n_runs=5, n_modules=8, n_genes=300, n_noise=6, seed=0):
    """Non-negative sparse modules, each present in a run with prob 0.8, plus noise LVs."""
    rng = np.random.default_rng(seed)
    base = rng.gamma(1.0, 1.0, (n_modules, n_genes)) * (rng.random((n_modules, n_genes)) < 0.15)
    X, models, lvs = [], [], []
    for r in range(n_runs):
        rows = [np.clip(base[m] * rng.uniform(0.5, 2) + rng.normal(0, 0.15, n_genes) * (base[m] > 0), 0, None)
                for m in range(n_modules) if rng.random() < 0.8]
        rows += [rng.gamma(1.0, 1.0, n_genes) * (rng.random(n_genes) < 0.15) for _ in range(n_noise)]
        X += rows
        models += [f"R{r + 1}"] * len(rows)
        lvs += [f"LV{i + 1}" for i in range(len(rows))]
    return np.asarray(X, dtype=np.float32), np.asarray(models), np.asarray(lvs), np.asarray([f"g{i}" for i in range(n_genes)])


class BuilderReproducesClusterMetalvTest(unittest.TestCase):
    def test_hier_median_equals_cluster_metalv(self):
        X, models, lvs, genes = toy_runs()
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            np.savez(tmp / "Z_all.npz", X=X, models=models, lvs=lvs, genes=genes)
            flagged = np.zeros(len(lvs), bool)
            flagged[[2, 11, 20]] = True
            pd.DataFrame({"model": models, "LV": lvs, "gene_flag": flagged, "technical_joint": 0.0,
                          "sample_flag": False, "any_flag": flagged}).to_csv(tmp / "flags.csv", index=False)
            for min_cos, min_models in [(0.5, 3), (0.7, 2), (0.3, 4)]:
                out = tmp / f"ref_{min_cos}_{min_models}"
                metalv.cluster_main(["--z-cache", str(tmp / "Z_all.npz"), "--flags", str(tmp / "flags.csv"),
                                     "--min-cos", str(min_cos), "--min-models", str(min_models),
                                     "--reference", "R1", "--out-dir", str(out)])
                ref_z = pd.read_csv(out / "metaZ.csv", index_col=0)
                ref_s = pd.read_csv(out / "cluster_summary.csv")

                pool = cev.load_pool(tmp / "Z_all.npz", tmp / "flags.csv")
                labels = cev.hier_partition(cev.hier_linkage(pool.Xn, "complete"), min_cos)
                Z, set_lvs, members, _ = cev.build_set(pool, labels, min_models)

                self.assertGreater(Z.shape[1], 0)
                self.assertEqual(list(pool.genes), list(ref_z.index))
                self.assertEqual(cev.compare_to_metalv(Z, set_lvs, members, ref_z, ref_s), [])

    def test_condensed_distance_matches_pdist(self):
        X = cev.l2norm(toy_runs(n_runs=2)[0])
        np.testing.assert_allclose(cev.condensed_cosine_distance(X), np.clip(pdist(X, "cosine"), 0, 2), atol=1e-6)


class JaccardLinkageTest(unittest.TestCase):
    def test_condensed_jaccard_matches_pdist(self):
        rng = np.random.default_rng(4)
        B = rng.random((300, 80)) < 0.1   # > 256 rows: several blocks
        B[[17, 290]] = False              # empty rows: distance 1 (scipy gives 0 when both are empty)
        d = cev.condensed_jaccard_distance(B)
        ref = pdist(B, "jaccard")
        n = len(B)
        i, j = np.triu_indices(n, 1)
        empty = ~B.any(1)
        both = empty[i] & empty[j]
        np.testing.assert_allclose(d[~both], ref[~both], rtol=0, atol=1e-12)
        self.assertTrue((d[empty[i] | empty[j]] == 1).all())

    def test_planted_modules_recovered(self):
        # 6 modules x 4 runs; each run's copy keeps ~80% of the module's 40 genes (within Jaccard ~0.65)
        # and adds 8 random genes, so between-module Jaccard stays near 0.
        rng = np.random.default_rng(5)
        n_genes, mods = 2000, np.arange(6)
        genes = [rng.choice(n_genes, 40, replace=False) for _ in mods]
        rows, truth = [], []
        for _ in range(4):
            for m in mods:
                b = np.zeros(n_genes, dtype=bool)
                b[rng.choice(genes[m], 32, replace=False)] = True
                b[rng.choice(n_genes, 8, replace=False)] = True
                rows.append(b)
                truth.append(m)
        B, truth = np.asarray(rows), np.asarray(truth)
        for method in ["complete", "average"]:
            labels = cev.hier_partition(cev.hier_linkage_jac(B, method), 0.3)
            self.assertEqual(len(np.unique(labels)), len(mods), method)
            self.assertTrue(all(len(np.unique(labels[truth == m])) == 1 for m in mods), method)


class MinModelsTest(unittest.TestCase):
    def test_resolution(self):
        expected = {10: [3, 4, 5, 6, 7], 9: [3, 4, 5, 6, 7], 5: [2, 2, 3, 3, 4], 20: [6, 8, 10, 12, 14]}
        for n, want in expected.items():
            self.assertEqual([cev.resolve_min_models(f, n) for f in [0.3, 0.4, 0.5, 0.6, 0.7]], want, n)


class MetricsTest(unittest.TestCase):
    def test_top_genes_positive_only_and_stable(self):
        M = np.array([[0, 3, 1, 3, 0, 2], [0, 0, 5, 0, 0, 0]], dtype=np.float32)
        B = cev.top_genes(M, 2)
        self.assertEqual(B[0].nonzero()[0].tolist(), [1, 3])
        self.assertEqual(B[1].nonzero()[0].tolist(), [2])

    def test_redundancy(self):
        Zn = cev.l2norm(np.array([[1, 0, 0], [1, 0, 0], [0, 1, 1]], dtype=np.float32))
        B = cev.top_genes(Zn, 2)
        cos, jac = cev.redundancy(Zn, B)
        np.testing.assert_allclose(cos, [1, 1, 0], atol=1e-6)
        np.testing.assert_allclose(jac, [1, 1, 0])

    def test_pool_best_hits_reproducible_coverage(self):
        Xn = cev.l2norm(np.array([[1, 0], [1, 0.1], [0, 1], [1, 0.05], [0.7, 0.7]], dtype=np.float32))
        models = np.array(["A", "A", "B", "C", "C"])
        B = cev.top_genes(Xn, 1)
        hits, arg, jac = cev.pool_best_hits(Xn, B, models, ["A", "B", "C"])
        self.assertTrue(np.isnan(hits[0, 0]) and np.isnan(hits[2, 1]) and np.isnan(hits[4, 2]))
        self.assertEqual(arg[0].tolist(), [-1, 2, 3])
        self.assertAlmostEqual(hits[0, 2], 1, places=2)       # LV0 ~ LV3
        self.assertAlmostEqual(hits[2, 2], np.sqrt(0.5), places=5)
        self.assertEqual(jac[0, 2], 1)                        # both top gene 0
        self.assertEqual(jac[0, 1], 0)
        repro = cev.reproducible(hits >= 0.9, 2)
        self.assertEqual(repro.tolist(), [True, True, False, True, False])
        best = cev.best_cos(Xn, cev.l2norm(np.array([[1, 0]], dtype=np.float32)))
        # reproducible_multi: reproducible LVs 0, 1, 3; only LV1 counted as multi-gene, and it is covered
        multi = np.array([False, True, True, False, True])
        cov = cev.coverage(best, models, ["A", "B", "C"], repro, multi, [0.9]).set_index("scope")
        self.assertEqual(cov.share[["A", "B", "C", "all", "reproducible"]].tolist(), [1.0, 0.0, 0.5, 0.6, 1.0])
        self.assertEqual((cov.n["reproducible_multi"], cov.covered["reproducible_multi"]), (1, 1))

    def test_cluster_metrics_purity_and_cohesion(self):
        X, models, lvs, genes = toy_runs(n_runs=3, n_modules=3, n_genes=60, n_noise=0)
        cache = cev.LVTable(X, models, lvs, pd.Index(genes))
        rows = np.array([0, 1, 3, 2])          # two members of run 1 in cluster 0
        codes = np.array([0, 0, 0, 1])
        Z = np.stack([np.median(X[rows[:3]], 0), X[2]], axis=1)
        per = cev.cluster_metrics(cache, rows, codes, Z, top_n=10)
        n_runs_c0 = len(set(models[rows[:3]]))
        self.assertAlmostEqual(per.purity[0], n_runs_c0 / 3)
        self.assertEqual(per.n_lvs.tolist(), [3, 1])
        self.assertTrue(np.isnan(per.mean_cos[1]))
        self.assertAlmostEqual(per.cos_to_consensus[1], 1, places=5)
        self.assertAlmostEqual(per.overlap_to_consensus[1], 1)
        C = cache.Xn[rows[:3]] @ cache.Xn[rows[:3]].T
        self.assertAlmostEqual(per.min_cos[0], C[np.triu_indices(3, 1)].min(), places=6)

    def test_overlap_and_top1_share(self):
        Bm = np.array([[1, 1, 0, 0], [1, 0, 1, 1], [0, 0, 0, 0]], dtype=bool)
        bz = np.array([1, 1, 1, 0], dtype=bool)
        got = cev.overlap(Bm, bz)
        np.testing.assert_allclose(got[:2], [1.0, 2 / 3])
        self.assertTrue(np.isnan(got[2]))               # member with no positive genes
        M = np.array([[3, 4, 0], [1, 1, 1]], dtype=np.float32)
        np.testing.assert_allclose(cev.top1_share(M), [16 / 25, 1 / 3])


class ReproducibleTest(unittest.TestCase):
    def test_broad_lv_is_non_reciprocal_hit(self):
        # Run A has two specific LVs (genes 0 and 1); run B has a broad LV (genes 0+1, leaning to
        # gene 1) and a gene-0 LV. First every best hit is reciprocal; then B's second LV moves
        # towards gene 1, so A0's best hit becomes the broad LV, whose own best hit is A1.
        X = np.array([[1, 0, 0, 0],      # A0: gene 0
                      [0, 1, 0, 0],      # A1: gene 1
                      [1, 1.2, 0, 0],    # B0: broad, closer to A1
                      [0.9, 0, 0.1, 0]], dtype=np.float32)  # B1: gene 0
        models = np.array(["A", "A", "B", "B"])
        runs = ["A", "B"]
        Xn = cev.l2norm(X)
        hits, arg, jac = cev.pool_best_hits(Xn, cev.top_genes(X, 2), models, runs)
        self.assertEqual(arg[:, 1].tolist(), [3, 2, -1, -1])   # A0 -> B1, A1 -> B0
        self.assertEqual(arg[:, 0].tolist(), [-1, -1, 1, 0])   # B0 -> A1, B1 -> A0
        recip = cev.reciprocal(arg, models, runs)
        self.assertEqual(recip[:, 1].tolist(), [True, True, False, False])
        # Make B1 broad too, so that A0's best hit is B0, which reciprocates A1 instead.
        X[3] = [0.5, 1.4, 0, 0]
        hits, arg, jac = cev.pool_best_hits(cev.l2norm(X), cev.top_genes(X, 2), models, runs)
        recip = cev.reciprocal(arg, models, runs)
        self.assertEqual(arg[0, 1], 2)
        self.assertEqual(arg[2, 0], 1)
        self.assertFalse(recip[0, 1])
        # Jaccard guard: a threshold at the pair's Jaccard removes the hit.
        stages = cev.hit_stages(hits, recip, jac, 0.5, jac[0, 1])
        self.assertEqual([cev.reproducible(m, 2)[0] for m in stages.values()], [True, False, False])
        self.assertFalse(stages["cos"][0, 0])                  # own run (NaN) never qualifies

    def test_jaccard_null(self):
        rng = np.random.default_rng(0)
        n_genes, size, n_lvs = 1000, 20, 30
        modules = [rng.choice(n_genes, size, replace=False) for _ in range(n_lvs)]
        B = np.zeros((2 * n_lvs, n_genes), dtype=bool)
        for r in range(2):
            for i, m in enumerate(modules):
                keep = m[rng.random(size) < 0.8]        # shared module, ~80% of genes kept
                B[r * n_lvs + i, keep] = True
        models = np.repeat(["A", "B"], n_lvs)
        thr, quant, pairs = cev.jaccard_null(B, models, ["A", "B"], 2, seed=5, q=0.999)
        observed = np.diag(cev.jaccard(B[:n_lvs], B[n_lvs:]))
        self.assertLess(thr, 0.15)
        self.assertGreater(observed.min(), 2 * thr)
        self.assertEqual(sorted(map(tuple, pairs)), [("A", "B"), ("B", "A")])
        self.assertEqual(cev.jaccard_null(B, models, ["A", "B"], 2, seed=5, q=0.999)[0], thr)
        self.assertLessEqual(quant["p99.9"], quant["max"])

    def test_quantiles_labels(self):
        q = cev.quantiles(np.arange(101), [0.01, 0.5, 0.999])
        self.assertEqual(list(q), ["p01", "p50", "p99.9"])
        self.assertAlmostEqual(q["p50"], 50)


class RobustnessTest(unittest.TestCase):
    def test_load_pool_runs_and_gene_perm(self):
        X, models, lvs, genes = toy_runs()
        with tempfile.TemporaryDirectory() as tmp:
            npz = Path(tmp) / "Z_all.npz"
            np.savez(npz, X=X, models=models, lvs=lvs, genes=genes)
            full = cev.load_pool(npz)
            sub = cev.load_pool(npz, runs=["R4", "R2"])
            keep = np.isin(models, ["R2", "R4"])
            np.testing.assert_array_equal(sub.X, X[keep])            # cache order, not the runs order
            np.testing.assert_array_equal(sub.lvs, lvs[keep])
            perm = cev.load_pool(npz, gene_perm_seed=1)
            np.testing.assert_array_equal(np.sort(perm.X, 1), np.sort(full.X, 1))   # same values per LV
            self.assertFalse(np.array_equal(perm.X, full.X))
            np.testing.assert_array_equal(perm.X, cev.load_pool(npz, gene_perm_seed=1).X)
            with self.assertRaises(AssertionError):
                cev.load_pool(npz, runs=["R9"])

    def test_hungarian_and_split_half(self):
        rng = np.random.default_rng(0)
        Za = (rng.gamma(1.0, 1.0, (200, 12)) * (rng.random((200, 12)) < 0.3)).astype(np.float32)
        perm = rng.permutation(12)
        C, J = cev.pair_matrices(Za, Za[:, perm], top_n=20)
        for S in [C, J]:
            ia, ib = cev.hungarian_match(S)
            np.testing.assert_array_equal(perm[ib], ia)
            np.testing.assert_allclose(C[ia, ib], 1, atol=1e-5)
            np.testing.assert_allclose(J[ia, ib], 1)
        # half b: the same 12 LVs permuted plus 4 unrelated ones -> 24 of 28 LVs matched
        extra = np.zeros((200, 4), dtype=np.float32)
        for j in range(4):
            extra[j * 50:(j + 1) * 50, j] = 1   # disjoint gene blocks: low cosine to everything in Za
        Zb = np.hstack([Za[:, perm], extra])
        row = cev.split_half_scores(Za, Zb, top_n=20, match_cos=0.9, match_jac=0.25, single_gene=0.5)
        self.assertEqual((row["n_a"], row["n_b"]), (12, 16))
        self.assertAlmostEqual(row["share_all"], 24 / 28)
        self.assertAlmostEqual(row["jshare_all"], 24 / 28)
        self.assertAlmostEqual(row["jpair_cos_all"], 1, places=5)
        self.assertAlmostEqual(row["pair_jac_all"], 1)
        self.assertEqual(row["n_single"] + row["n_multi"], 28)

    def test_empty_consensus_lv_never_matches(self):
        Za = np.eye(5, 3, dtype=np.float32)
        Zb = Za.copy()
        Zb[:, 2] = 0                      # all-zero consensus LV
        row = cev.split_half_scores(Za, Zb, top_n=2, match_cos=0.9, match_jac=0.25, single_gene=0.5)
        self.assertEqual(row["n_empty"], 1)
        self.assertAlmostEqual(row["share_all"], 4 / 6)
        self.assertAlmostEqual(row["jshare_all"], 4 / 6)
        best, best_j = cev.loro_recovery(Zb, Za, top_n=2)
        np.testing.assert_allclose(best, [1, 1, 0], atol=1e-6)
        np.testing.assert_allclose(best_j, [1, 1, 0])
        np.testing.assert_array_equal(cev.l2norm(Zb.T)[2], 0)   # zero-safe: no NaN

    def test_loro_recovery(self):
        Z = np.eye(4, 3, dtype=np.float32)
        best, best_j = cev.loro_recovery(Z, Z[:, :2], top_n=1)
        np.testing.assert_allclose(best, [1, 1, 0], atol=1e-6)
        np.testing.assert_allclose(best_j, [1, 1, 0])
        best, best_j = cev.loro_recovery(Z, np.zeros((4, 0), np.float32), top_n=1)
        self.assertTrue(np.isnan(best).all() and np.isnan(best_j).all())

    def test_label_perm_null(self):
        # 6 clusters of one LV per run (span 3 runs) and 3 clusters drawn from one run (span 1)
        labels = np.r_[np.repeat(np.arange(6), 3), np.repeat([6, 7, 8], 2)]
        models = np.r_[np.tile(["A", "B", "C"], 6), ["A"] * 6]
        tab = cev.label_perm_null(labels, models, n_perm=5, seed=0)
        obs = tab.groupby("m")["observed"].first()
        self.assertEqual(obs.tolist(), [9, 6, 6])
        self.assertTrue((tab[tab.m == 1].null == 9).all())          # every cluster spans >= 1 run
        self.assertEqual(len(tab), 5 * 3)


class BiologyTest(unittest.TestCase):
    def test_gmt_parsing(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "x.gmt"
            p.write_text("A\tdesc\tg1\tg2\tg2\nshort\tdesc\nREACTOME_B\t\tg1\nA\tdesc\tg3\t\nC\t\tg9\tg4\r\n")
            terms = cev.read_gmt(p, "^REACTOME_")
        self.assertEqual(terms, {"A": {"g1", "g2", "g3"}, "C": {"g9", "g4"}})
        names, T = cev.term_matrix(terms, [f"g{i}" for i in range(1, 6)], min_size=2, max_size=3)
        self.assertEqual(list(names), ["A"])            # C has one gene (g4) in the universe
        np.testing.assert_array_equal(T.toarray(), [[1, 1, 1, 0, 0]])

    def test_cellmarker_trims_ascii_whitespace_only(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "x.xlsx"
            pd.DataFrame({"cell_name": ["T cell", "T cell ", "T cell\xa0", "NA", None], "Symbol": ["g1", " g2", "g3", "NA", "g4"]}
                         ).to_excel(p, sheet_name="human", index=False)
            terms = cev.read_cellmarker(p, "human", "cell_name", "Symbol")
        self.assertEqual(terms, {"T cell": {"g1", "g2"}, "T cell\xa0": {"g3"}, "NA": {"NA"}})

    def test_ora_matches_hypergeom(self):
        rng = np.random.default_rng(0)
        T = rng.random((30, 200)) < 0.06
        T[:, 180:] = False                              # 20 unannotated genes, outside the ORA universe
        B = rng.random((5, 200)) < 0.2
        B[0] = False                                    # empty LV
        B[1] = False
        B[1, 185:190] = True                            # only unannotated genes
        o = cev.ora(B, sparse.csr_matrix(T.astype(np.float32)))
        self.assertEqual(set(o.lv), {2, 3, 4})
        ann = T.any(0)
        for lv in (2, 3, 4):
            d = o[o.lv == lv].set_index("term")
            k = (T & B[lv]).sum(1)
            self.assertEqual(set(d.index), set(np.flatnonzero(k)))   # only overlapping terms are tested
            p = hypergeom.sf(k - 1, ann.sum(), T.sum(1), (B[lv] & ann).sum())
            np.testing.assert_array_equal(d["count"], k[d.index])
            np.testing.assert_allclose(d.p, p[d.index], rtol=1e-12)
            np.testing.assert_allclose(d.p_adjust, false_discovery_control(d.p.to_numpy()), rtol=1e-12)

    def test_planted_term_and_hit_rules(self):
        rng = np.random.default_rng(1)
        T = np.zeros((20, 1000), np.float32)
        for t in range(20):
            T[t, rng.choice(1000, 30, replace=False)] = 1
        Z = rng.random((2, 1000)) * 0.1
        Z[0, np.flatnonzero(T[7])[:20]] += 5            # term 7 planted in LV 0
        o = cev.ora(cev.top_genes(Z, 25), sparse.csr_matrix(T))
        hits = cev.ora_hits(o, 0.05, 3)
        per = cev.hits_per_lv(hits, 2)
        self.assertEqual(per.best_term[0], 7)
        self.assertTrue(per.mutual[0])
        self.assertGreater(per.best_nlp[0], 10)
        self.assertTrue((hits["count"] >= 3).all())
        self.assertEqual(len(cev.ora_hits(o, 0.05, 21)), 0)   # overlap floor above the planted 20
        empty = cev.hits_per_lv(o[o.p_adjust < -1], 2)
        self.assertEqual(empty.n_terms.tolist(), [0, 0])
        self.assertEqual(empty.best_term.tolist(), [-1, -1])

    def test_term_jaccard(self):
        H = sparse.csr_matrix(np.array([[1, 1, 0], [1, 0, 0], [0, 0, 0], [0, 0, 1]], dtype=np.float32))
        d = cev.term_jaccard(H, np.array([0, 1, 2, 3]), np.array([0, 0, 0, 1]), 2)
        self.assertAlmostEqual(d.jaccard[0], 0.5)       # LVs 0 and 1; the unannotated LV 2 is left out
        self.assertAlmostEqual(d.annotated[0], 2 / 3)
        self.assertAlmostEqual(d["shared"][0], 2 / 3)
        self.assertTrue(np.isnan(d.jaccard[1]))         # one annotated member: no pair

    def test_gene_property_tests(self):
        rng = np.random.default_rng(2)
        M = rng.gamma(1, 1, (6, 400)) * (rng.random((6, 400)) < 0.3)
        y, g = rng.normal(size=400), rng.normal(size=400)
        y[:5] = np.nan
        M[5] = 0
        M[5, 10:15] = 1                                 # 5 positive genes: below min_n for the nonzero tests
        r, p = cev.gene_property_tests(M, y, g)
        for j, (prop, nz) in enumerate([(y, False), (g, False), (y, True), (g, True)]):
            for i in range(5):
                m = np.isfinite(prop) & ((M[i] > 0) | (not nz))
                er, ep = pearsonr(M[i, m], prop[m])
                self.assertAlmostEqual(r[i, j], er, places=10)
                self.assertAlmostEqual(p[i, j], ep, places=10)
        self.assertTrue(np.isnan(r[5, 2:]).all())
        r = rng.normal(0, 0.01, (50, 4))
        r[0, 1], r[1, 1] = 0.9, 0.15                    # only LV 0 clears |r| >= 0.2
        flag = cev.gene_flag(r, np.full((50, 4), 1e-9))
        self.assertEqual(np.flatnonzero(flag).tolist(), [0])


class GseaTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(HERE.parent))
        cls.gsea = load("gsea", HERE.parent / "gsea.py")

    def test_strong_at_the_p_value_floor(self):
        # fgsea never returns p < eps (= strong_p): a floored hit is strong, and best is capped for every method
        p = np.array([[1e-10, .5], [1e-30, .5], [1e-9, .5], [1e-30, .5]])
        hit = np.array([[1, 0], [1, 0], [1, 0], [0, 0]], dtype=bool)
        strong, best = self.gsea.strong_and_best(self.gsea.Method(p, hit), 1e-10)
        self.assertEqual(strong.tolist(), [True, True, False, False])
        np.testing.assert_allclose(best, [10, 10, 9, 0])

    def test_terms_round_trip(self):
        T = sparse.csr_matrix(np.array([[1, 1, 0, 1], [0, 0, 1, 1]], dtype=np.float32))
        with tempfile.TemporaryDirectory() as d:
            Path(d, "in").mkdir()
            self.gsea.save_matrix(Path(d, "in"), np.arange(8, dtype=np.float32).reshape(2, 4),
                                  pd.DataFrame({"group": ["x", "y"], "lv": ["a", "b"]}), list("wxyz"),
                                  {"bp": (["T1", "T2"], T), "azimuth": (["T1", "T2"], T)})
            got = [l.rstrip("\n").split("\t") for l in open(Path(d, "in", "terms_bp.tsv"))]
            self.assertEqual(got, [["T1", "w", "x", "z"], ["T2", "y", "z"]])
            X = np.fromfile(Path(d, "in", "X.f32"), dtype="<f4").reshape(2, 4)
            np.testing.assert_array_equal(X, [[0, 1, 2, 3], [4, 5, 6, 7]])

    def test_method_from_gsea_bh_and_leading_edge_floor(self):
        p = np.array([[1e-6, 0.5, np.nan, 1e-5], [0.9, 0.8, 0.7, 0.6]])
        le = np.array([[5, 9, 0, 2], [5, 5, 5, 5]])
        m = self.gsea.Method.from_gsea(p, le, 0.05, 3)
        self.assertEqual(m.hit.tolist(), [[True, False, False, False], [False] * 4])   # term 3: p ok, leading edge 2
        self.assertEqual(m.p[0, 2], 1.0)                                               # NaN p = not tested

    def test_jaccard_and_spearman_rows(self):
        A = np.array([[True, True, False], [False, False, False]])
        B = np.array([[True, False, False], [False, False, False]])
        j = self.gsea.jaccard_pairs(A, B)
        self.assertAlmostEqual(j[0], 0.5)
        self.assertTrue(np.isnan(j[1]))
        x = np.random.default_rng(0).random((3, 50))
        y = x + np.random.default_rng(1).random((3, 50))
        from scipy.stats import spearmanr
        for i in range(3):
            self.assertAlmostEqual(self.gsea.spearman_rows(x, y)[i], spearmanr(x[i], y[i])[0], places=10)


if __name__ == "__main__":
    unittest.main()
