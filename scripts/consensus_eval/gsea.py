#!/usr/bin/env python
"""fgsea vs ORA (PLAN 2.3, GSEA half). Subcommands: bench-input, shortlist-input, bench, shortlist.
The fits are scripts/consensus_eval/fgsea.R; ORA is cev.ora, scored on the same LVs, terms and universe."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "archs4/crispercas"))
import cev  # noqa: E402
import run  # noqa: E402

DBS = ["bp", "azimuth"]


def write_terms(terms, out):
    for db in DBS:
        names, T = terms[db]
        with open(Path(out) / f"terms_{db}.tsv", "w") as f:
            for i, t in enumerate(names):
                f.write("\t".join([t, *GENES[T.indices[T.indptr[i]:T.indptr[i + 1]]]]) + "\n")


GENES = None


def save_matrix(out, X, meta, genes, terms):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    X.astype("<f4").tofile(out / "X.f32")          # LVs in rows, as fgsea.R reads it back by column
    meta.to_csv(out / "lvs.csv", index=False)
    (out / "genes.txt").write_text("\n".join(genes) + "\n")
    global GENES
    GENES = np.asarray(genes, dtype=object)
    write_terms(terms, out)


def bench_input_main(args):
    """LVs of the benchmark: shuffled-null, RBH pairs, planted terms and hub-removed single-gene LVs."""
    ap = argparse.ArgumentParser(prog="gsea.py bench-input")
    ap.add_argument("--z-cache", required=True)
    ap.add_argument("--flags", required=True)
    ap.add_argument("--terms", required=True)
    ap.add_argument("--best-hits", required=True)
    ap.add_argument("--null-json", required=True)
    ap.add_argument("--cfg", required=True, help="JSON eval.bio.gsea config")
    ap.add_argument("--single-gene", type=float, required=True)
    ap.add_argument("--reproducible-cos", type=float, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    cfg = json.loads(a.cfg)
    rng = np.random.default_rng(cfg["seed"])
    pool, terms = cev.load_pool(a.z_cache, a.flags), run.load_terms(a.terms)
    h = np.load(a.best_hits, allow_pickle=True)
    assert (h["models"] == pool.models).all() and (h["lvs"] == pool.lvs).all()
    thr = json.loads(Path(a.null_json).read_text())["jac_null"]["threshold"]
    recip = cev.reciprocal(h["arg"], pool.models, list(h["runs"]))
    ok = cev.hit_stages(h["hits"], recip, h["jac"], a.reproducible_cos, thr)["cos_reciprocal_jaccard"]
    i, j = np.nonzero(ok)
    pairs = np.unique(np.sort(np.column_stack([i, h["arg"][i, j]]), axis=1), axis=0)
    single = cev.top1_share(pool.X) > a.single_gene
    both = single[pairs[:, 0]].astype(int) + single[pairs[:, 1]]
    half = cfg["n_pairs"] // 2
    pick = np.concatenate([rng.choice(np.flatnonzero(both == 2), half, replace=False),
                           rng.choice(np.flatnonzero(both == 0), cfg["n_pairs"] - half, replace=False)])
    rows, recs = [], []

    def add(X, group, lv, **kw):
        rows.append(X)
        recs.append({"group": group, "lv": lv, "seed_rep": 0, **kw})

    for k, p in enumerate(pairs[pick]):
        for side, r in zip("ab", p):
            add(pool.X[r], "pair", f"p{k}{side}", pair=k, side=side, single=bool(single[r]), source=pool.keys[r])
    for k, r in enumerate(rng.choice(len(pool.lvs), cfg["n_null"], replace=False)):
        add(rng.permuted(pool.X[r]), "shuffled", f"shuffled{k}", single=bool(single[r]), source=pool.keys[r])
    names, T = terms["bp"]
    size = np.diff(T.indptr)
    elig = np.flatnonzero((size >= cfg["planted_size"][0]) & (size <= cfg["planted_size"][1]))
    multi = np.flatnonzero(~single)
    for k, t in enumerate(rng.choice(elig, cfg["n_planted"], replace=False)):
        base = rng.permuted(pool.X[rng.choice(multi)])   # gene-shuffled multi-gene LV, kept for every strength
        g = T.indices[T.indptr[t]:T.indptr[t + 1]]
        for pattern in ("top", "spread"):
            for f in cfg["strengths"]:
                v, n = base.copy(), int(np.ceil(f * len(g)))
                genes = rng.choice(g, n, replace=False)
                order = np.argsort(-v, kind="stable")
                n_rank = min(cfg["top_n"], int((v > 0).sum())) if pattern == "top" else int((v > 0).sum())
                spots = order[rng.choice(n_rank, min(n, n_rank), replace=False)]
                for s, x in zip(spots, genes):           # swap, so the loading values do not change
                    v[s], v[x] = v[x], v[s]
                add(v, "planted", f"plant{k}_{pattern}_{f:g}", planted_term=t, pattern=pattern, strength=f,
                    single=False, source=names[t])
    hub = rng.choice(np.flatnonzero(single), cfg["n_hub"], replace=False)
    for k, r in enumerate(hub):
        v = pool.X[r].copy()
        add(v.copy(), "hub", f"hub{k}_kept", pair=k, side="kept", single=True, source=pool.keys[r])
        v[np.argmax(v)] = 0
        add(v, "hub", f"hub{k}_removed", pair=k, side="removed", single=True, source=pool.keys[r])
    meta = pd.DataFrame(recs)
    pair_rows = np.flatnonzero((meta.group == "pair").to_numpy())
    meta.loc[rng.choice(pair_rows, cfg["n_seed"], replace=False), "seed_rep"] = 1
    save_matrix(a.out, np.asarray(rows, dtype=np.float32), meta, list(pool.genes), terms)
    print(meta.groupby("group").size().to_string())


def shortlist_input_main(args):
    """Distinct consensus LVs of the shortlist/reference sets (identical member sets stored once)."""
    ap = argparse.ArgumentParser(prog="gsea.py shortlist-input")
    ap.add_argument("--sets-root", required=True)
    ap.add_argument("--sets", nargs="+", required=True)
    ap.add_argument("--z-cache", required=True)
    ap.add_argument("--terms", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    terms, seen, rows, recs = run.load_terms(a.terms), {}, [], []
    genes = cev.load_cache(a.z_cache)[3]
    for s in a.sets:
        Z, lvs, members, _ = run.read_set(Path(a.sets_root) / s / "full")
        key = members.assign(k=cev.lv_keys(members.model, members.LV)).groupby("metaLV").k.apply(lambda x: ";".join(sorted(x)))
        for c, m in enumerate(lvs.metaLV):
            k = key[m]
            if k not in seen:
                seen[k] = len(rows)
                rows.append(Z[:, c])
                recs.append({"group": "shortlist", "lv": f"u{len(recs)}", "seed_rep": 0})
            assert np.allclose(rows[seen[k]], Z[:, c], rtol=1e-6), f"{s} {m}: same members as another set, different loadings"
        pd.DataFrame({"metaLV": lvs.metaLV, "u": [seen[key[m]] for m in lvs.metaLV]}).to_csv(
            Path(a.out).parent / f"map_{s}.csv", index=False)
    save_matrix(a.out, np.asarray(rows, dtype=np.float32), pd.DataFrame(recs), list(genes), terms)
    print(f"{len(rows)} distinct LVs of {len(a.sets)} sets")


# ------------------------------------------------------------
# Scoring
# ------------------------------------------------------------

def load_gsea(d, n_lvs, terms, rows=None):
    """{db: (p, leading-edge size)} as LV x term arrays, NaN p (no test) kept."""
    out = {}
    for db in DBS:
        n = len(terms[db][0])
        p = np.fromfile(Path(d) / f"{db}_p.f64", dtype="<f8").reshape(-1, n)
        le = np.fromfile(Path(d) / f"{db}_le.i32", dtype="<i4").reshape(-1, n)
        assert len(p) == (n_lvs if rows is None else rows), (len(p), n_lvs, rows)
        out[db] = (p, le)
    return out


def bh_rows(p):
    """BH within each row over its non-NaN entries."""
    out = np.full(p.shape, np.nan)
    for i, row in enumerate(p):
        ok = np.isfinite(row)
        if ok.any():
            out[i, ok] = cev.bh(row[ok])
    return out


class Method:
    """p (LV x term, 1 where untested) and hits (boolean) of one method on a set of LVs, one database."""

    def __init__(self, p, hit):
        self.p, self.hit = np.nan_to_num(p, nan=1.0), hit

    @classmethod
    def from_gsea(cls, p, le, fdr, min_count):
        adj = bh_rows(p)
        return cls(p, (np.nan_to_num(adj, nan=1.0) < fdr) & (le >= min_count))

    @classmethod
    def from_ora(cls, B, T, fdr, min_count):
        o = cev.ora(B, T)
        p, hit = np.ones((len(B), T.shape[0])), np.zeros((len(B), T.shape[0]), bool)
        p[o.lv, o.term] = o.p
        h = cev.ora_hits(o, fdr, min_count)
        hit[h.lv, h.term] = True
        return cls(p, hit)


def spearman_rows(A, B):
    """Spearman of each row of A with the same row of B (rows of constant rank give NaN)."""
    ra, rb = (pd.DataFrame(x).rank(axis=1).to_numpy() for x in (A, B))
    ra, rb = ra - ra.mean(1, keepdims=True), rb - rb.mean(1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (ra * rb).sum(1) / np.sqrt((ra ** 2).sum(1) * (rb ** 2).sum(1))


def jaccard_pairs(A, B):
    inter, union = (A & B).sum(1), (A | B).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(union > 0, inter / union, np.nan)


def bench_main(args):
    ap = argparse.ArgumentParser(prog="gsea.py bench")
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--terms", required=True)
    ap.add_argument("--fgsea", nargs="+", required=True, help="label=dir (label: {version}_{ranking}); rep-1 runs")
    ap.add_argument("--reps", nargs="*", default=[], help="label=dir of seed repeats (label: {version}_{ranking}_rep{r})")
    ap.add_argument("--cfg", required=True)
    ap.add_argument("--fdr", type=float, required=True)
    ap.add_argument("--min-count", type=int, required=True)
    ap.add_argument("--ora-top", type=int, nargs="+", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args(args)
    cfg, out = json.loads(a.cfg), Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    terms = run.load_terms(a.terms)
    meta = pd.read_csv(Path(a.input_dir) / "lvs.csv")
    assert set(meta.group) == {"pair", "shuffled", "planted", "hub"}, meta.group.unique()   # a group named "null" reads as NaN
    X = np.fromfile(Path(a.input_dir) / "X.f32", dtype="<f4").reshape(len(meta), -1)
    assert X.shape[1] == len(np.load(a.terms, allow_pickle=True)["genes"])
    dirs = dict(x.split("=", 1) for x in a.fgsea)
    gsea, rows_of = {}, {}
    for label, d in dirs.items():
        m = json.loads((Path(d) / "meta.json").read_text())
        g = meta.index.to_numpy() if m["groups"] == ["all"] or m["groups"] == "all" else \
            np.flatnonzero(meta.group.isin(m["groups"] if isinstance(m["groups"], list) else [m["groups"]]).to_numpy())
        rows_of[label] = g
        gsea[label] = load_gsea(d, len(meta), terms, len(g))
    cost = []
    for label, d in dirs.items():
        for db in DBS:
            t = pd.read_csv(Path(d) / f"{db}_time.csv")
            cost.append({"method": label, "db": db, "n_lvs": len(t), "median_s_per_lv": t.elapsed.median(),
                         "total_cpu_s": t.elapsed.sum()})
    pd.DataFrame(cost).to_csv(out / "cost.csv", index=False)

    def methods(db, rows):
        """{method: Method} for meta rows, fgsea labels only where all rows were run."""
        res = {}
        Bx = {n: cev.top_genes(X[rows], n) for n in a.ora_top}
        for n, B in Bx.items():
            res[f"ora{n}"] = Method.from_ora(B, terms[db][1], a.fdr, a.min_count)
        for label, g in gsea.items():
            if set(rows) <= set(rows_of[label]):
                pos = np.searchsorted(rows_of[label], rows)
                p, le = g[db]
                res[label] = Method.from_gsea(p[pos], le[pos], a.fdr, a.min_count)
        return res

    cal, rep, plant, hub = [], [], [], []
    for db in DBS:
        size = np.diff(terms[db][1].indptr)
        bins = [("all", np.ones(len(size), bool)), ("<30", size < 30), ("30-100", (size >= 30) & (size < 100)), (">=100", size >= 100)]
        nul = meta.index[meta.group == "shuffled"].to_numpy()
        ms = methods(db, nul)
        for name, m in ms.items():
            for st, mask in [("all", np.ones(len(nul), bool)), ("single", meta.single[nul].to_numpy(bool)), ("multi", ~meta.single[nul].to_numpy(bool))]:
                r = {"db": db, "method": name, "stratum": st, "n": int(mask.sum()),
                     "share_any_hit": m.hit[mask].any(1).mean(), "hits_per_lv": m.hit[mask].sum(1).mean()}
                for b, sel in bins:
                    r[f"p_lt_0.05_size_{b}"] = (m.p[mask][:, sel] < 0.05).mean()
                cal.append(r)
        pa, pb = (meta.index[(meta.group == "pair") & (meta.side == s)].to_numpy() for s in "ab")
        ma, mb = methods(db, pa), methods(db, pb)
        single = meta.single[pa].to_numpy(bool)
        for name in ma:
            A, B = ma[name], mb[name]
            Bm = {k: np.roll(v, 1, axis=0) for k, v in (("p", B.p), ("hit", B.hit))}   # mismatched partners
            sp = spearman_rows(-np.log10(np.maximum(A.p, 1e-300)), -np.log10(np.maximum(B.p, 1e-300)))
            spm = spearman_rows(-np.log10(np.maximum(A.p, 1e-300)), -np.log10(np.maximum(Bm["p"], 1e-300)))
            jc, jm = jaccard_pairs(A.hit, B.hit), jaccard_pairs(A.hit, Bm["hit"])
            for st, mask in [("all", np.ones(len(pa), bool)), ("single", single), ("multi", ~single)]:
                rep.append({"db": db, "method": name, "stratum": st, "n_pairs": int(mask.sum()),
                            "hits_per_lv": (A.hit[mask].sum(1).mean() + B.hit[mask].sum(1).mean()) / 2,
                            "share_lvs_annotated": (A.hit[mask].any(1).mean() + B.hit[mask].any(1).mean()) / 2,
                            "pairs_with_any_hit": np.isfinite(jc[mask]).mean(),
                            "jaccard_mean": np.nanmean(jc[mask]) if np.isfinite(jc[mask]).any() else np.nan,
                            "jaccard_mismatched": np.nanmean(jm[mask]) if np.isfinite(jm[mask]).any() else np.nan,
                            "spearman_mean": np.nanmean(sp[mask]), "spearman_mismatched": np.nanmean(spm[mask])})
        rows = meta.index[meta.group == "planted"].to_numpy()
        mp, pm = methods(db, rows), meta.loc[rows]
        if db == "bp":
            T = terms[db][1].tocsr()
            tt = pm.planted_term.to_numpy(int)
            shares = (T @ T[tt].T.tocsr()).T.toarray()            # LV x term: genes shared with the planted term
            for name, m in mp.items():
                ok = m.hit[np.arange(len(rows)), tt]
                false = (m.hit & (shares == 0)).sum(1)
                for (pat, f), idx in pm.groupby(["pattern", "strength"]).groups.items():
                    k = np.searchsorted(rows, np.asarray(idx))
                    plant.append({"method": name, "pattern": pat, "strength": f, "n": len(k),
                                  "power": ok[k].mean(), "false_hits_per_lv": false[k].mean(),
                                  "share_lvs_false_hit": (false[k] > 0).mean()})
        rk, rr = (meta.index[(meta.group == "hub") & (meta.side == s)].to_numpy() for s in ("kept", "removed"))
        mk, mr = methods(db, rk), methods(db, rr)
        for name in mk:
            K, Rm = mk[name].hit, mr[name].hit
            hub.append({"db": db, "method": name, "n": len(K), "hits_kept": K.sum(1).mean(), "hits_removed": Rm.sum(1).mean(),
                        "share_annotated_kept": K.any(1).mean(), "share_annotated_removed": Rm.any(1).mean(),
                        "jaccard": np.nanmean(jaccard_pairs(K, Rm)) if np.isfinite(jaccard_pairs(K, Rm)).any() else np.nan,
                        "share_lvs_hits_lost": (K.sum(1) > Rm.sum(1)).mean()})
    for name, df in [("calibration", cal), ("replicability", rep), ("planted", plant), ("hub", hub)]:
        pd.DataFrame(df).to_csv(out / f"{name}.csv", index=False)

    seeds = []
    if a.reps:
        seed_rows = meta.index[meta.seed_rep == 1].to_numpy()
        for label, g in gsea.items():
            pos = {i: k for k, i in enumerate(rows_of[label])}
            if not set(seed_rows) <= set(rows_of[label]):
                continue
            base = {}
            for db in DBS:
                p, le = g[db]
                base[db] = Method.from_gsea(p[[pos[i] for i in seed_rows]], le[[pos[i] for i in seed_rows]], a.fdr, a.min_count).hit
            for lab, d in (x.split("=", 1) for x in a.reps):
                if not lab.startswith(label + "_rep"):
                    continue
                gr = load_gsea(d, len(meta), terms, len(seed_rows))
                for db in DBS:
                    q, le = gr[db]
                    hit = Method.from_gsea(q, le, a.fdr, a.min_count).hit
                    jac = jaccard_pairs(base[db], hit)
                    seeds.append({"method": label, "rep": lab.rsplit("_rep", 1)[1], "db": db, "n_lvs": len(seed_rows),
                                  "mean_hit_jaccard": np.nanmean(jac) if np.isfinite(jac).any() else np.nan,
                                  "share_lvs_different_hits": (base[db] != hit).any(1).mean()})
        pd.DataFrame(seeds).to_csv(out / "seed_noise.csv", index=False)
    for f in ("calibration", "replicability", "planted", "hub", "cost"):
        print(f"\n== {f}\n{pd.read_csv(out / (f + '.csv')).to_string()}")


def strong_and_best(m, strong_p):
    """Per LV: has a hit with p <= strong_p, and the best hit's -log10 p capped at strong_p. The cap and the <=
    put ORA on the footing of fgsea, whose p-values are floored at eps (= strong_p)."""
    p = np.where(m.hit, m.p, 1.0)
    best = p.min(1)
    return best <= strong_p, -np.log10(np.clip(best, strong_p, 1))


def shortlist_main(args):
    """Per-set GSEA metrics: the shortlist sets, for each usable method."""
    ap = argparse.ArgumentParser(prog="gsea.py shortlist")
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--sets-root", required=True)
    ap.add_argument("--sets", nargs="+", required=True)
    ap.add_argument("--terms", required=True)
    ap.add_argument("--fgsea", nargs="+", required=True, help="method=dir")
    ap.add_argument("--fdr", type=float, required=True)
    ap.add_argument("--min-count", type=int, required=True)
    ap.add_argument("--ora-top", type=int, nargs="+", required=True)
    ap.add_argument("--single-gene", type=float, required=True)
    ap.add_argument("--strong-p", type=float, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    terms = run.load_terms(a.terms)
    meta = pd.read_csv(Path(a.input_dir) / "lvs.csv")
    X = np.fromfile(Path(a.input_dir) / "X.f32", dtype="<f4").reshape(len(meta), -1)
    methods = {f"ora{n}": None for n in a.ora_top}
    methods.update(dict(x.split("=", 1) for x in a.fgsea))
    for name, d in methods.items():   # fgsea returns p = eps for anything smaller: eps is the floor of every p below
        if d is not None:
            assert json.loads((Path(d) / "meta.json").read_text())["eps"] <= a.strong_p, f"{name}: eps above strong_p"
    rows = []
    maps = {s: pd.read_csv(Path(a.input_dir).parent / f"map_{s}.csv").u.to_numpy() for s in a.sets}
    for db in DBS:
        names, T = terms[db]
        for name, d in methods.items():
            if d is None:
                n = int(name[3:])
                m = Method.from_ora(cev.top_genes(X, n), T, a.fdr, a.min_count)
            else:
                g = load_gsea(d, len(meta), terms)
                m = Method.from_gsea(*g[db], a.fdr, a.min_count)
            strong, best = strong_and_best(m, a.strong_p)
            nt = m.hit.sum(1)
            single = cev.top1_share(X) > a.single_gene
            for s, u in maps.items():
                row = {"set": s, "db": db, "method": name, "n_lvs": len(u)}
                for st, mask in [("all", np.ones(len(u), bool)), ("single", single[u]), ("multi", ~single[u])]:
                    if mask.any():
                        b, k, g = best[u][mask], nt[u][mask], strong[u][mask]
                        row.update({f"annotated_{st}": (k > 0).mean(), f"best_capped_{st}": np.median(b),
                                    f"strong_{st}": g.mean(), f"yield_strong_{st}": int(g.sum())})
                rows.append(row)
    pd.DataFrame(rows).to_csv(a.out, index=False)


def main():
    commands = {"bench-input": bench_input_main, "shortlist-input": shortlist_input_main, "bench": bench_main,
                "shortlist": shortlist_main}
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=commands)
    args = parser.parse_args(sys.argv[1:2])
    commands[args.command](sys.argv[2:])


if __name__ == "__main__":
    main()
