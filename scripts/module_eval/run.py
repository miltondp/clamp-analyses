#!/usr/bin/env python
"""Saelens et al. 2018 module-detection benchmark CLI (PLAN.md Phase 3). Subcommands: inputs, prior, ica-paper, score,
published-check, summary. All but inputs need the module-eval env (framework code, Cython modules, old pickles)."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import mev  # same directory as this script

PUBLISHED_PARAMS = {"ica_zscore": ["k", "stdcutoff"], "agglom": ["k", "linkage", "simdist_function"]}  # methodparamsoi


def dataset_conf(fw, ds):
    return json.load(open(Path(fw) / "conf/datasets" / f"{ds}.json"))


def read_expression(fw, ds, **kw):
    """The dataset's E.tsv (samples x genes)."""
    return pd.read_csv(Path(fw) / dataset_conf(fw, ds)["expression"], sep="\t", index_col=0, **kw)


def add_dataset_args(ap):
    ap.add_argument("--framework", required=True)
    ap.add_argument("--dataset", required=True)


def framework_lib(fw):
    """Put the framework's lib/ (and its Cython modules) on sys.path."""
    sys.path.insert(0, str(Path(fw).resolve() / "lib"))


def inputs_main(args):
    """E.tsv (samples x genes) -> cpm_filt.csv (E, genes x samples) and norm.csv (per-gene z-score, sd ddof 1)."""
    ap = argparse.ArgumentParser(prog="run.py inputs")
    add_dataset_args(ap)
    ap.add_argument("--out-norm", required=True)
    ap.add_argument("--out-cpm", required=True)
    a = ap.parse_args(args)
    E = read_expression(a.framework, a.dataset).T
    assert np.isfinite(E.values).all(), "E must be finite"  # CoGAPS needs E >= 0: see module_eval.skip
    sd = E.std(axis=1, ddof=1)
    assert (sd > 0).all(), f"{(sd == 0).sum()} constant genes"
    E.to_csv(a.out_cpm)
    E.sub(E.mean(axis=1), axis=0).div(sd, axis=0).to_csv(a.out_norm)
    print(f"{a.dataset}: {E.shape[0]} genes x {E.shape[1]} samples")


def prior_main(args):
    """The framework's gene sets for a dataset (gsets/{source}.pkl, genes x terms) as a gmt, a gene-shuffled copy
    (term sizes kept, gene labels permuted), and the terms as a membership matrix (genes x terms, terms covering
    < half the genes) that the z rule at cutoff 0.5 turns back into the terms themselves (reference "prior as modules")."""
    ap = argparse.ArgumentParser(prog="run.py prior")
    add_dataset_args(ap)
    ap.add_argument("--source", required=True)
    ap.add_argument("--shuffle-seed", type=int, required=True)
    ap.add_argument("--out-gmt", required=True)
    ap.add_argument("--out-shuf", required=True)
    ap.add_argument("--out-z", required=True)
    a = ap.parse_args(args)
    gs = pd.read_pickle(Path(a.framework) / f"data/{a.dataset}/gsets/{a.source}.pkl").astype(bool)
    assert set(gs.index) == set(read_expression(a.framework, a.dataset, nrows=1).columns), "prior genes differ"
    shuf = gs.set_axis(np.random.default_rng(a.shuffle_seed).permutation(gs.index.to_numpy()), axis=0)
    for m, out in ((gs, a.out_gmt), (shuf, a.out_shuf)):
        with open(out, "w") as f:
            for t in m.columns:
                f.write("\t".join([str(t).replace(":", "_"), "na", *m.index[m[t].to_numpy()]]) + "\n")
    gs.loc[:, gs.mean() < 0.5].astype(float).to_csv(a.out_z)
    print(f"{a.dataset} {a.source}: {gs.shape[1]} terms, median size {int(gs.sum().median())}")


def ica_paper_main(args):
    """The paper's ICA (framework clustering._ica_fastica: sklearn FastICA defaults on standardized E, genes as
    observations); the sources (genes x K) are the loadings."""
    ap = argparse.ArgumentParser(prog="run.py ica-paper")
    add_dataset_args(ap)
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    framework_lib(a.framework)
    from clustering import _ica_fastica
    E = read_expression(a.framework, a.dataset)
    S = _ica_fastica(E, a.k, a.seed)
    pd.DataFrame(S, index=E.columns, columns=[f"IC{i + 1}" for i in range(S.shape[1])]).to_csv(a.out)


def score_main(args):
    """Score one fit's Z (genes x LVs): sign-oriented positive z rule over the cutoff grid (plus the native
    both-tails rule if --z-both), for every known-module definition; the same for one gene-shuffled copy (null)."""
    ap = argparse.ArgumentParser(prog="run.py score")
    add_dataset_args(ap)
    ap.add_argument("--z", required=True)
    ap.add_argument("--cutoffs", type=float, nargs="+", required=True)
    ap.add_argument("--z-both", action="store_true")
    ap.add_argument("--null-seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    framework_lib(a.framework)
    from clustering import _ica_zscore
    from modulecontainers import Modules
    from modulescomparison import modevalscorer, test_enrichment, cal_faucodds
    fw = Path(a.framework)
    conf = dataset_conf(fw, a.dataset)
    genes = np.array(read_expression(fw, a.dataset, nrows=1).columns)
    Z = pd.read_csv(a.z, index_col=0)
    assert set(Z.index) == set(genes), "Z genes differ from the dataset genes"
    X = Z.loc[genes].to_numpy(dtype=float)
    assert np.isfinite(X).all()
    X = X[:, X.std(axis=0) > 0]  # flashier can return all-zero factors
    base = pd.read_csv(fw / "results/modeval_knownmodules/baseline.tsv", index_col=[0, 1, 2])
    known = {}
    for regnet, defs in conf["knownmodules"].items():
        for km, p in defs.items():
            mods = Modules(json.load(open(fw / p)))
            bl = {n: g.loc[(n, regnet, km)].to_dict() for n, g in base.groupby(level="baseline_name")}
            known[(regnet, km)] = (mods, bl, mods.cal_membership(G=genes))

    perm = np.random.default_rng(a.null_seed).permutation(len(genes))
    E_cols = pd.DataFrame(columns=genes)  # _ica_zscore only reads E.columns
    rules = [("z_pos", mev.orient(X), lambda M, c: mev.z_pos(M, c, genes))]
    if a.z_both:  # the paper's ica_zscore rule (both tails), with the framework's own code
        rules.append(("z_both", X, lambda M, c: _ica_zscore(E_cols, M, c)))
    rows = []
    for null in (False, True):
        for rule, M, extract in rules:
            M = M[perm] if null else M
            for c in a.cutoffs:
                mods = extract(M, c)
                sizes = np.array([len(m) for m in mods])
                mods = Modules([m for m in mods if m])
                m5 = mods.filter_size(5)
                for (regnet, km), (kmods, bl, member) in known.items():
                    f1 = modevalscorer(mods, kmods, bl)["F1rprr_permuted"]
                    if len(m5):  # F-aucodds as in the framework's modenrichevalscorer (no BHI)
                        _, q, odds = test_enrichment(m5, member)
                        odds.values[(q > 0.1).values] = 0
                        fa = cal_faucodds(odds)
                    else:
                        fa = 0.0
                    rows.append(dict(null=null, rule=rule, cutoff=c, knownmodules=km, regnet=regnet,
                                     f1rprr=f1, faucodds=fa, n_lvs=X.shape[1], n_mod5=int((sizes >= 5).sum()),
                                     med_size=float(np.median(sizes))))
    pd.DataFrame(rows).to_csv(a.out, index=False)


def published_scores(fw, method):
    """The paper's per-setting scores for one method, in its notebook's row order: known modules (F1rprr_permuted;
    synthetic, E. coli, yeast), then regulatory-circuit coverage (aucodds_permuted; human)."""
    conf = json.load(open(fw / f"conf/settings/paramexplo/{method}.json"))
    settings = {s["settingid"]: json.load(open(fw / s["method_location"]))["params"] for s in conf}
    km = pd.read_csv(fw / f"results/modeval_knownmodules/paramexplo/{method}.tsv", sep="\t").rename(
        columns={"regnet_name": "regnet", "knownmodules_name": "knownmodules", "F1rprr_permuted": "score"})
    cov = pd.read_csv(fw / f"results/modeval_coverage/paramexplo/{method}.tsv", sep="\t").rename(
        columns={"aucodds_permuted": "score"}).assign(regnet="regcircuit", knownmodules="regcircuit")
    p = pd.concat([km, cov], ignore_index=True)
    p["dataset"] = p.settingid.map({s["settingid"]: s["dataset_name"] for s in conf})
    for q in PUBLISHED_PARAMS[method]:
        p[q] = p.settingid.map(lambda s: settings[s][q])
    return p.assign(method=method)[["method", "dataset", "regnet", "knownmodules", *PUBLISHED_PARAMS[method], "score"]]


def published_check_main(args):
    """Gate: our train_test + weighted on the paper's per-setting scores give its training/test scores per class
    (results/{training,test}scores_.tsv). Then the same on the datasets we run (--restrict), as our reference."""
    ap = argparse.ArgumentParser(prog="run.py published-check")
    ap.add_argument("--framework", required=True)
    ap.add_argument("--restrict", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    fw = Path(a.framework)
    ref = []
    for split in ("training", "test"):
        t = pd.read_csv(fw / f"results/{split}scores_.tsv", sep="\t")
        t["class"] = t.datasetoi.map(mev.data_class)
        ref.append(t.groupby(["method", "class"]).apply(lambda x: np.average(x.score, weights=x.weight))
                   .rename("published").reset_index().assign(split=split))
    ref = pd.concat(ref)
    out = []
    for method in PUBLISHED_PARAMS:
        p = published_scores(fw, method)
        for scope, sub in (("all", p), ("restricted", p[p.dataset.isin(a.restrict)])):
            pairs = mev.train_test(sub, params=PUBLISHED_PARAMS[method], score="score")
            out.append(mev.weighted(pairs).assign(scope=scope, n_pairs=lambda w: w.apply(
                lambda r: ((pairs.split == r.split) & (pairs.dataset.map(mev.data_class) == r["class"])).sum(), axis=1)))
    out = pd.concat(out).merge(ref, on=["method", "class", "split"], how="left")
    out.loc[out.scope == "restricted", "published"] = np.nan
    out.to_csv(a.out, index=False)
    print(out.round(4).to_string(index=False))
    full = out[out.scope == "all"]
    assert full.published.notna().all() and len(full) == 2 * 3 * len(PUBLISHED_PARAMS), "missing published classes"
    assert (full.score - full.published).abs().max() < 1e-3, "published training/test scores not reproduced"


def summary_main(args):
    """Per-pair and per-method training/test tables (F1rprr_permuted primary, F-aucodds secondary, each with its
    own parameter choice), for the real fits and their gene-shuffled nulls."""
    ap = argparse.ArgumentParser(prog="run.py summary")
    ap.add_argument("--scores", nargs="+", required=True, help="scores.csv files, .../{dataset}/{method}/k{K}_s{seed}/")
    ap.add_argument("--out-scores", required=True)
    ap.add_argument("--out-pairs", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--out-prior-gain", required=True)
    ap.add_argument("--shuffled-suffix", required=True)
    a = ap.parse_args(args)
    parts = []
    for f in a.scores:
        run, method, ds = Path(f).parts[-2], Path(f).parts[-3], Path(f).parts[-4]
        k, seed = (int(x[1:]) for x in run.split("_"))
        parts.append(pd.read_csv(f).assign(dataset=ds, method=method, K=k, seed=seed))
    s = pd.concat(parts, ignore_index=True).sort_values(["method", "dataset", "K", "cutoff"], kind="stable")
    s.to_csv(a.out_scores, index=False)
    s["method"] = np.where(s.rule == "z_both", s.method + " (z_both)", s.method)
    s["method"] = np.where(s.null, "NULL " + s.method, s.method)
    pairs, summ = [], []
    for metric in ("f1rprr", "faucodds"):
        pr = mev.train_test(s[["method", "dataset", "regnet", "knownmodules", "K", "cutoff", metric, "n_mod5"]],
                            params=["K", "cutoff"], score=metric).rename(columns={metric: "score"})
        pairs.append(pr.assign(metric=metric))
        w = mev.weighted(pr)
        pr["class"] = pr.dataset.map(mev.data_class)
        med = pr.groupby(["method", "split", "class"], sort=False)[["K", "cutoff", "n_mod5"]].median().add_prefix(
            "median_")
        summ.append(w.set_index(["method", "split", "class"]).join(med).reset_index().assign(metric=metric))
    pd.concat(pairs).to_csv(a.out_pairs, index=False)
    out = pd.concat(summ).pivot_table(index=["class", "method"], columns=["metric", "split"],
                          values=["score", "median_K", "median_cutoff", "median_n_mod5"])
    out.columns = ["_".join(c) for c in out.columns]
    out = out.sort_values(["class", "score_f1rprr_test"], ascending=[True, False])
    out.to_csv(a.out_summary)
    print(out.round(3).to_string())
    # prior gain: each prior method vs its shuffled-prior self, and CLAMPfull vs CLAMPbase
    sc = out[[c for c in out.columns if c.startswith("score_")]]
    pairs = [(m[: -len(a.shuffled_suffix)], m) for m in sc.index.get_level_values("method")
             if m.endswith(a.shuffled_suffix) and not m.startswith("NULL ")] + [("CLAMPfull", "CLAMPbase")]
    gain = []
    for cls in sc.index.get_level_values("class").unique():
        for m, ref in pairs:
            if (cls, m) in sc.index and (cls, ref) in sc.index:
                gain.append(pd.concat([sc.loc[(cls, m)] - sc.loc[(cls, ref)], sc.loc[(cls, m)].add_prefix("method_"),
                                       sc.loc[(cls, ref)].add_prefix("ref_")]).rename((cls, m, ref)))
    gain = pd.DataFrame(gain).rename_axis(["class", "method", "reference"])
    gain.to_csv(a.out_prior_gain)
    print(gain.filter(like="score_f1rprr").round(3).to_string())


if __name__ == "__main__":
    cmd, rest = sys.argv[1], sys.argv[2:]
    {"inputs": inputs_main, "prior": prior_main, "ica-paper": ica_paper_main, "score": score_main, "published-check": published_check_main,
     "summary": summary_main}[cmd](rest)
