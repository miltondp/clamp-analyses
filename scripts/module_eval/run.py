#!/usr/bin/env python
"""Saelens et al. 2018 module-detection benchmark CLI (PLAN.md Phase 3). Subcommands: inputs, ica-paper, score,
published-check, summary. All but inputs need the module-eval env (framework code and Cython modules)."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import mev  # same directory as this script

PUBLISHED = {"training": 13.631, "test": 13.040}  # ica_zscore, synthetic datasets (results/{training,test}scores_.tsv)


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
    assert E.notna().all().all() and (E.values >= 0).all(), "E must be finite and non-negative"
    sd = E.std(axis=1, ddof=1)
    assert (sd > 0).all(), f"{(sd == 0).sum()} constant genes"
    E.to_csv(a.out_cpm)
    E.sub(E.mean(axis=1), axis=0).div(sd, axis=0).to_csv(a.out_norm)
    print(f"{a.dataset}: {E.shape[0]} genes x {E.shape[1]} samples")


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
            known[km] = (regnet, mods, bl, mods.cal_membership(G=genes))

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
                for km, (regnet, kmods, bl, member) in known.items():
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


def published_check_main(args):
    """Gate: our train_test + weighted on the published ica_zscore per-setting scores give the paper's numbers."""
    ap = argparse.ArgumentParser(prog="run.py published-check")
    ap.add_argument("--framework", required=True)
    ap.add_argument("--datasets", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    fw = Path(a.framework)
    p = pd.read_csv(fw / "results/modeval_knownmodules/paramexplo/ica_zscore.tsv", sep="\t")
    conf = json.load(open(fw / "conf/settings/paramexplo/ica_zscore.json"))
    settings = {s["settingid"]: json.load(open(fw / s["method_location"]))["params"] for s in conf}
    p["dataset"] = p.settingid.map({s["settingid"]: s["dataset_name"] for s in conf})
    p = p[p.dataset.isin(a.datasets)].copy()
    p["K"] = p.settingid.map(lambda s: settings[s]["k"])
    p["cutoff"] = p.settingid.map(lambda s: settings[s]["stdcutoff"])
    p = p.rename(columns={"regnet_name": "regnet", "knownmodules_name": "knownmodules", "F1rprr_permuted": "score"})
    p["method"] = "ica_zscore"
    pairs = mev.train_test(p[["method", "dataset", "regnet", "knownmodules", "K", "cutoff", "score"]],
                           params=["K", "cutoff"], score="score")
    got = mev.weighted(pairs).set_index("split")["score"]
    lines = [f"{s}: ours {got[s]:.4f} published {PUBLISHED[s]:.3f}" for s in PUBLISHED]
    Path(a.out).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    assert all(abs(got[s] - PUBLISHED[s]) < 1e-3 for s in PUBLISHED), "published ica_zscore scores not reproduced"


def summary_main(args):
    """Per-pair and per-method training/test tables (F1rprr_permuted primary, F-aucodds secondary, each with its
    own parameter choice), for the real fits and their gene-shuffled nulls."""
    ap = argparse.ArgumentParser(prog="run.py summary")
    ap.add_argument("--scores", nargs="+", required=True, help="scores.csv files, .../{dataset}/{method}/k{K}_s{seed}/")
    ap.add_argument("--out-scores", required=True)
    ap.add_argument("--out-pairs", required=True)
    ap.add_argument("--out-summary", required=True)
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
        med = pr.groupby(["method", "split"], sort=False)[["K", "cutoff", "n_mod5"]].median().add_prefix("median_")
        summ.append(w.set_index(["method", "split"]).join(med).reset_index().assign(metric=metric))
    pd.concat(pairs).to_csv(a.out_pairs, index=False)
    out = pd.concat(summ).pivot_table(index="method", columns=["metric", "split"],
                          values=["score", "median_K", "median_cutoff", "median_n_mod5"])
    out.columns = ["_".join(c) for c in out.columns]
    out = out.sort_values("score_f1rprr_test", ascending=False)
    out.to_csv(a.out_summary)
    print(out.round(3).to_string())


if __name__ == "__main__":
    cmd, rest = sys.argv[1], sys.argv[2:]
    {"inputs": inputs_main, "ica-paper": ica_paper_main, "score": score_main, "published-check": published_check_main,
     "summary": summary_main}[cmd](rest)
