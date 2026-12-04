#!/usr/bin/env python
"""Saelens et al. 2018 module-detection benchmark CLI (PLAN.md Phase 3). Subcommands: inputs, ica-paper, score,
published-check, summary. All but inputs need the module-eval env (framework code and Cython modules)."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import mev  # noqa: E402  (same directory as this script)

PUBLISHED = {"training": 13.631, "test": 13.040}  # ica_zscore, synthetic datasets (results/{training,test}scores_.tsv)


def dataset_conf(fw, ds):
    return json.load(open(Path(fw) / "conf/datasets" / f"{ds}.json"))


def inputs_main(args):
    """E.tsv (samples x genes) -> cpm_filt.csv (E, genes x samples) and norm.csv (per-gene z-score, sd ddof 1)."""
    ap = argparse.ArgumentParser(prog="run.py inputs")
    ap.add_argument("--framework", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--out-norm", required=True)
    ap.add_argument("--out-cpm", required=True)
    a = ap.parse_args(args)
    E = pd.read_csv(Path(a.framework) / dataset_conf(a.framework, a.dataset)["expression"], sep="\t", index_col=0).T
    assert E.notna().all().all() and (E.values >= 0).all(), "E must be finite and non-negative"
    sd = E.std(axis=1, ddof=1)
    assert (sd > 0).all(), f"{(sd == 0).sum()} constant genes"
    E.to_csv(a.out_cpm)
    E.sub(E.mean(axis=1), axis=0).div(sd, axis=0).to_csv(a.out_norm)
    print(f"{a.dataset}: {E.shape[0]} genes x {E.shape[1]} samples")


def load_framework(fw):
    sys.path.insert(0, str(Path(fw).resolve() / "lib"))
    global Modules, modevalscorer, test_enrichment, cal_faucodds
    from modulecontainers import Modules
    from modulescomparison import modevalscorer, test_enrichment, cal_faucodds


def ica_paper_main(args):
    """The paper's ICA (framework clustering._ica_fastica: sklearn FastICA defaults on standardized E, genes as
    observations); the sources (genes x K) are the loadings."""
    ap = argparse.ArgumentParser(prog="run.py ica-paper")
    ap.add_argument("--framework", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--k", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    sys.path.insert(0, str(Path(a.framework).resolve() / "lib"))
    from clustering import _ica_fastica
    E = pd.read_csv(Path(a.framework) / dataset_conf(a.framework, a.dataset)["expression"], sep="\t", index_col=0)
    S = _ica_fastica(E, a.k, a.seed)
    pd.DataFrame(S, index=E.columns, columns=[f"IC{i + 1}" for i in range(S.shape[1])]).to_csv(a.out)


def score_main(args):
    """Score one fit's Z (genes x LVs): sign-oriented positive z rule over the cutoff grid (plus the native
    both-tails rule if --z-both), for every known-module definition; the same for one gene-shuffled copy (null)."""
    ap = argparse.ArgumentParser(prog="run.py score")
    ap.add_argument("--framework", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--z", required=True)
    ap.add_argument("--cutoffs", type=float, nargs="+", required=True)
    ap.add_argument("--z-both", action="store_true")
    ap.add_argument("--null-seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(args)
    load_framework(a.framework)
    fw = Path(a.framework)
    conf = dataset_conf(fw, a.dataset)
    genes = np.array(pd.read_csv(fw / conf["expression"], sep="\t", index_col=0, nrows=1).columns)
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
            member = pd.DataFrame({i: pd.Series(1, index=list(m)) for i, m in enumerate(mods)}).reindex(genes)
            known[km] = (regnet, mods, bl, member.fillna(0).astype(int))

    perm = np.random.default_rng(a.null_seed).permutation(len(genes))
    rules = [("z_pos", mev.orient(X))] + ([("z_both", X)] if a.z_both else [])
    rows = []
    for null in (False, True):
        for rule, M in rules:
            M = M[perm] if null else M
            for c in a.cutoffs:
                mods = (mev.z_pos if rule == "z_pos" else mev.z_both)(M, c, genes)
                sizes = np.array([len(m) for m in mods])
                mods = Modules([m for m in mods if m])
                for km, (regnet, kmods, bl, member) in known.items():
                    f1 = modevalscorer(mods, kmods, bl)["F1rprr_permuted"]
                    m5 = mods.filter_size(5)
                    if len(m5):
                        _, q, odds = test_enrichment(m5, member)
                        odds = odds.copy()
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
    settings = {s["settingid"]: json.load(open(fw / s["method_location"]))["params"]
                for s in json.load(open(fw / "conf/settings/paramexplo/ica_zscore.json"))}
    p["dataset"] = p.settingid.str.rsplit("_", n=1).str[0]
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
                            params=["K", "cutoff"], score=metric)
        pairs.append(pr.rename(columns={metric: "score"}).assign(metric=metric))
        w = mev.weighted(pr, score=metric)
        med = pr.groupby(["method", "split"], sort=False)[["K", "cutoff", "n_mod5"]].median().add_prefix("median_")
        summ.append(w.set_index(["method", "split"]).join(med).reset_index().assign(metric=metric))
    pd.concat(pairs).to_csv(a.out_pairs, index=False)
    out = pd.concat(summ)
    out = out.assign(score=out.f1rprr.fillna(out.faucodds)).drop(columns=["f1rprr", "faucodds"])
    out = out.pivot_table(index="method", columns=["metric", "split"],
                          values=["score", "median_K", "median_cutoff", "median_n_mod5"])
    out.columns = ["_".join(c) for c in out.columns]
    out.sort_values("score_f1rprr_test", ascending=False).to_csv(a.out_summary)
    print(out.sort_values("score_f1rprr_test", ascending=False).round(3).to_string())


if __name__ == "__main__":
    cmd, rest = sys.argv[1], sys.argv[2:]
    {"inputs": inputs_main, "ica-paper": ica_paper_main, "score": score_main, "published-check": published_check_main,
     "summary": summary_main}[cmd](rest)
