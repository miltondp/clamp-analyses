"""Saelens et al. 2018 module-detection benchmark: LV-to-module adapter and the paper's training/test summary.

Pure functions (numpy / pandas / scipy only); the framework-dependent scoring lives in run.py.
"""
import numpy as np
import pandas as pd
from scipy.stats import skew


def orient(X):
    """Flip each column (LV) so its heavier tail is positive."""
    return X * np.where(skew(X, axis=0) < 0, -1, 1)


def z_pos(X, cutoff, genes):
    """One module per LV: genes above cutoff x the LV's std (the paper's z rule, positive tail only)."""
    return [list(genes[x > x.std() * cutoff]) for x in X.T]


def module_group(knownmodules):
    """Known-module definition group used for the paper's weights: minimal, strict, or interconnected (ap/mcl/tc)."""
    return knownmodules if knownmodules in ("minimal", "strict") else "interconnected"


def organism(dataset):
    """The paper's dataset organism: synthetic datasets form one group, real ones go by prefix (ecoli, yeast, human)."""
    return "synth" if dataset.startswith("synth") else dataset.split("_")[0]


def data_class(dataset):
    """Summary class: synth, human, or ecoli_yeast (training/test never crosses synthetic and real)."""
    return organism(dataset) if organism(dataset) in ("synth", "human") else "ecoli_yeast"


def train_test(scores, params, score):
    """The paper's protocol (NB1 score_method + the testscores_ filter). scores: one row per method x dataset x
    regnet x knownmodules x setting, with columns method, dataset, regnet, knownmodules, *params and score; row
    order breaks ties (first max). Training: best setting on the same dataset and gold standard. Test: the setting
    best on a dataset whose network is from another organism (regnet prefix), with the same known-module definition
    unless exactly one side is human; synthetic and real datasets are never paired. Returns one row per (method,
    split, dataset, regnet, reference, reference regnet, knownmodules) with the chosen params and the score."""
    out = []
    keys = ["method", "dataset", "regnet", "knownmodules"]
    groups = {k: g for k, g in scores.groupby(keys, sort=False)}
    for (method, ds, rn, km), g_oi in groups.items():
        org = organism(ds)
        for (m2, ds_or, rn_or, km2), g_or in groups.items():
            if m2 != method:
                continue
            org_or = organism(ds_or)
            cross_synth = (org == "synth") != (org_or == "synth")
            same_net_organism = organism(rn) == organism(rn_or)
            km_mismatch = km2 != km and (org == "human") == (org_or == "human")
            if (ds_or, rn_or, km2) == (ds, rn, km):
                split = "training"
            elif cross_synth or same_net_organism or km_mismatch:
                continue
            else:
                split = "test"
            best = g_or.loc[g_or[score].idxmax(), params]
            hit = g_oi[(g_oi[params] == best.values).all(axis=1)]
            assert len(hit) >= 1, f"{method} {ds}: setting {best.to_dict()} not found"
            row = hit.loc[hit[score].idxmax()]
            out.append({"method": method, "split": split, "dataset": ds, "regnet": rn, "reference": ds_or,
                        "reference_regnet": rn_or, "knownmodules": km, **{p: row[p] for p in params},
                        score: row[score],
                        **{c: row[c] for c in scores.columns if c not in (*keys, *params, score)}})
    return pd.DataFrame(out)


def weighted(pairs):
    """Weighted mean per method, split and class (the paper's add_weights): within each dataset organism, each
    module-definition group gets an equal share, split evenly over its pairs; each organism weighs the same."""
    rows = []
    pairs = pairs.assign(organism=pairs["dataset"].map(organism), **{"class": pairs["dataset"].map(data_class)})
    for (method, split, cls), g in pairs.groupby(["method", "split", "class"], sort=False):
        grp = g["organism"] + "|" + g["knownmodules"].map(module_group)
        n_grp = g["organism"].map(grp.groupby(g["organism"]).nunique())
        w = 1 / grp.map(grp.value_counts()) / n_grp
        rows.append({"method": method, "split": split, "class": cls,
                     "score": float(np.average(g["score"], weights=w))})
    return pd.DataFrame(rows)
