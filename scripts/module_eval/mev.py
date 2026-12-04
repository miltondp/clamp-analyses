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


def z_both(X, cutoff, genes):
    """The paper's ica_zscore rule: both tails in one module (published reference only)."""
    return [list(genes[(x < -x.std() * cutoff) | (x > x.std() * cutoff)]) for x in X.T]


def module_group(knownmodules):
    """Known-module definition group used for the paper's weights: minimal, strict, or interconnected (ap/mcl/tc)."""
    return knownmodules if knownmodules in ("minimal", "strict") else "interconnected"


def train_test(scores, params, score):
    """The paper's protocol (NB1 score_method). scores: one row per method x dataset x knownmodules x setting,
    with columns method, dataset, regnet, knownmodules, *params and score; row order breaks ties (first max).
    Training: best setting on the dataset itself. Test: the setting best on another dataset with a different
    regnet and the same known-module definition, scored on this one. Returns one row per (method, split,
    dataset, reference, knownmodules) with the chosen params and the score."""
    out = []
    keys = ["method", "dataset", "knownmodules"]
    groups = {k: g for k, g in scores.groupby(keys, sort=False)}
    for (method, ds, km), g_oi in groups.items():
        regnet = g_oi["regnet"].iloc[0]
        for (m2, ds_or, km2), g_or in groups.items():
            if m2 != method or km2 != km:
                continue
            if ds_or == ds:
                split = "training"
            elif g_or["regnet"].iloc[0] != regnet:
                split = "test"
            else:
                continue
            best = g_or.loc[g_or[score].idxmax(), params]
            hit = g_oi[(g_oi[params] == best.values).all(axis=1)]
            assert len(hit) >= 1, f"{method} {ds}: setting {best.to_dict()} not found"
            row = hit.loc[hit[score].idxmax()]
            out.append({"method": method, "split": split, "dataset": ds, "reference": ds_or, "knownmodules": km,
                        **{p: row[p] for p in params}, score: row[score],
                        **{c: row[c] for c in scores.columns if c not in (*keys, "regnet", *params, score)}})
    return pd.DataFrame(out)


def weighted(pairs, score="score"):
    """Weighted mean per method and split: each module-definition group gets 1/3, split evenly within it
    (the paper's add_weights, over the pairs of one split)."""
    rows = []
    for (method, split), g in pairs.groupby(["method", "split"], sort=False):
        grp = g["knownmodules"].map(module_group)
        w = 1 / grp.map(grp.value_counts()) / grp.nunique()
        rows.append({"method": method, "split": split, score: float(np.average(g[score], weights=w))})
    return pd.DataFrame(rows)
