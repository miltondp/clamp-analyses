import itertools
import json
import math
import random
import re

# Evaluation of consensus LVs (metaLVs) and ensemble clustering (rule prefix cev_).
# Included after consensus.smk / archs4_crispercas.smk: reuses A4_METALV_MODELS and con_ref.
# All outputs live under consensus_eval.root, never in the canonical/stability model
# folders (see the completeness gating in archs4_canonical.smk).

CEV_CFG = config["consensus_eval"]
CEV_RES = CEV_CFG["resources"]
CEV_A4_CFG = CEV_CFG["compendia"]["archs4"]
CEV_A4 = f"{CEV_CFG['root']}/archs4"
CEV_A4_RUNS = f"{CEV_A4}/runs"
CEV_NB = os.path.join(REPO_ROOT, CEV_CFG["notebooks"])
CEV_A4_REF = con_ref("archs4")
CEV_A4_REF_DIR = CEV_A4_CFG["reference_dir"].format(model=CEV_A4_REF)
CEV_REPRO = CEV_CFG["reproduce"]
CEV_EVAL = CEV_CFG["eval"]
# ancient(): editing the code must not rerun the area; after a logic change, rerun with --forcerun <rule>.
CEV_SCRIPT = ancient("scripts/consensus_eval/run.py")
CEV_LIB = ancient("scripts/consensus_eval/cev.py")
CEV_METALV_SCRIPT = "scripts/archs4/crispercas/cluster_metalv.py"
assert all(v["linkage"] == "complete" for v in CEV_REPRO.values()), "cluster_metalv.py only does complete linkage"


def cev_grid_name(prefix, p):
    """{prefix}_{linkage}_{dist initial}{min_<dist>}_f{min_frac}_r{noise_r2}_{combine}, e.g. hier_complete_c050_f04_r015_median."""
    name = (f"{prefix}_{p['linkage']}_{p['dist'][0]}{round(p['min_' + p['dist']] * 100):03d}"
            f"_f{round(p['min_frac'] * 10):02d}_r{round(p['noise_r2'] * 100):03d}_{p['combine']}")
    assert round(p["min_frac"] * 10) == p["min_frac"] * 10, f"min_frac {p['min_frac']} does not fit the set name"
    return name


def cev_min_models(min_frac, n_runs):
    """As cev.resolve_min_models: ceil(min_frac x n_runs), rounded first so 0.3 x 10 gives 3."""
    return math.ceil(round(min_frac * n_runs, 9))


# Every hierarchical set: the frozen reproduce sets (absolute min_models) plus the grids (min_frac).
# dist picks the linkage: cos (1 - cosine of raw loadings) or jac (1 - top-gene Jaccard), cut at min_<dist>.
CEV_SETS = {s: {"dist": "cos", "linkage": v["linkage"], "min_cos": v["min_cos"], "min_models": v["min_models"],
                "noise_r2": v["noise_r2"], "combine": "median"} for s, v in CEV_REPRO.items()}
CEV_GRID_SETS = {}   # grid sets only: these get split-half / LORO / null subsets (PLAN 2.4)
for _prefix, _grids in CEV_CFG["grids"].items():
    for _grid in (_grids if isinstance(_grids, list) else [_grids]):
        for _vals in itertools.product(*_grid.values()):
            _p = dict(zip(_grid, _vals))
            _name = cev_grid_name(_prefix, _p)
            assert _name not in CEV_SETS, f"duplicate set name {_name}"
            CEV_SETS[_name] = CEV_GRID_SETS[_name] = _p
# Set-definition columns of metrics.csv (meta.json keys), in first-seen order: they lead headline.csv.
CEV_SET_PARAMS = ["set", "subset", *dict.fromkeys(k for v in CEV_SETS.values() for k in v), "min_models_resolved"]
CEV_A4_R2 = sorted({str(v["noise_r2"]) for v in CEV_SETS.values()} | {str(CEV_EVAL["pool_r2"])})
# Reference (cluster_metalv.py) output each set is checked against: the reproduce sets and their grid twins
# (same cosine cut, linkage, r2 and min_frac x 10 runs = min_models).
CEV_CHECK_REF = {s: s for s in CEV_REPRO}
for _r, _v in CEV_REPRO.items():
    for _name, _p in CEV_GRID_SETS.items():
        if ((_p["dist"], _p["linkage"], _p.get("min_cos"), _p["noise_r2"], _p["combine"])
                == ("cos", _v["linkage"], _v["min_cos"], _v["noise_r2"], "median")
                and cev_min_models(_p["min_frac"], len(A4_METALV_MODELS)) == _v["min_models"]):
            CEV_CHECK_REF[_name] = _r


def cev_run_subsets(models, n_splits, seed, loro):
    """({subset: runs}, [(half a, half b)], [LORO subsets]). Halves: n_splits seeded draws of half the
    runs that contain models[0] (so half a and half b are never swapped copies of another split), plus
    the complement. Runs keep model order."""
    combos = [c for c in itertools.combinations(models, len(models) // 2) if models[0] in c]
    subsets, halves = {}, []
    for i, a in enumerate(random.Random(seed).sample(combos, n_splits)):
        halves.append((f"half{i}a", f"half{i}b"))
        subsets[f"half{i}a"] = list(a)
        subsets[f"half{i}b"] = [m for m in models if m not in a]
    loro_subsets = [f"loro_{m}" for m in models] if loro else []
    subsets.update({f"loro_{m}": [x for x in models if x != m] for m in models if loro})
    return subsets, halves, loro_subsets


CEV_SUBSET_RUNS, CEV_HALVES, CEV_LORO = cev_run_subsets(
    A4_METALV_MODELS, CEV_EVAL["split_half"]["n_splits"], CEV_EVAL["split_half"]["seed"], CEV_EVAL["loro"])
_gp = CEV_EVAL["nulls"]["gene_perm"]
CEV_GENEPERM = {f"geneperm{i}": _gp["seed"] + i for i in range(_gp["n_perm"])}   # all runs, genes shuffled
# run.py pool selection of every non-full subset: --runs (split-half / LORO) or --gene-perm-seed (null)
CEV_SUBSET_POOL = {**{s: "--runs " + " ".join(r) for s, r in CEV_SUBSET_RUNS.items()},
                   **{s: f"--gene-perm-seed {seed}" for s, seed in CEV_GENEPERM.items()}}
CEV_SUBSETS = ["full", *CEV_SUBSET_POOL]


def cev_dendrogram(r2, dist, linkage):
    """r{r2}/{dist}_{linkage}: a linkage folder (and subset-set folder), relative to linkage/ or subsets/."""
    return f"r{r2}/{dist}_{linkage}"


def cev_set_dendrogram(set_name):
    p = CEV_SETS[set_name]
    return cev_dendrogram(p["noise_r2"], p["dist"], p["linkage"])


CEV_DENDRO_SETS = {}   # dendrogram -> {grid set name: definition}, the sets cev_subset_sets cuts from it
for _name, _p in CEV_GRID_SETS.items():
    CEV_DENDRO_SETS.setdefault(cev_set_dendrogram(_name), {})[_name] = _p


# ============================================================
# Step 0: export Z / summary / manifest from the saved fits
# ============================================================

rule cev_export_run:
    input:
        rds=ancient(lambda wc: CEV_A4_CFG["rds"].format(seed=wc.model[1:])),
        md5=ancient(CEV_A4_CFG["md5"]),
        script="scripts/consensus_eval/export_run.R",
    output:
        z=f"{CEV_A4_RUNS}/{{model}}/Z.csv",
        summary=f"{CEV_A4_RUNS}/{{model}}/summary.csv",
        manifest=f"{CEV_A4_RUNS}/{{model}}/manifest.json",
    wildcard_constraints:
        model="|".join(A4_METALV_MODELS),
    params:
        out_dir=lambda wc, output: os.path.dirname(output.z),
    resources:
        mem_mb=CEV_RES["export"]["mem_mb"],
        runtime=CEV_RES["export"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "Rscript {input.script} --rds {input.rds} --model {wildcards.model} "
        "--md5-file {input.md5} --out-dir {params.out_dir}"


rule cev_export_check:
    """The reference-model export must equal the published model byte for byte."""
    input:
        z=f"{CEV_A4_RUNS}/{CEV_A4_REF}/Z.csv",
        summary=f"{CEV_A4_RUNS}/{CEV_A4_REF}/summary.csv",
        ref_z=ancient(f"{CEV_A4_REF_DIR}/Z.csv"),
        ref_summary=ancient(f"{CEV_A4_REF_DIR}/summary.csv"),
    output:
        f"{CEV_A4}/checks/export_{CEV_A4_REF}.ok",
    shell:
        "cmp {input.z} {input.ref_z} && cmp {input.summary} {input.ref_summary} && "
        "echo '{CEV_A4_REF} Z.csv and summary.csv match {CEV_A4_REF_DIR}' > {output}"


# ============================================================
# Step 1: stage the LV cache and noise flags
# ============================================================

rule cev_zcache:
    """Stack the run Z.csv files in A4_METALV_MODELS order (decides tie-breaks and metaLV numbering)."""
    input:
        z=expand(rules.cev_export_run.output.z, model=A4_METALV_MODELS),
        script=CEV_METALV_SCRIPT,
    output:
        f"{CEV_A4}/Z_all.npz",
    resources:
        mem_mb=CEV_RES["zcache"]["mem_mb"],
        runtime=CEV_RES["zcache"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} cache --models {A4_METALV_MODELS} --z {input.z} --out {output}"


rule cev_zcache_check:
    """The cache must hold exactly the (model, LV) pairs of the legacy flags, all genes, no NaNs."""
    input:
        z=rules.cev_zcache.output,
        flags=ancient(CEV_A4_CFG["legacy_flags"]),
        script=CEV_SCRIPT,
    output:
        f"{CEV_A4}/checks/zcache.ok",
    resources:
        mem_mb=CEV_RES["check"]["mem_mb"],
        runtime=CEV_RES["check"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} zcache-check --z-cache {input.z} --flags {input.flags} "
        "--n-genes {CEV_A4_CFG[genes]} --out {output}"


rule cev_flags:
    """Re-threshold the legacy technical_joint (5-fold CV R2) at noise_r2; gene_flag is fixed."""
    input:
        legacy=ancient(CEV_A4_CFG["legacy_flags"]),
        script=CEV_SCRIPT,
    output:
        f"{CEV_A4}/noise/flags_r{{r2}}.csv",
    wildcard_constraints:
        r2="|".join(re.escape(r) for r in CEV_A4_R2),
    conda: "clamp-analyses"
    shell:
        "python {input.script} flags --legacy {input.legacy} --legacy-r2 {CEV_A4_CFG[legacy_flags_r2]} --r2 {wildcards.r2} --out {output}"


# ============================================================
# Step 2: reproduce the legacy consensus sets with cluster_metalv.py
# ============================================================

rule cev_reproduce_set:
    """Unchanged legacy clustering; the reference that the cev.py builder must match (PLAN 2.1)."""
    input:
        z=rules.cev_zcache.output,
        flags=lambda wc: f"{CEV_A4}/noise/flags_r{CEV_REPRO[wc.set]['noise_r2']}.csv",
        check=rules.cev_zcache_check.output,
        script=CEV_METALV_SCRIPT,
    output:
        metaz=f"{CEV_A4}/reproduce/{{set}}/metaZ.csv",
        summary=f"{CEV_A4}/reproduce/{{set}}/cluster_summary.csv",
        members=f"{CEV_A4}/reproduce/{{set}}/cluster_members.csv",
        all_lvs=f"{CEV_A4}/reproduce/{{set}}/all_lv_clusters.csv",
        counts=f"{CEV_A4}/reproduce/{{set}}/cluster_model_count_distribution.csv",
    log:
        f"{CEV_A4}/reproduce/{{set}}/cluster.log",
    params:
        out=lambda wc, output: os.path.dirname(output.metaz),
        min_cos=lambda wc: CEV_REPRO[wc.set]["min_cos"],
        min_models=lambda wc: CEV_REPRO[wc.set]["min_models"],
    wildcard_constraints:
        set="|".join(CEV_REPRO),
    resources:
        mem_mb=CEV_RES["set"]["mem_mb"],
        runtime=CEV_RES["set"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} cluster --z-cache {input.z} --flags {input.flags} "
        "--min-cos {params.min_cos} --min-models {params.min_models} --reference {CEV_A4_REF} "
        "--out-dir {params.out} > {log} 2>&1"


rule cev_reproduction:
    """Fails unless names match, max|dZ| < reproduce_tol and every metaLV has the legacy members."""
    input:
        metaz=rules.cev_reproduce_set.output.metaz,
        summary=rules.cev_reproduce_set.output.summary,
        external=lambda wc: ancient(CEV_REPRO[wc.set]["external"]),
        members=lambda wc: ancient(CEV_REPRO[wc.set]["members"]),
        script=CEV_SCRIPT,
    output:
        f"{CEV_A4}/report/reproduction/{{set}}.csv",
    log:
        f"{CEV_A4}/report/reproduction/{{set}}.log",
    wildcard_constraints:
        set="|".join(CEV_REPRO),
    resources:
        mem_mb=CEV_RES["check"]["mem_mb"],
        runtime=CEV_RES["check"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} reproduction --set {wildcards.set} --metaz {input.metaz} "
        "--summary {input.summary} --external {input.external} --members {input.members} "
        "--tol {CEV_CFG[reproduce_tol]} "
        "--out {output} > {log} 2>&1"


# ============================================================
# Step 3: hierarchical sets (cev.py builder) and computational metrics
# ============================================================

rule cev_linkage:
    """One dendrogram per (noise_r2, dist, linkage, subset), shared by every similarity / min_frac cut."""
    input:
        z=rules.cev_zcache.output,
        flags=f"{CEV_A4}/noise/flags_r{{r2}}.csv",
        check=rules.cev_zcache_check.output,
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        f"{CEV_A4}/linkage/r{{r2}}/{{dist}}_{{linkage}}/{{subset}}.npz",
    log:
        f"{CEV_A4}/linkage/r{{r2}}/{{dist}}_{{linkage}}/{{subset}}.log",
    params:
        pool=lambda wc: CEV_SUBSET_POOL.get(wc.subset, ""),
    wildcard_constraints:
        r2="|".join(re.escape(r) for r in CEV_A4_R2),
        dist="|".join(sorted({v["dist"] for v in CEV_SETS.values()})),
        linkage="|".join(sorted({v["linkage"] for v in CEV_SETS.values()})),
        subset="|".join(CEV_SUBSETS),
    threads: CEV_RES["linkage"]["threads"]
    resources:
        mem_mb=CEV_RES["linkage"]["mem_mb"],
        runtime=CEV_RES["linkage"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "OPENBLAS_NUM_THREADS={threads} OMP_NUM_THREADS={threads} python {input.script} linkage "
        "--z-cache {input.z} --flags {input.flags} --method {wildcards.linkage} --dist {wildcards.dist} "
        "--top-n {A4_CRISPERCAS_CFG[top_n]} {params.pool} --out {output} > {log} 2>&1"


rule cev_hier_set:
    input:
        z=rules.cev_zcache.output,
        flags=lambda wc: f"{CEV_A4}/noise/flags_r{CEV_SETS[wc.set]['noise_r2']}.csv",
        linkage=lambda wc: f"{CEV_A4}/linkage/{cev_set_dendrogram(wc.set)}/full.npz",
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        z=f"{CEV_A4}/sets/{{set}}/full/Z.npy",
        lvs=f"{CEV_A4}/sets/{{set}}/full/lvs.csv",
        members=f"{CEV_A4}/sets/{{set}}/full/members.csv",
        meta=f"{CEV_A4}/sets/{{set}}/full/meta.json",
    log:
        f"{CEV_A4}/sets/{{set}}/full/build.log",
    params:
        out=lambda wc, output: os.path.dirname(output.z),
        json=lambda wc: json.dumps(CEV_SETS[wc.set]),
    wildcard_constraints:
        set="|".join(CEV_SETS),
    resources:
        mem_mb=CEV_RES["set"]["mem_mb"],
        runtime=CEV_RES["set"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} hier-set --set {wildcards.set} --subset full "
        "--z-cache {input.z} --flags {input.flags} --linkage {input.linkage} "
        "--params '{params.json}' --out-dir {params.out} > {log} 2>&1"


rule cev_set_check:
    """cev.py builder on real data == unchanged cluster_metalv.py output (the reproduce sets and their grid twins)."""
    input:
        set=lambda wc: expand(rules.cev_hier_set.output, set=wc.set),
        reproduce=lambda wc: expand(rules.cev_reproduce_set.output, set=CEV_CHECK_REF[wc.set]),
        script=CEV_SCRIPT,
    output:
        f"{CEV_A4}/checks/set_{{set}}.ok",
    params:
        set_dir=lambda wc, input: os.path.dirname(input.set[0]),
        reproduce_dir=lambda wc, input: os.path.dirname(input.reproduce[0]),
    wildcard_constraints:
        set="|".join(CEV_CHECK_REF),
    resources:
        mem_mb=CEV_RES["check"]["mem_mb"],
        runtime=CEV_RES["check"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} set-check --set-dir {params.set_dir} --reproduce-dir {params.reproduce_dir} "
        "--out {output}"


rule cev_pool_hits:
    """Best hit of every evaluation-pool LV in each other run, its Jaccard null and the reproducible LVs."""
    input:
        z=rules.cev_zcache.output,
        flags=f"{CEV_A4}/noise/flags_r{{r2}}.csv",
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        hits=f"{CEV_A4}/pool/r{{r2}}/best_hits.npz",
        null=f"{CEV_A4}/pool/r{{r2}}/null.json",
    params:
        repro=CEV_EVAL["reproducible"],
    log:
        f"{CEV_A4}/pool/r{{r2}}/best_hits.log",
    wildcard_constraints:
        r2="|".join(re.escape(r) for r in CEV_A4_R2),
    threads: CEV_RES["eval"]["threads"]
    resources:
        mem_mb=CEV_RES["eval"]["mem_mb"],
        runtime=CEV_RES["eval"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "OPENBLAS_NUM_THREADS={threads} OMP_NUM_THREADS={threads} python {input.script} pool-hits "
        "--z-cache {input.z} --flags {input.flags} --top-n {A4_CRISPERCAS_CFG[top_n]} "
        "--reproducible-cos {params.repro[cos]} --reproducible-frac {params.repro[min_frac]} "
        "--jac-null-q {params.repro[jac_null_q]} --null-pairs {params.repro[null_pairs]} "
        "--null-seed {params.repro[null_seed]} --out {output.hits} --null-out {output.null} > {log} 2>&1"


rule cev_evaluate:
    input:
        set=lambda wc: expand(rules.cev_hier_set.output, set=wc.set),
        z=rules.cev_zcache.output,
        hits=f"{CEV_A4}/pool/r{CEV_EVAL['pool_r2']}/best_hits.npz",
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        metrics=f"{CEV_A4}/sets/{{set}}/eval/metrics.csv",
        per_cluster=f"{CEV_A4}/sets/{{set}}/eval/per_cluster.csv",
        coverage=f"{CEV_A4}/sets/{{set}}/eval/coverage.csv",
    log:
        f"{CEV_A4}/sets/{{set}}/eval/evaluate.log",
    params:
        set_dir=lambda wc, input: os.path.dirname(input.set[0]),
        out=lambda wc, output: os.path.dirname(output.metrics),
        thresholds=" ".join(str(t) for t in CEV_EVAL["cos_thresholds"]),
    wildcard_constraints:
        set="|".join(CEV_SETS),
    threads: CEV_RES["eval"]["threads"]
    resources:
        mem_mb=CEV_RES["eval"]["mem_mb"],
        runtime=CEV_RES["eval"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "OPENBLAS_NUM_THREADS={threads} OMP_NUM_THREADS={threads} python {input.script} evaluate "
        "--set-dir {params.set_dir} --z-cache {input.z} --best-hits {input.hits} "
        "--pool-r2 {CEV_EVAL[pool_r2]} --top-n {A4_CRISPERCAS_CFG[top_n]} --cos-thresholds {params.thresholds} "
        "--single-gene {CEV_EVAL[single_gene]} --out-dir {params.out} > {log} 2>&1"


# ============================================================
# Step 4: robustness (PLAN 2.4): split-half, LORO and nulls for the grid sets
# ============================================================

rule cev_subsets:
    """Provenance: the runs of every split-half / LORO subset and the gene-permutation seeds."""
    output:
        f"{CEV_A4}/report/subsets.json",
    run:
        with open(output[0], "w") as f:
            json.dump({"runs": CEV_SUBSET_RUNS, "gene_perm_seeds": CEV_GENEPERM}, f, indent=2)


rule cev_subset_sets:
    """Every grid set cut from one subset linkage, from one pool load (same builder as cev_hier_set)."""
    input:
        z=rules.cev_zcache.output,
        flags=f"{CEV_A4}/noise/flags_r{{r2}}.csv",
        linkage=f"{CEV_A4}/linkage/r{{r2}}/{{dist}}_{{linkage}}/{{subset}}.npz",
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        directory(f"{CEV_A4}/subsets/r{{r2}}/{{dist}}_{{linkage}}/{{subset}}"),
    log:
        f"{CEV_A4}/subsets/r{{r2}}/{{dist}}_{{linkage}}/{{subset}}.log",
    params:
        json=lambda wc: json.dumps(CEV_DENDRO_SETS[cev_dendrogram(wc.r2, wc.dist, wc.linkage)]),
        pool=lambda wc: CEV_SUBSET_POOL[wc.subset],
    wildcard_constraints:
        r2="|".join(re.escape(r) for r in CEV_A4_R2),
        subset="|".join(CEV_SUBSET_POOL),
    resources:
        mem_mb=CEV_RES["set"]["mem_mb"],
        runtime=CEV_RES["set"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} hier-sets --subset {wildcards.subset} --z-cache {input.z} --flags {input.flags} "
        "{params.pool} --linkage {input.linkage} --params '{params.json}' --out-dir {output} > {log} 2>&1"


rule cev_null_label:
    """Clusters spanning >= m runs at every grid cut of a full linkage, observed vs run labels shuffled."""
    input:
        linkage=f"{CEV_A4}/linkage/r{{r2}}/{{dist}}_{{linkage}}/full.npz",
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        f"{CEV_A4}/null/label_perm/r{{r2}}/{{dist}}_{{linkage}}.csv",
    log:
        f"{CEV_A4}/null/label_perm/r{{r2}}/{{dist}}_{{linkage}}.log",
    params:
        cuts=lambda wc: " ".join(str(c) for c in sorted({p[f"min_{wc.dist}"] for p in
                                                         CEV_DENDRO_SETS[cev_dendrogram(wc.r2, wc.dist, wc.linkage)].values()})),
        null=CEV_EVAL["nulls"]["label_perm"],
    wildcard_constraints:
        r2="|".join(re.escape(r) for r in CEV_A4_R2),
    resources:
        mem_mb=CEV_RES["check"]["mem_mb"],
        runtime=CEV_RES["check"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} label-null --linkage {input.linkage} --cuts {params.cuts} "
        "--n-perm {params.null[n_perm]} --seed {params.null[seed]} --out {output} > {log} 2>&1"


def cev_subset_dirs(set_name, subsets):
    """cev_subset_sets output folders holding set_name in each subset (one set folder per set inside)."""
    return [f"{CEV_A4}/subsets/{cev_set_dendrogram(set_name)}/{s}" for s in subsets]


def cev_set_dirs(wc, input_dirs):
    return " ".join(f"{d}/{wc.set}" for d in input_dirs)


rule cev_compare:
    """Split-half (Hungarian match of half a vs half b), LORO recovery and null counts of one grid set."""
    input:
        full=lambda wc: expand(rules.cev_hier_set.output, set=wc.set),
        half_a=lambda wc: cev_subset_dirs(wc.set, [a for a, _ in CEV_HALVES]),
        half_b=lambda wc: cev_subset_dirs(wc.set, [b for _, b in CEV_HALVES]),
        loro=lambda wc: cev_subset_dirs(wc.set, CEV_LORO),
        geneperm=lambda wc: cev_subset_dirs(wc.set, CEV_GENEPERM),
        label_null=lambda wc: f"{CEV_A4}/null/label_perm/{cev_set_dendrogram(wc.set)}.csv",
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        split_half=f"{CEV_A4}/sets/{{set}}/eval/split_half.csv",
        loro=f"{CEV_A4}/sets/{{set}}/eval/loro.csv",
        robust=f"{CEV_A4}/sets/{{set}}/eval/robust.csv",
    log:
        f"{CEV_A4}/sets/{{set}}/eval/compare.log",
    params:
        full=lambda wc, input: os.path.dirname(input.full[0]),
        half_a=lambda wc, input: cev_set_dirs(wc, input.half_a),
        half_b=lambda wc, input: cev_set_dirs(wc, input.half_b),
        loro=lambda wc, input: cev_set_dirs(wc, input.loro),
        geneperm=lambda wc, input: cev_set_dirs(wc, input.geneperm),
        out=lambda wc, output: os.path.dirname(output.robust),
    wildcard_constraints:
        set="|".join(CEV_GRID_SETS),
    resources:
        mem_mb=CEV_RES["check"]["mem_mb"],
        runtime=CEV_RES["check"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} compare --full-dir {params.full} --half-a {params.half_a} --half-b {params.half_b} "
        "--loro {params.loro} --geneperm {params.geneperm} --label-null {input.label_null} "
        "--top-n {A4_CRISPERCAS_CFG[top_n]} --match-cos {CEV_EVAL[match_cos]} --match-jac {CEV_EVAL[match_jac]} "
        "--single-gene {CEV_EVAL[single_gene]} --out-dir {params.out} > {log} 2>&1"


# ============================================================
# Step 5: biological metrics (PLAN 2.3): ORA, coherence and gene-level leakage for every set
# ============================================================

CEV_BIO = CEV_EVAL["bio"]


def cev_bio_db(db):
    """One ORA database as run.py bio-terms wants it (paths and sizes from a4_metalv_ora_args)."""
    a = a4_metalv_ora_args(db)
    d = {"name": db, "path": a["path"], "type": a["type"], "min_size": a["min_size"], "max_size": a["max_size"]}
    src = A4_CFG["ora"]["databases"].get(db, {})
    d.update({"exclude_regex": src["exclude_term_regex"]} if "exclude_term_regex" in src else {})
    d.update({k: src[k] for k in ("sheet", "term_column", "gene_column") if k in src})
    return d


rule cev_bio_terms:
    """Every ORA database as a terms x genes matrix on the cache universe, read once."""
    input:
        z=rules.cev_zcache.output,
        dbs=ancient([a4_metalv_ora_args(db)["path"] for db in CEV_BIO["databases"]]),
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        f"{CEV_A4}/bio/terms.npz",
    log:
        f"{CEV_A4}/bio/terms.log",
    params:
        dbs=json.dumps([cev_bio_db(db) for db in CEV_BIO["databases"]]),
    resources:
        mem_mb=CEV_RES["check"]["mem_mb"],
        runtime=CEV_RES["check"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} bio-terms --z-cache {input.z} --dbs '{params.dbs}' --out {output} > {log} 2>&1"


rule cev_bio_check:
    """cev.ora == the legacy run_ora.R tables of both reproduce sets, and the gene test == the legacy gene_flag."""
    input:
        z=rules.cev_zcache.output,
        terms=rules.cev_bio_terms.output,
        sets=expand(f"{CEV_A4}/sets/{{set}}/full/Z.npy", set=CEV_REPRO),
        ora=ancient([f"{v['legacy_ora']}/{db}/enrichment.csv.gz" for v in CEV_REPRO.values() for db in CEV_BIO["databases"]]),
        props=ancient(CEV_A4_CFG["gene_properties"]),
        flags=ancient(CEV_A4_CFG["legacy_flags"]),
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        f"{CEV_A4}/checks/bio.ok",
    log:
        f"{CEV_A4}/checks/bio.log",
    params:
        sets=lambda wc, input: " ".join(os.path.dirname(p) for p in input.sets),
        ora=" ".join(v["legacy_ora"] for v in CEV_REPRO.values()),
    resources:
        mem_mb=CEV_RES["bio"]["mem_mb"],
        runtime=CEV_RES["bio"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} bio-check --z-cache {input.z} --terms {input.terms} --set-dirs {params.sets} "
        "--ora-dirs {params.ora} --gene-properties {input.props} --flags {input.flags} "
        "--top-n {A4_CRISPERCAS_CFG[top_n]} --fdr {A4_CFG[ora][fdr][0]} --tol {CEV_BIO[check_tol]} "
        "--out {output} > {log} 2>&1"


rule cev_bio_runs:
    """ORA of every run LV (members of the sets) and one baseline row per run."""
    input:
        z=rules.cev_zcache.output,
        terms=rules.cev_bio_terms.output,
        check=rules.cev_bio_check.output,
        flags=f"{CEV_A4}/noise/flags_r{CEV_EVAL['pool_r2']}.csv",
        props=ancient(CEV_A4_CFG["gene_properties"]),
        summaries=expand(rules.cev_export_run.output.summary, model=A4_METALV_MODELS),
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        npz=f"{CEV_A4}/bio/runs/run_lvs.npz",
        baseline=f"{CEV_A4}/bio/runs/baseline.csv",
    log:
        f"{CEV_A4}/bio/runs/bio_runs.log",
    params:
        bio=json.dumps(CEV_BIO),
    resources:
        mem_mb=CEV_RES["bio"]["mem_mb"],
        runtime=CEV_RES["bio"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python {input.script} bio-runs --z-cache {input.z} --terms {input.terms} "
        "--flags {input.flags} --gene-properties {input.props} --bio '{params.bio}' --top-n {A4_CRISPERCAS_CFG[top_n]} "
        "--fdr {A4_CFG[ora][fdr][0]} --single-gene {CEV_EVAL[single_gene]} --summaries {input.summaries} "
        "--summary-models {A4_METALV_MODELS} --out {output.npz} --baseline {output.baseline} > {log} 2>&1"


rule cev_bio:
    """ORA, yield, consensus vs members, member coherence and leakage of one set."""
    input:
        set=lambda wc: expand(rules.cev_hier_set.output, set=wc.set),
        z=rules.cev_zcache.output,
        terms=rules.cev_bio_terms.output,
        check=rules.cev_bio_check.output,
        runs=rules.cev_bio_runs.output.npz,
        flags=f"{CEV_A4}/noise/flags_r{CEV_EVAL['pool_r2']}.csv",
        props=ancient(CEV_A4_CFG["gene_properties"]),
        script=CEV_SCRIPT,
        lib=CEV_LIB,
    output:
        per_lv=f"{CEV_A4}/sets/{{set}}/eval/bio_per_lv.csv",
        row=f"{CEV_A4}/sets/{{set}}/eval/bio.csv",
    log:
        f"{CEV_A4}/sets/{{set}}/eval/bio.log",
    params:
        set_dir=lambda wc, input: os.path.dirname(input.set[0]),
        out=lambda wc, output: os.path.dirname(output.row),
        bio=json.dumps(CEV_BIO),
    wildcard_constraints:
        set="|".join(CEV_SETS),
    resources:
        mem_mb=CEV_RES["bio"]["mem_mb"],
        runtime=CEV_RES["bio"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python {input.script} bio --set-dir {params.set_dir} "
        "--z-cache {input.z} --terms {input.terms} --run-bio {input.runs} --flags {input.flags} "
        "--gene-properties {input.props} --bio '{params.bio}' --top-n {A4_CRISPERCAS_CFG[top_n]} "
        "--fdr {A4_CFG[ora][fdr][0]} --single-gene {CEV_EVAL[single_gene]} --out-dir {params.out} > {log} 2>&1"


# ============================================================
# Step 6: fgsea vs ORA (PLAN 2.3, GSEA half)
# ============================================================

CEV_GSEA = CEV_BIO["gsea"]
CEV_GSEA_ENV = os.path.join(REPO_ROOT, "envs/fgsea.yaml")   # pinned newer fgsea, never clamp-analyses
CEV_GSEA_SCRIPT = ancient("scripts/consensus_eval/gsea.py")
CEV_FGSEA_SCRIPT = ancient("scripts/consensus_eval/fgsea.R")
CEV_GSEA_IN = f"{CEV_A4}/bio/gsea/bench/in"
CEV_GSEA_OUT = f"{CEV_A4}/bio/gsea/bench"
CEV_FGSEA_FILES = ["bp_p.f64", "bp_le.i32", "bp_time.csv", "azimuth_p.f64", "azimuth_le.i32", "azimuth_time.csv", "meta.json"]


def cev_fgsea_shell(env_note=""):
    return ('export PATH="${{CONDA_PREFIX:?Use --use-conda}}/bin:$PATH"; '   # as phenoplier.smk: some shells prepend shims
            "Rscript {input.script} --matrix {input.x} --genes {input.genes} --lvs {input.lvs} "
            "--terms_bp {input.bp} --terms_azimuth {input.azimuth} --ranking {wildcards.ranking} "
            "--seed {params.seed} --cores {threads} --groups {params.groups} --out_dir {params.out} > {log} 2>&1")


rule cev_gsea_bench_input:
    """Benchmark LVs: run-LV pairs, gene-shuffled nulls, planted terms, hub-removed single-gene LVs."""
    input:
        z=rules.cev_zcache.output,
        flags=f"{CEV_A4}/noise/flags_r{CEV_EVAL['pool_r2']}.csv",
        terms=rules.cev_bio_terms.output,
        hits=f"{CEV_A4}/pool/r{CEV_EVAL['pool_r2']}/best_hits.npz",
        null=f"{CEV_A4}/pool/r{CEV_EVAL['pool_r2']}/null.json",
        script=CEV_GSEA_SCRIPT,
        lib=CEV_LIB,
    output:
        x=f"{CEV_GSEA_IN}/X.f32",
        lvs=f"{CEV_GSEA_IN}/lvs.csv",
        genes=f"{CEV_GSEA_IN}/genes.txt",
        bp=f"{CEV_GSEA_IN}/terms_bp.tsv",
        azimuth=f"{CEV_GSEA_IN}/terms_azimuth.tsv",
    log:
        f"{CEV_A4}/bio/gsea/bench/input.log",
    params:
        cfg=json.dumps(CEV_GSEA),
        out=CEV_GSEA_IN,
        repro=CEV_EVAL["reproducible"],
    resources:
        mem_mb=CEV_RES["bio"]["mem_mb"],
        runtime=CEV_RES["bio"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} bench-input --z-cache {input.z} --flags {input.flags} --terms {input.terms} "
        "--best-hits {input.hits} --null-json {input.null} --cfg '{params.cfg}' --single-gene {CEV_EVAL[single_gene]} "
        "--reproducible-cos {params.repro[cos]} --out {params.out} > {log} 2>&1"


rule cev_fgsea_new:
    """fgsea (pinned >= 1.37.1) of the benchmark LVs; rep 1 = all LVs, later reps = the seed-noise LVs only."""
    input:
        x=rules.cev_gsea_bench_input.output.x,
        lvs=rules.cev_gsea_bench_input.output.lvs,
        genes=rules.cev_gsea_bench_input.output.genes,
        bp=rules.cev_gsea_bench_input.output.bp,
        azimuth=rules.cev_gsea_bench_input.output.azimuth,
        script=CEV_FGSEA_SCRIPT,
    output:
        [f"{CEV_A4}/bio/gsea/bench/new/{{ranking}}/rep{{rep}}/{f}" for f in CEV_FGSEA_FILES],
    log:
        f"{CEV_A4}/bio/gsea/bench/new/{{ranking}}/rep{{rep}}/fgsea.log",
    params:
        out=lambda wc, output: os.path.dirname(output[0]),
        seed=lambda wc: CEV_GSEA["run_seed"] * 10 + int(wc.rep),
        groups=lambda wc: "all" if wc.rep == "1" else "seed",
    wildcard_constraints:
        ranking="|".join(CEV_GSEA["rankings"]),
        rep=r"\d+",
    threads: CEV_RES["gsea"]["threads"]
    resources:
        mem_mb=CEV_RES["gsea"]["mem_mb"],
        runtime=CEV_RES["gsea"]["runtime"],
    conda: CEV_GSEA_ENV
    shell:
        cev_fgsea_shell()


rule cev_fgsea_locked:
    """Version check: the same LVs (null and pairs only) with clamp-analyses' fgsea 1.32.2."""
    input:
        x=rules.cev_gsea_bench_input.output.x,
        lvs=rules.cev_gsea_bench_input.output.lvs,
        genes=rules.cev_gsea_bench_input.output.genes,
        bp=rules.cev_gsea_bench_input.output.bp,
        azimuth=rules.cev_gsea_bench_input.output.azimuth,
        script=CEV_FGSEA_SCRIPT,
    output:
        [f"{CEV_A4}/bio/gsea/bench/locked/{{ranking}}/rep1/{f}" for f in CEV_FGSEA_FILES],
    log:
        f"{CEV_A4}/bio/gsea/bench/locked/{{ranking}}/rep1/fgsea.log",
    params:
        out=lambda wc, output: os.path.dirname(output[0]),
        seed=CEV_GSEA["run_seed"] * 10 + 1,
        groups="shuffled,pair",
    wildcard_constraints:
        ranking="|".join(CEV_GSEA["locked_rankings"]),
    threads: CEV_RES["gsea"]["threads"]
    resources:
        mem_mb=CEV_RES["gsea"]["mem_mb"],
        runtime=CEV_RES["gsea"]["runtime"],
    conda: "clamp-analyses"
    shell:
        cev_fgsea_shell()


rule cev_gsea_bench:
    """Calibration, replicability, planted truth, hub sensitivity, seed noise and cost: fgsea vs ORA."""
    input:
        dir=rules.cev_gsea_bench_input.output,
        terms=rules.cev_bio_terms.output,
        new=expand(f"{CEV_A4}/bio/gsea/bench/new/{{ranking}}/rep1/{{f}}", ranking=CEV_GSEA["rankings"], f=CEV_FGSEA_FILES),
        locked=expand(f"{CEV_A4}/bio/gsea/bench/locked/{{ranking}}/rep1/{{f}}", ranking=CEV_GSEA["locked_rankings"], f=CEV_FGSEA_FILES),
        reps=expand(f"{CEV_A4}/bio/gsea/bench/new/{{ranking}}/rep{{rep}}/meta.json", ranking=CEV_GSEA["rankings"], rep=CEV_GSEA["seed_reps"]),
        script=CEV_GSEA_SCRIPT,
        lib=CEV_LIB,
    output:
        [f"{CEV_A4}/bio/gsea/bench/{f}.csv" for f in ("calibration", "replicability", "planted", "hub", "seed_noise", "cost")],
    log:
        f"{CEV_A4}/bio/gsea/bench/bench.log",
    params:
        out=CEV_GSEA_OUT,
        inp=CEV_GSEA_IN,
        fgsea=" ".join([f"{v}_{r}={CEV_A4}/bio/gsea/bench/{v}/{r}/rep1" for v, rs in (("new", CEV_GSEA["rankings"]), ("locked", CEV_GSEA["locked_rankings"])) for r in rs]),
        reps=" ".join([f"new_{r}_rep{k}={CEV_A4}/bio/gsea/bench/new/{r}/rep{k}" for r in CEV_GSEA["rankings"] for k in CEV_GSEA["seed_reps"]]),
        cfg=json.dumps(CEV_GSEA),
        ora=" ".join(str(n) for n in CEV_GSEA["ora_top"]),
    resources:
        mem_mb=CEV_RES["gsea"]["mem_mb"],
        runtime=CEV_RES["bio"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "OPENBLAS_NUM_THREADS=1 python {input.script} bench --input-dir {params.inp} --terms {input.terms} "
        "--fgsea {params.fgsea} --reps {params.reps} --cfg '{params.cfg}' --fdr {A4_CFG[ora][fdr][0]} "
        "--min-count {CEV_BIO[min_count]} --ora-top {params.ora} --out-dir {params.out} > {log} 2>&1"


rule cev_gsea_shortlist_input:
    """Distinct consensus LVs of the shortlist sets (eval.bio.gsea.shortlist)."""
    input:
        sets=expand(f"{CEV_A4}/sets/{{set}}/full/Z.npy", set=CEV_GSEA["shortlist"]),
        z=rules.cev_zcache.output,
        terms=rules.cev_bio_terms.output,
        script=CEV_GSEA_SCRIPT,
        lib=CEV_LIB,
    output:
        x=f"{CEV_A4}/bio/gsea/shortlist/in/X.f32",
        lvs=f"{CEV_A4}/bio/gsea/shortlist/in/lvs.csv",
        genes=f"{CEV_A4}/bio/gsea/shortlist/in/genes.txt",
        bp=f"{CEV_A4}/bio/gsea/shortlist/in/terms_bp.tsv",
        azimuth=f"{CEV_A4}/bio/gsea/shortlist/in/terms_azimuth.tsv",
    log:
        f"{CEV_A4}/bio/gsea/shortlist/input.log",
    params:
        out=f"{CEV_A4}/bio/gsea/shortlist/in",
        root=f"{CEV_A4}/sets",
    resources:
        mem_mb=CEV_RES["bio"]["mem_mb"],
        runtime=CEV_RES["bio"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "python {input.script} shortlist-input --sets-root {params.root} --sets {CEV_GSEA[shortlist]} --z-cache {input.z} "
        "--terms {input.terms} --out {params.out} > {log} 2>&1"


rule cev_fgsea_shortlist:
    """fgsea of the shortlist LVs, one job per ranking that passed the benchmark (eval.bio.gsea.shortlist_rankings)."""
    input:
        x=rules.cev_gsea_shortlist_input.output.x,
        lvs=rules.cev_gsea_shortlist_input.output.lvs,
        genes=rules.cev_gsea_shortlist_input.output.genes,
        bp=rules.cev_gsea_shortlist_input.output.bp,
        azimuth=rules.cev_gsea_shortlist_input.output.azimuth,
        script=CEV_FGSEA_SCRIPT,
    output:
        [f"{CEV_A4}/bio/gsea/shortlist/new/{{ranking}}/{f}" for f in CEV_FGSEA_FILES],
    log:
        f"{CEV_A4}/bio/gsea/shortlist/new/{{ranking}}/fgsea.log",
    params:
        out=lambda wc, output: os.path.dirname(output[0]),
        seed=CEV_GSEA["run_seed"] * 10 + 9,
        groups="all",
    wildcard_constraints:
        ranking="|".join(CEV_GSEA["rankings"]),
    threads: CEV_RES["gsea"]["threads"]
    resources:
        mem_mb=CEV_RES["gsea"]["mem_mb"],
        runtime=CEV_RES["gsea"]["runtime"],
    conda: CEV_GSEA_ENV
    shell:
        cev_fgsea_shell()


rule cev_gsea_shortlist:
    """biology_gsea.csv: annotated / strong / yield of each shortlist set, fgsea and ORA."""
    input:
        dir=rules.cev_gsea_shortlist_input.output,
        new=expand(f"{CEV_A4}/bio/gsea/shortlist/new/{{ranking}}/{{f}}", ranking=CEV_GSEA["shortlist_rankings"], f=CEV_FGSEA_FILES),
        terms=rules.cev_bio_terms.output,
        script=CEV_GSEA_SCRIPT,
        lib=CEV_LIB,
    output:
        f"{CEV_A4}/report/biology_gsea.csv",
    log:
        f"{CEV_A4}/bio/gsea/shortlist/shortlist.log",
    params:
        inp=f"{CEV_A4}/bio/gsea/shortlist/in",
        root=f"{CEV_A4}/sets",
        fgsea=" ".join(f"new_{r}={CEV_A4}/bio/gsea/shortlist/new/{r}" for r in CEV_GSEA["shortlist_rankings"]),
        ora=" ".join(str(n) for n in CEV_GSEA["ora_top"]),
    resources:
        mem_mb=CEV_RES["gsea"]["mem_mb"],
        runtime=CEV_RES["bio"]["runtime"],
    conda: "clamp-analyses"
    shell:
        "OPENBLAS_NUM_THREADS=1 python {input.script} shortlist --input-dir {params.inp} --sets-root {params.root} "
        "--sets {CEV_GSEA[shortlist]} --terms {input.terms} --fgsea {params.fgsea} --fdr {A4_CFG[ora][fdr][0]} "
        "--min-count {CEV_BIO[min_count]} --ora-top {params.ora} --single-gene {CEV_EVAL[single_gene]} "
        "--strong-p {CEV_BIO[strong_p]} --out {output} > {log} 2>&1"


rule cev_aggregate:
    input:
        metrics=expand(rules.cev_evaluate.output.metrics, set=CEV_SETS),
        robust=expand(rules.cev_compare.output.robust, set=CEV_GRID_SETS),
        bio=expand(rules.cev_bio.output.row, set=CEV_SETS),
        baseline=rules.cev_bio_runs.output.baseline,
        script=CEV_SCRIPT,
    output:
        all=f"{CEV_A4}/report/metrics_all.csv",
        headline=f"{CEV_A4}/report/headline.csv",
        robust=f"{CEV_A4}/report/robustness.csv",
        bio=f"{CEV_A4}/report/biology.csv",
    params:
        set_params=" ".join(CEV_SET_PARAMS),
        headline=" ".join(CEV_EVAL["headline"]),
    conda: "clamp-analyses"
    shell:
        "python {input.script} aggregate --metrics {input.metrics} --params {params.set_params} "
        "--headline {params.headline} --robust {input.robust} "
        "--bio {input.bio} --bio-baseline {input.baseline} "
        "--out {output.all} --headline-out {output.headline} --robust-out {output.robust} --bio-out {output.bio}"


rule cev_report_00:
    """Temporary internal check, removed in PLAN 4.3 (legacy cache/noise dirs were never found)."""
    input:
        reports=expand(rules.cev_reproduction.output, set=CEV_REPRO),
        counts=expand(rules.cev_reproduce_set.output.counts, set=CEV_REPRO),
        notebook=f"{CEV_NB}/00_reproduction.ipynb",
    output:
        complete=touch(f"{CEV_A4}/report/00_reproduction.complete"),
    log:
        notebook=f"{CEV_NB}/00_reproduction.executed.ipynb",
    params:
        sets=list(CEV_REPRO),
        min_models=[CEV_REPRO[s]["min_models"] for s in CEV_REPRO],
    resources:
        mem_mb=CEV_RES["check"]["mem_mb"],
        runtime=CEV_RES["check"]["runtime"],
    conda: "clamp-analyses"
    notebook:
        f"{CEV_NB}/00_reproduction.ipynb"


# ============================================================
# Aggregate
# ============================================================

rule consensus_eval_archs4:
    input:
        expand(rules.cev_export_run.output, model=A4_METALV_MODELS),
        rules.cev_export_check.output,
        rules.cev_zcache_check.output,
        expand(rules.cev_reproduction.output, set=CEV_REPRO),
        rules.cev_report_00.output,   # temporary, removed in PLAN 4.3
        expand(rules.cev_set_check.output, set=CEV_CHECK_REF),
        rules.cev_subsets.output,
        rules.cev_bio_check.output,
        rules.cev_gsea_bench.output,
        rules.cev_gsea_shortlist.output,
        rules.cev_aggregate.output,
