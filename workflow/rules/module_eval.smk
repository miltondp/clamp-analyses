# Saelens et al. 2018 module-detection benchmark (PLAN.md Phase 3; rule prefix mev_).
# Fits reuse the manuscript method scripts in scripts/pseudobulk/ unchanged, with their pseudobulk hyperparameters;
# scoring uses the framework clone (module-eval env).

MEV = config["module_eval"]
MEV_FW = MEV["framework_dir"]
MEV_ROOT = MEV["root"]
MEV_RES = MEV["resources"]
MEV_SCRIPT = ancient("scripts/module_eval/run.py")
MEV_LIB = ancient("scripts/module_eval/mev.py")
MEV_FIT_DIR = f"{MEV_ROOT}/fits/{{ds}}/{{method}}/k{{k}}_s{{seed}}"
PB = "scripts/pseudobulk"
MEV_PRIOR = MEV["prior"]
MEV_SHUF = MEV_PRIOR["shuffled_suffix"]
MEV_SHUF_METHODS = [m + MEV_SHUF for m in MEV["prior_methods"]]
MEV_GMT = f"{MEV_ROOT}/inputs/{{ds}}/{MEV_PRIOR['source']}.gmt"
MEV_GMT_SHUF = f"{MEV_ROOT}/inputs/{{ds}}/{MEV_PRIOR['source']}_shuf.gmt"
MEV_PRIOR_REF = "PriorAsModules"   # the prior's own terms scored as modules (reference)
# prior_gain.csv pairs: each prior method vs its shuffled-prior self, plus the configured prior-free counterparts
MEV_GAIN_PAIRS = ([f"{m}:{m}{MEV_SHUF}" for m in MEV["prior_methods"]]
                  + [f"{m}:{ref}" for m, ref in MEV["prior_free_counterparts"].items()])


def mev_base_method(method):
    return method.removesuffix(MEV_SHUF)


def mev_gmt(wc):
    if wc.method in MEV["prior_methods"]:
        return MEV_GMT.format(ds=wc.ds)
    if wc.method in MEV_SHUF_METHODS:
        return MEV_GMT_SHUF.format(ds=wc.ds)
    return []


def mev_score_files(wc):
    """Every fit's scores.csv: synthetic (prior-free + reference) and real (also prior methods and their shuffled-
    prior versions, plus the prior-as-modules reference), minus the configured skips."""
    synth = MEV["methods"] + MEV["reference_methods"]
    real = synth + MEV["prior_methods"] + MEV_SHUF_METHODS
    runs = [(ds, m, k, s) for dss, ms in ((MEV["datasets"], synth), (MEV["real_datasets"], real))
            for ds in dss for m in ms for k in MEV["k_grid"] for s in MEV["seeds"]
            if ds not in MEV["skip"].get(m, [])]
    runs += [(ds, MEV_PRIOR_REF, 0, 0) for ds in MEV["real_datasets"]]
    return [f"{MEV_ROOT}/fits/{ds}/{m}/k{k}_s{s}/scores.csv" for ds, m, k, s in runs]


def mev_k_file(wc, output):
    return f"{os.path.dirname(output.z)}/k.csv"


def mev_fit_cmd(wc, input, output, threads):
    out = os.path.dirname(output.z)
    k = mev_k_file(wc, output)
    method = mev_base_method(wc.method)
    if method == "CLAMPbase":
        return f"Rscript {PB}/clamp.R --norm {input.norm} --k {k} --base-dir {out} --full-dir {out} --model base --seed {wc.seed}"
    if method in ("PCA", "ICA", "NMF"):
        return (f"python {PB}/pca_nmf_ica.py --norm {input.norm} --k {k} --models-dir {out} "
                f"--method {method} --flat-output --seed {wc.seed}")
    if method == "GSSig":
        return f"Rscript {PB}/gss.R --dataset {wc.ds} --norm {input.norm} --k {k} --out-dir {out} --seed {wc.seed}"
    if method == "CLAMPfull":
        return (f"Rscript {PB}/clamp.R --norm {input.norm} --k {k} --gmt {input.gmt} --base-dir {out}/base "
                f"--full-dir {out} --model full --max-iter {config['clamp']['max_iter']} --seed {wc.seed}")
    if method == "PLIER":
        return f"Rscript {PB}/plier.R --norm {input.norm} --k {k} --gmt {input.gmt} --out-dir {out} --seed {wc.seed}"
    if method == "MOFA-FLEX":
        return (f"python {PB}/mofa_flex.py --norm {input.norm} --k {k} --gmt {input.gmt} --out-dir {out} "
                f"--max-epochs {config['mofa_flex']['max_epochs']} --seed {wc.seed} --threads {threads}")
    if method == "Flashier":
        return (f"Rscript {PB}/flashier.R --norm {input.norm} --k {k} --out-dir {out} "
                f"--backfit-maxiter {config['flashier']['backfit_maxiter']} --seed {wc.seed}")
    if method == "CoGAPS":
        return (f"Rscript {PB}/cogaps.R --cpm-filt {input.cpm} --k {k} --out-dir {out} "
                f"--n-iterations {config['cogaps']['n_iterations']} --n-threads {threads} "
                f"--parallel-workers {threads} --seed {wc.seed}")
    raise ValueError(wc.method)


rule mev_inputs:
    input:
        expr=ancient(f"{MEV_FW}/data/{{ds}}/E.tsv"),
        script=MEV_SCRIPT,
    output:
        norm=f"{MEV_ROOT}/inputs/{{ds}}/norm.csv",
        cpm=f"{MEV_ROOT}/inputs/{{ds}}/cpm_filt.csv",
    resources: **MEV_RES["inputs"]
    conda: "clamp-analyses"
    shell:
        "python {input.script} inputs --framework {MEV_FW} --dataset {wildcards.ds} "
        "--out-norm {output.norm} --out-cpm {output.cpm}"


rule mev_prior:
    """The prior as a gmt, its gene-shuffled copy, and its terms as a membership matrix (prior-as-modules)."""
    input:
        script=MEV_SCRIPT,
    output:
        gmt=MEV_GMT,
        shuf=MEV_GMT_SHUF,
        z=f"{MEV_ROOT}/fits/{{ds}}/{MEV_PRIOR_REF}/k0_s0/Z.csv",
    params:
        source=MEV_PRIOR["source"],
        seed=MEV_PRIOR["shuffle_seed"],
    resources: **MEV_RES["inputs"]
    conda: "module-eval"
    shell:
        "python {input.script} prior --framework {MEV_FW} --dataset {wildcards.ds} --source {params.source} "
        "--shuffle-seed {params.seed} --out-gmt {output.gmt} --out-shuf {output.shuf} --out-z {output.z}"


rule mev_fit:
    input:
        norm=rules.mev_inputs.output.norm,
        cpm=rules.mev_inputs.output.cpm,
        gmt=mev_gmt,
    output:
        z=f"{MEV_FIT_DIR}/Z.csv",
    log: f"{MEV_FIT_DIR}/fit.log"
    benchmark: f"{MEV_FIT_DIR}/benchmark.tsv"
    wildcard_constraints:
        method="|".join(MEV["methods"] + MEV["prior_methods"] + MEV_SHUF_METHODS),
        k=r"\d+",
        seed=r"\d+",
    threads: lambda wc: MEV["threads"].get(mev_base_method(wc.method), MEV["threads"]["default"])
    resources: **MEV_RES["fit"]
    params:
        k_file=mev_k_file,
        cmd=mev_fit_cmd,
    conda: "clamp-analyses"
    shell:
        "printf 'k\\n{wildcards.k}\\n' > {params.k_file} && "
        "OMP_NUM_THREADS={threads} MKL_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} "
        "{params.cmd} > {log} 2>&1"


rule mev_fit_paper:
    """The paper's own ICA, fitted with the framework code."""
    input:
        script=MEV_SCRIPT,
    output:
        z=f"{MEV_FIT_DIR}/Z.csv",
    log: f"{MEV_FIT_DIR}/fit.log"
    benchmark: f"{MEV_FIT_DIR}/benchmark.tsv"
    wildcard_constraints:
        method="ICA_paper",
        k=r"\d+",
        seed=r"\d+",
    resources: **MEV_RES["fit"]
    conda: "module-eval"
    shell:
        "OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
        "python {input.script} ica-paper --framework {MEV_FW} --dataset {wildcards.ds} --k {wildcards.k} "
        "--seed {wildcards.seed} --out {output.z} > {log} 2>&1"


rule mev_score:
    input:
        z=f"{MEV_FIT_DIR}/Z.csv",
        script=MEV_SCRIPT,
        lib=MEV_LIB,
    output:
        f"{MEV_FIT_DIR}/scores.csv",
    params:
        z_both=lambda wc: "--z-both" if wc.method in MEV["z_both_methods"] else "",
        cutoffs=" ".join(map(str, MEV["cutoffs"])),
        null_seed=MEV["null_seed"],
    resources: **MEV_RES["score"]
    conda: "module-eval"
    shell:
        "python {input.script} score --framework {MEV_FW} --dataset {wildcards.ds} --z {input.z} "
        "--cutoffs {params.cutoffs} {params.z_both} --null-seed {params.null_seed} --out {output}"


rule mev_published_check:
    """Gate: our training/test summary on the published per-setting scores gives the paper's numbers per class;
    also writes the published methods' scores restricted to our real datasets (reference)."""
    input:
        script=MEV_SCRIPT,
        lib=MEV_LIB,
    output:
        f"{MEV_ROOT}/report/published_check.csv",
    params:
        restrict=MEV["real_datasets"],
    resources: **MEV_RES["summary"]
    conda: "module-eval"
    shell:
        "python {input.script} published-check --framework {MEV_FW} --restrict {params.restrict} --out {output}"


rule mev_summary:
    input:
        scores=mev_score_files,
        check=rules.mev_published_check.output,
        script=MEV_SCRIPT,
        lib=MEV_LIB,
    output:
        scores=f"{MEV_ROOT}/report/scores_all.csv",
        pairs=f"{MEV_ROOT}/report/train_test_pairs.csv",
        summary=f"{MEV_ROOT}/report/summary.csv",
        prior_gain=f"{MEV_ROOT}/report/prior_gain.csv",
    params:
        gain_pairs=MEV_GAIN_PAIRS,
    resources: **MEV_RES["summary"]
    conda: "module-eval"
    shell:
        "python {input.script} summary --scores {input.scores} --out-scores {output.scores} "
        "--out-pairs {output.pairs} --out-summary {output.summary} --out-prior-gain {output.prior_gain} "
        "--gain-pairs {params.gain_pairs}"


rule module_eval_report:
    input:
        rules.mev_summary.output,
