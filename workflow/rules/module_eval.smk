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


def mev_k_file(wc, output):
    return f"{os.path.dirname(output.z)}/k.csv"


def mev_fit_cmd(wc, input, output, threads):
    out = os.path.dirname(output.z)
    k = mev_k_file(wc, output)
    if wc.method == "CLAMPbase":
        return f"Rscript {PB}/clamp.R --norm {input.norm} --k {k} --base-dir {out} --full-dir {out} --model base --seed {wc.seed}"
    if wc.method in ("PCA", "ICA", "NMF"):
        return (f"python {PB}/pca_nmf_ica.py --norm {input.norm} --k {k} --models-dir {out} "
                f"--method {wc.method} --flat-output --seed {wc.seed}")
    if wc.method == "Flashier":
        return (f"Rscript {PB}/flashier.R --norm {input.norm} --k {k} --out-dir {out} "
                f"--backfit-maxiter {config['flashier']['backfit_maxiter']} --seed {wc.seed}")
    if wc.method == "CoGAPS":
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


rule mev_fit:
    input:
        norm=rules.mev_inputs.output.norm,
        cpm=rules.mev_inputs.output.cpm,
    output:
        z=f"{MEV_FIT_DIR}/Z.csv",
    log: f"{MEV_FIT_DIR}/fit.log"
    benchmark: f"{MEV_FIT_DIR}/benchmark.tsv"
    wildcard_constraints:
        method="|".join(MEV["methods"]),
        k=r"\d+",
        seed=r"\d+",
    threads: lambda wc: MEV["threads"].get(wc.method, MEV["threads"]["default"])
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
    """Gate: our training/test summary on the published ica_zscore scores gives the paper's numbers."""
    input:
        script=MEV_SCRIPT,
        lib=MEV_LIB,
    output:
        f"{MEV_ROOT}/report/published_check.txt",
    params:
        datasets=MEV["datasets"],
    resources: **MEV_RES["summary"]
    conda: "module-eval"
    shell:
        "python {input.script} published-check --framework {MEV_FW} --datasets {params.datasets} --out {output}"


rule mev_summary:
    input:
        scores=expand(f"{MEV_ROOT}/fits/{{ds}}/{{method}}/k{{k}}_s{{seed}}/scores.csv", ds=MEV["datasets"],
                      method=MEV["methods"] + MEV["reference_methods"], k=MEV["k_grid"], seed=MEV["seeds"]),
        check=rules.mev_published_check.output,
        script=MEV_SCRIPT,
        lib=MEV_LIB,
    output:
        scores=f"{MEV_ROOT}/report/scores_all.csv",
        pairs=f"{MEV_ROOT}/report/train_test_pairs.csv",
        summary=f"{MEV_ROOT}/report/summary.csv",
    resources: **MEV_RES["summary"]
    conda: "module-eval"
    shell:
        "python {input.script} summary --scores {input.scores} --out-scores {output.scores} "
        "--out-pairs {output.pairs} --out-summary {output.summary}"


rule module_eval_synthetic:
    input:
        rules.mev_summary.output,
