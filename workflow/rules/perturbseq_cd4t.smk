# CD4+ T-cell Perturb-seq ground truth for the OneK1K CD4 T modules (PLAN.md).
import json
import re
import shlex

PC_CFG = config["perturbseq_cd4t"]
with open(PC_CFG["inputs_manifest"]) as handle:
    PC_ASSETS = json.load(handle)["assets"]
PC_INPUT_PATHS = {asset["path"]: key for key, asset in PC_ASSETS.items()}
with open(PC_CFG["ota_manifest"]) as handle:
    PC_OTA = {key: member["path"] for key, member in json.load(handle)["members"].items()}
PC_OTA_SOURCE = config["perturbseq_source_root"]


# ============================================================
# Step 3: screen inputs
# ============================================================

rule fetch_perturbseq_cd4t_input:
    output:
        # Write-protected: forcing a rerun would otherwise delete the 16.8 GB file before the script can verify it.
        protected("{perturbseq_cd4t_file}"),
    wildcard_constraints:
        perturbseq_cd4t_file="|".join(re.escape(path) for path in PC_INPUT_PATHS),
    params:
        manifest=PC_CFG["inputs_manifest"],
        key=lambda wc: PC_INPUT_PATHS[wc.perturbseq_cd4t_file],
    resources:
        mem_mb=1000,
        runtime=240,  # 16.8 GB at about 10 MB/s.
    retries: 0  # reference_inputs.py can't resume, so each retry restarts the transfer.
    conda: "snakemake"
    shell:
        "python scripts/inputs/reference_inputs.py --manifest {params.manifest:q} --only {params.key:q}"


rule ota2025_k562gw:
    output:
        logfc=PC_OTA["k562gw_logfc"],
        p=PC_OTA["k562gw_p"],
        ids=PC_OTA["gencode_v41_ids"],
    log:
        os.path.join(os.path.dirname(PC_OTA["gencode_v41_ids"]), "ota2025_k562gw.log")
    params:
        manifest=PC_CFG["ota_manifest"],
        source=("--source-root " + shlex.quote(PC_OTA_SOURCE)) if PC_OTA_SOURCE else "",
    resources:
        runtime=240,  # 7.7 GB download plus ~3 GB extraction; seconds when linking.
    retries: 0
    conda: "snakemake"
    shell:
        "python scripts/inputs/perturbseq_inputs.py --manifest {params.manifest:q} {params.source} > {log:q} 2>&1"


rule perturbseq_cd4t_inputs:
    input:
        list(PC_INPUT_PATHS),
        rules.ota2025_k562gw.output,
        rules.pathway_prior.output,
        config["datasets"]["PBMC_1k1k"]["raw"],
