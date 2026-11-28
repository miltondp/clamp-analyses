# PLAN: seed and k variability for the Fig. 2a cell-type benchmark

> **How to resume:** open this file and find the first unchecked step. Do only that step in a
> session. When it's done, tick its box, record the outcome under "Log", and stop. Every step
> starts with a dry-run or a review: never launch heavy jobs without confirming the job list first.
>
> **Where this lives:** worktree `/home/miltondp/projects/clamp/clamp-analyses-fig2-seeds`, branch
> `fig2-seed-variability` (from `origin/main`). It was written 2026-11-28 in the abandoned
> Perturb-seq worktree (`../clamp-analyses-perturbseq`, see its `PLAN.md`), which still holds the
> code and fits to migrate.
>
> **Git remote:** always `origin` = `git@github.com:miltondp/clamp-analyses.git` (the user's account).
> Never push to `upstream` (pivlab). Commit only when the user asks.

## Why
Fig. 2a scores **one fit per method** (seed 123, the k from preprocessing) over 47 targets in 6
datasets. The manuscript (`clamp-manuscript/content/04.10.00.results_pseudobulk_tissue.md`) reports:
- CLAMPfull mean r 0.765 and CLAMPbase 0.755, not different (BH paired Wilcoxon q = 0.383);
- CLAMPfull first in **94.9% of 2,000 dataset-level bootstrap resamples**.

The bootstrap resamples datasets, so it covers which cohorts we happened to use. It says nothing
about fit randomness. Several methods have random starts (rsvd, FastICA, CoGAPS sampler, MOFA-FLEX)
and CLAMPfull also samples which 20% of each pathway's genes it holds out. A reviewer can fairly ask
whether the ranking survives another seed, and whether it holds only at the chosen k. That matters
most for close pairs: CLAMPfull vs CLAMPbase, and CLAMP vs PLIER/CoGAPS.

**Goal:** report, for every method, mean r ± SD over seeds, rank stability across seeds, a combined
seed × dataset bootstrap win rate, and k-sensitivity curves. Either as error bars on Fig. 2a or as a
supplementary panel (decide in Step 6).

## Key facts (from the Perturb-seq worktree, 2026-11-28)

### The existing benchmark
- Rule `benchmark_pseudobulk` (`workflow/rules/pseudobulk.smk`, around line 534), notebook
  `nbs/03_model_biology/00_pseudobulk/00_benchmark.ipynb`. Inputs:
  `{PROD}/{dataset}/models/{method}` for `METHOD_B` over all `DATASETS`, plus each dataset's
  `truthFrac_v0.csv`. Outputs in `output/03_model_biology/00_pseudobulk/00_benchmark/`:
  `benchmark_long.csv`, `bootstrap_winrate.csv`, `paired_wilcoxon_effect_sizes.csv`, etc.
- Scoring per fit: `score_per_ct()` in `scripts/pseudobulk/common.R`. That's the one-to-one
  matched LV per cell type, with cell types filtered by `filter_analysis_cell_types()`.
- Free notebook numbers in `nbs/03_model_biology/00_pseudobulk/`: 00–06 are taken, so the new
  notebook is `07_…`. Don't renumber.

### Seed replicates may already exist (check first!)
- The runtime benchmark (`workflow/rules/computational_timing.smk`, rule `runtime_fit_pseudobulk`;
  config `workflow/config/runtime_benchmark.yaml`) fits **all 10 methods × 6 datasets × seeds
  123, 456, 789** with the production scripts, via `scripts/pseudobulk/run_timing_benchmark.py`.
  It writes full model dirs to
  `output/02_model_performance/00_pseudobulk/00_computational_timing/models/{dataset}/{method}/seed_{seed}/`.
- `references/runtime/pseudobulk/runtime_long.csv` records that **all 180 fits succeeded**
  (Marc, from 2026-08-17). The default `timing_mode: recorded` restores only the tables, so the
  model dirs are not in any local `output/`.
- They may still be on the lab servers (see the `lab-servers` memory). The candidates are pivlab01
  at `/home/marc/Documents/pivlab/clamp-analyses/output/…` (traverse-only ACLs: `stat` known paths,
  you can't list), and pico (`/pividori_lab/marc_projects/clamp-analyses/`, needs the user's
  ControlMaster login).
- If they exist, seeds 456 and 789 come for free for every dataset. The seed-123 timing fits must
  reproduce the production fits; use that as a check.
- Differences from production to check:
  - Method labels: `Flashier`, `GSSig` and `MOFA-FLEX` there, vs the `METHOD_B` dirs.
  - CLAMPbase/CLAMPfull are separate runs (`--model full|base`) into one dir.
  - CoGAPS uses `--parallel-workers 4`.
  - NMF on `nndsvd`, so its seeds are identical by construction.

### Randomness per method (checked in the code in the Perturb-seq worktree, PLAN.md Step 7.1)
- **CLAMPbase/CLAMPfull** (`clamp.R`): `set.seed(seed)` → `rsvd` → `svdres`. CLAMPfull also holds out
  a random 20% of each GO BP pathway's genes (`doCrossval = TRUE`, its default), drawn from the
  global RNG. So CLAMPfull has two sources of seed spread.
- **PLIER** (`plier.R`): same rsvd pattern. Its own `rseed` random start stays off.
- **ICA** (`FastICA(random_state=seed)`), **CoGAPS** (`seed=`), **MOFA-FLEX** (`TrainingOptions(seed=)`):
  all seed-dependent.
- **Deterministic:** PCA, GSS (`prcomp` + `hclust`), flashier (a seed-124 OneK1K refit gave an
  identical Z) and NMF with `nndsvd`. Report these as "no seed spread", not as zero-SD error bars
  that look like stability.

### What already exists for OneK1K (reuse it)
- In `../clamp-analyses-perturbseq/output/01_model_building/00_pseudobulk/` (gitignored, 2.8 GB):
  - `variants/PBMC_1k1k/models/<M>__seed{124..128}` for CLAMPfull, CLAMPbase, PLIER, ICA, NMF
    (random init), CoGAPS and MOFA-FLEX;
  - `<M>__k{50,200}` for CLAMPfull, CLAMPbase, PLIER, ICA and NMF;
  - the production `PBMC_1k1k/` fits and preprocessing.
- The cell-type scores of the production fits reproduce the recorded OneK1K mean r for all 10
  methods (CLAMPfull 0.7533 … MOFA-FLEX 0.2099).
- Wall time (local, 2 big fits at a time): about 8.5 h for the OneK1K variants.

### Cost for the other 5 datasets (from `runtime_long.csv`, minutes per fit)
| Dataset | Donors | CLAMPfull | PLIER | CoGAPS | MOFA-FLEX | Flashier |
|---|---|---|---|---|---|---|
| Brain_Mathys2023 | 80 | 3.4 | 2.6 | 6.3 | 72.5 | 0.7 |
| Brain_Xiong2023 | 74 | 3.7 | 3.9 | 5.4 | 92.7 | 0.8 |
| Heart_Datar2026 | 209 | 7.8 | 12.5 | 43.2 | 111.1 | 4.9 |
| Lung_Sikkema2023 | 100 | 3.9 | 2.0 | 7.2 | 87.5 | 0.7 |
| PBMC_Perez2022 | 209 | 6.0 | 8.5 | 22.4 | 28.0 | 3.1 |
| PBMC_1k1k | 776 | 12.5 | 35.4 | 169.8 | 63.3 | 23.7 |

One seed of every method on every dataset is about 14 h serial; MOFA-FLEX alone is about 7.5 h of
that. 5 new seeds ≈ 70 h serial, about 35 h with 2 fits at a time. That's far less if the runtime
fits exist.

### Inputs for the other 5 datasets
Only OneK1K is staged anywhere locally. The other datasets need their inputs (README §4: about
45 GB of raw data, and Heart needs a manual download) and their production fits. That's days of
work if refitted, so **fetch Marc's production fits** from the servers if possible.

### k is per dataset
`preprocess.R` sets k = elbow × 2, capped at `floor((min(genes, samples) − 1) / 4)`. OneK1K has
k = 130. The small cohorts (74–209 donors) have much smaller k, so a fixed k = 50/200 doesn't make
sense across datasets. Use **multipliers of each dataset's k** (e.g. 0.5× and 1.5×). `clamp.R`
and `plier.R` use `svd_k = max(floor(...), k, 2)`, so k above the cap still runs.

## Minimum migration from branch `perturbseq-benchmark`
Copy only these. Leave everything else Perturb-seq behind (`scripts/perturbseq/*`, regulons/ORA/
response/module rules, `perturbseq_inputs.*`, and the Snakefile include of `perturbseq.smk`).

1. `scripts/pseudobulk/pca_nmf_ica.py`: the `--nmf-init {nndsvd,random}` option (default `nndsvd`,
   so production doesn't change). The diff vs `origin/main` is exactly this; copy it with
   `git checkout perturbseq-benchmark -- scripts/pseudobulk/pca_nmf_ica.py`.
2. `scripts/pseudobulk/plier.R`: fail if PLIER ignores the supplied `svdres` (it would rerun rsvd
   under a fixed `set.seed(123456)`, making `--seed` a no-op). The diff vs `origin/main` is exactly
   this (commits `194309d`, `2831f06`); copy the file the same way.
3. The variant-fit machinery in `workflow/rules/perturbseq.smk` (about lines 314–447):
   - `ps_override()` rebuilds a production rule's `input`/`params` and changes only the out dirs,
     `seed` and `k`, because `use rule … with:` replaces whole directives.
   - `ps_variant_outputs()`, `ps_variant_seed()` and `ps_variant_k()`.
   - Rules `perturbseq_variant_k`, `perturbseq_variant_{clamp,plier,mofa_flex,cogaps}` (each
     `use rule <prod> as … with:`), `perturbseq_variant_ica_nmf` and the aggregate
     `perturbseq_variant_fits`.

   **Port these by hand** into a new `workflow/rules/pseudobulk_variants.smk`, renamed `variant_*`,
   and generalize `PBMC_1k1k` to a `{dataset}` wildcard over `DATASETS`. The layout stays
   `output/01_model_building/00_pseudobulk/variants/{dataset}/models/<M>__{seed<s>,k<mult>}/`, so
   the copied OneK1K fits keep working. Remember the snag from the Perturb-seq branch:
   `projections.smk` constrains `{model}` globally, so the new rules need their own constraints.
4. `scripts/perturbseq/celltype_score.R` → `scripts/pseudobulk/celltype_score.R`: scores one
   `B.csv` against one `truthFrac_v0.csv` with `score_per_ct()`. Keep it as is (it already takes
   `--dataset`).
5. Config: move `perturbseq.variants` from `workflow/config/perturbseq.yaml` to
   `workflow/config/pseudobulk.yaml` as `variants:` (root, seeds, seed_models, k multipliers,
   k_models). New seeds go here, not in scripts.

## Steps (one per session)

- [x] **Step 0: worktree.**
  - `git fetch origin`, then `git worktree add ../clamp-analyses-fig2-seeds -b fig2-seed-variability origin/main`.
  - Copy `CLAUDE.md` from the main checkout (it isn't tracked on `origin/main`) and move this file
    in as `PLAN.md`.
  - Check `git remote -v`: `origin` must be `miltondp/clamp-analyses`.
  - Update the `fig2-seed-variability-plan` memory with the new path.
- [ ] **Step 1: migrate the minimum changes** (list above).
  - Run the unit tests (`python -m unittest discover -s tests`).
  - `snakemake --dry-run benchmark_pseudobulk` must schedule nothing new for production.
  - `--dry-run variant_fits` must list only `variants/` outputs.
- [ ] **Step 2: inventory existing replicate fits.**
  - On pivlab01 (and pico if the user logs in), `stat` the known paths
    `…/00_computational_timing/models/{dataset}/{method}/seed_{123,456,789}/{Z,B}.csv` for all 180,
    and the production `…/01_model_building/00_pseudobulk/{dataset}/models/<M>/`.
  - Record what exists and its size, then decide with the user: fetch, or refit.
- [ ] **Step 3: stage inputs and production fits for the 5 other datasets.**
  - Prefer rsync of Marc's production outputs (preprocessing, models, truth) over a rebuild. Dry-run
    `benchmark_pseudobulk` to confirm Snakemake sees them as up to date (mtime triggers).
  - Then copy in the OneK1K production and variant fits from the Perturb-seq worktree.
  - Check: the rebuilt `benchmark_long.csv` reproduces the recorded Fig. 2a means (CLAMPfull 0.765,
    CLAMPbase 0.755).
- [ ] **Step 4: settle the design with the user, then launch the missing fits.**
  - Seeds: if the runtime fits exist, use {123 (production), 456, 789} on every dataset. Plus the
    OneK1K 124–128 already on disk? Or refit 124–128 everywhere for 5 + 1? Keep the same seed set on
    every dataset, so a "seed" means one full Fig. 2a run.
  - NMF: random-start seeds (as in the OneK1K variants, cNMF-style), or report it as deterministic
    with PCA/GSS/flashier?
  - k: multipliers (0.5×, 1.5×?) for CLAMPfull, PLIER, ICA and NMF; round, minimum 2.
  - Dry-run, then launch in the background (local profile, 2 big fits at a time; MOFA-FLEX
    dominates).
- [ ] **Step 5: score and summarize.**
  - Rule `variant_celltype_score` (one per dataset × model × variant) runs `celltype_score.R`.
  - Notebook `nbs/03_model_biology/00_pseudobulk/07_benchmark_variability.ipynb`, rule
    `benchmark_variability_pseudobulk`, hooked into `biology_pseudobulk`. It reports:
    - mean r over the 47 targets per method and seed → mean ± SD per method;
    - each method's rank per seed, and how often CLAMPfull/CLAMPbase rank first;
    - a combined win rate over seed × 2,000 dataset bootstraps (draw a seed per method per
      resample), next to the recorded 94.9%;
    - paired Wilcoxon q per seed for CLAMPfull vs CLAMPbase/PLIER/CoGAPS;
    - k curves (mean r vs k multiplier);
    - deterministic methods marked as such.
  - Reuse the bootstrap and Wilcoxon code from `00_benchmark.ipynb`; don't reimplement it.
- [ ] **Step 6: panel and text.**
  - Decide with the user: error bars on Fig. 2a, or a supplementary panel (k curves are supplementary
    either way).
  - Draft the manuscript sentences (`clamp-manuscript`, a separate repo) stating the seed spread and
    whether "first in 94.9%" holds.
- [ ] **Step 7 (decision, may be a separate branch): CLAMPfull vs PLIER prior configuration.**
  - `clamp.R` leaves CLAMPfull's `doCrossval = TRUE` (trains on 80% of each pathway's genes);
    `plier.R` sets `doCrossval = FALSE` (100%).
  - Ask the user whether that's deliberate. If not, option: one CLAMPfull refit with
    `doCrossval = FALSE` per dataset, to show the Fig. 2a comparison doesn't hinge on it.

## Verification
- `benchmark_pseudobulk` on the production fits reproduces the recorded Fig. 2a values before any
  variant is added.
- The seed-123 runtime fits, if used, give the same per-target r as production.
- Final dry-runs of `variant_fits` and `benchmark_pseudobulk` report nothing to do. Production
  `models/*/Z.csv` mtimes are unchanged (snapshot them before the first launch).

## Log
- 2026-11-28: plan written from the Perturb-seq worktree after that project was stopped. Nothing run.
- 2026-11-28: **Step 0 done.**
  - Worktree `../clamp-analyses-fig2-seeds` and branch `fig2-seed-variability` created from
    `origin/main` (5c8ead6) after `git fetch origin`. `origin` is `miltondp/clamp-analyses`.
  - `CLAUDE.md` was copied from the main checkout and left untracked (it isn't on `origin/main`).
  - This plan was committed as `PLAN.md` and pushed to `origin/fig2-seed-variability`.
  - Next: Step 1.
