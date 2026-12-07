# PLAN: do bulk latent variables capture single-cell gene programs?

Branch `sc-programs` (worktree `clamp-analyses-sc-programs`, from `consensus-lvs` on 2026-12-07). A living plan: one step at a time, across sessions.

**Claim under test (CLAMP manuscript):** CLAMP and the other bulk methods capture patterns that live at the single-cell level. The manuscript already shows this for cell types (Fig. 2f: modules learned on pseudobulk recover the cell types when the cells are projected). This branch tests *activity* programs (e.g. interferon response), which cells of several types share, against single-cell ground truth.

## Links

| What | Where |
|---|---|
| CLAMP manuscript | `/home/miltondp/projects/clamp/clamp-manuscript` (single-cell results: `content/04.10.00.results_pseudobulk_tissue.md`, Fig. 2f; Methods: `content/06.00.00.methods.md`) |
| cNMF paper (Kotliar 2019) | `/home/miltondp/projects/pivlab/ai-comp-exp/bib/Kotliar2019/` (`Kotliar2019.pdf`, summary `Kotliar2019.md`, code `code/`, tutorials `code/Tutorials/`) |
| CSI-GEP paper (Liu 2025) | `/home/miltondp/projects/pivlab/ai-comp-exp/bib/Liu2025/` (`Liu2025.pdf`, summary `Liu2025.md`, code `code/`, simulator `code/simulations.py`) |
| cNMF package used to run it | `/home/miltondp/projects/pivlab/ai-comp-exp/lib/cNMF/src` (v1.7.1; `Preprocess` does Harmony batch correction) |
| scsim (the cNMF paper's simulator) | github.com/dylkot/scsim; not cloned yet (1.1: clone into `lib/scsim` at a pinned commit) |
| scsim2 (Kotliar's newer simulator) | `lib/scsim2` (symlink to the `consensus-lvs` clone, pinned) |
| Earlier work | branch `consensus-lvs`, its `PLAN.md` (Phase 4; Log 2026-12-05 to 12-06) |

## How to resume

1. Read Status (the **Next** line), then the last Log entries, then "How we work".
2. Read Key facts before running anything; read Deviations before reporting any result.
3. Scratch code lives in the nested git repo `data/sc_programs/scratch/` ("Step workflow"); its `README.md` says what each script did, which ones are reused, and their known debt. Run scripts from the worktree root, in the env each script's docstring names.

## How we work

The rules in CLAUDE.md ("How we work") apply. These add to them; they merge the lessons of `consensus-lvs`'s `COLLAB_LOG.md` up to 2026-12-07. New lessons go to this worktree's `COLLAB_LOG.md`.

1. **Published methods as published.** Before using a published method, pipeline or simulator, reproduce the paper's own result with its code, preprocessing and settings (a gate step). Bring up the standard preprocessing myself; Milton may not mention it. Any deviation (our own construct, a changed setting, a skipped step) is agreed first, then recorded in **Deviations** (what, why, which results depend on it) and named in every report that uses it. That table is also the source for the manuscript's Methods text.
2. **Before running:** state the idea, the smallest experiment that tests it, and the result that would kill it. After a positive result, propose the cheapest test that could still kill it, before building anything bigger.
3. **QC the inputs first** (fits, datasets, gene sets): distributions, degenerate cases (single-gene LVs, duplicates), a few examples by eye. Report it before building on it.
4. **Labels come from databases, not memory.** Name programs by tests against curated sets (identity: cell-type markers such as Azimuth / CellMarker; activity: MSigDB Hallmark, then GO BP), with a gene-shuffled null. No rule rests on a hand-typed gene list.
5. **Reports:** open with one line placing the result (claim → phase → step). Lead with the answer. Give every number its metric. Define coined terms and recap labels from earlier reports in a few words (e.g. "gate (cNMF matches the paper's Fig. 2)"). Say when a number is post hoc (chosen by looking at the test data). Explain single-cell terms briefly: Milton is not a single-cell specialist.
6. **Discuss before deciding.** When Milton comments on a plan, answer each point with a recommendation and wait for agreement before changing plan or code.
7. **Push back.** As an objective research assistant: if a request looks scientifically wrong or risky, say so with the reason and an alternative before doing it; if Milton insists after hearing it, do it his way.
8. **Stay on the thread.** When a step answers its question, stop and propose moving on. Before a side question, say it is one and what it adds to the main question.
9. **Unattended runs stay simple:** run the tool as published, stop at the first clear answer, record it here; don't debug or extend without Milton.
10. **Don't assume Milton's capacity** (deadlines, reading time). Estimate compute cost instead (anything over about 10 min, much RAM or disk).

### Step workflow (code)

- Scratch code is versioned in a **nested git repo** at `data/sc_programs/scratch/` (inside the gitignored `data/`; local only, never pushed). It tracks `code/` only; outputs and `prev/` (read-only links to earlier results) are ignored.
- Starting a step: `git -C data/sc_programs/scratch switch -c step-<n>-<topic>` from scratch `main`.
- Ending a step: Milton asks for /simplify and/or a code review over both repos (this worktree's diff and the scratch step branch); then commit on the step branch. When the step is ticked, merge into scratch `main` and record the scratch commit hash in the Log entry.
- Commit (either repo) only when Milton asks. Code moves into the Snakemake pipeline only when a result goes into the manuscript (CLAUDE.md, "New analysis").

## Status

**Next:** 1.1 (reproduce the cNMF paper's simulation). First agree with Milton on the items marked *(to agree)* in 1.1.

**Deadline:** collaborator meeting Friday 2026-12-11: present Phase 1 results (Phase 2 if ready).

**Blocked on:** nothing.

### Phase 1: Simulations, all manuscript methods (first main result)

Idea: on simulated single cells with known programs, summed to per-donor pseudobulk, bulk methods recover an activity program once its usage varies enough between donors. Measure where each manuscript method stands as the data get harder.

Batch effects: neither scsim2 nor the CSI-GEP simulator models batches (checked 2026-12-07), so Phase 1 follows the paper without batches (Milton, 2026-12-07). Real data with batches is Phase 2.

- [ ] 1.1 **Gate: reproduce the cNMF paper's simulation.** The paper's simulator **scsim** at the paper's settings (15k cells, 25k genes, 13 identity + 1 activity program of 1,000 genes in 30% of the cells of 4 types, usage U(0.1, 0.7), 6% doublets, DE probability 2.5%, DE location 1.0 / 0.75 / 0.5, 20 replicates per level), preprocessed as their simulated-data tutorial (counts straight into `cnmf.prepare`, no extra QC), cNMF as published (2,000 overdispersed genes, K from their stability/error plot, density threshold 0.03 as the paper's simulation; the tutorial uses 0.1; Milton, 2026-12-07). Then **scsim2 vs scsim** at the same settings: gate metric, and the data's own properties (library sizes, DE distribution, program genes). Simulator decision (Milton, 2026-12-07): later steps use scsim2 if it does what we need; a substantial difference from scsim is a finding that shapes them (record it in Key facts or Deviations). *Check:* (a) scsim: every program recovered at Pearson r > 0.8 against the true program, as their Fig. 2b/d; (b) scsim2 matches (a), or the difference is explained. *(to agree, before running)*:
  - **Metric (recommended):** Kotliar's measure, the published gene-level precedent: per true program, best Pearson r of any inferred program or LV with it over genes; "recovered" at r > 0.8. Plus **precision**: share of a method's LVs (after QC) that match some true program (answers "LVs that are not real programs"). Saelens' F1rprr / F-aucodds dropped here (more complex; designed for regulatory modules). Open: in `consensus-lvs` 4.2 even the oracle (true usages) reached only r ≈ 0.75 against log DE, so the truth vector (true spectrum vs log DE) and threshold are fixed here, following Kotliar.
  - **K for bulk methods (recommended):** recovery over a K grid, plus at each method's K as the manuscript chooses it.
- [ ] 1.2 **Add donors** (Deviation D1): the donor layer of `code/sim.py` (donor proportions, per-donor activity prevalence) on top of the 1.1 settings; pseudobulk per donor, preprocessed with the manuscript's `scripts/pseudobulk/preprocess.R`. *Check:* the donor layer matches its settings; CLAMPbase reproduces the `consensus-lvs` 4.2 numbers on the old settings.
- [ ] 1.3 **All manuscript methods** (`workflow/config/pseudobulk.yaml` `methods:`): CLAMPbase, CLAMPfull, PLIER, PCA, NMF, ICA (plus ICA_paper, Deviation D3), Flashier, MOFA-FLEX, GSSig, CoGAPS, through the manuscript's scripts in `scripts/pseudobulk/`. Prior-informed methods need gene sets but simulated genes are anonymous: proposal D2 *(to agree)*. Estimate cost first (CoGAPS took 12–81 min per fit in `consensus-lvs` 3.4a).
- [ ] 1.4 **Harder data:** a few levels on each axis: donor variation of the activity program (have 1x / 2x / 4.5x), number of donors, DE strength (the paper's DE location levels). Controls: scenario `none` (no donor variation in the activity program: nothing should be recovered); gene-shuffled LVs (null for r). Replicates per level *(to agree)*.
- [ ] 1.5 Summary for Friday: recovery and precision vs difficulty per method; a draft Methods paragraph from Deviations.

### Phase 2: Real single-cell data with a silver standard

Idea: cNMF on the single cells finds programs (identity and activity); those whose usage varies between donors are a silver standard that bulk methods should recover from the pseudobulk. Programs flat across donors are invisible to any bulk method, so they are not ground truth.

- [ ] 2.1 **Gate: cNMF tutorials as published:** `analyze_pbmc_example_data.ipynb` and `analyze_batcheffectcorrect_BaronEtAl.ipynb` (`Preprocess` with Harmony). *Check:* our outputs match theirs.
- [ ] 2.2 **Perez2022** (lupus vs healthy PBMC; manuscript dataset): raw h5ad from pico (Key facts); standard QC and Harmony on its batch variable as in the tutorial, then cNMF; label programs from databases. Expected positive control: an interferon program that varies with disease. Silver-standard rule (which programs vary between donors) *(to agree; keep it simple)*.
- [ ] 2.3 Bulk methods on the Perez2022 pseudobulk: recovery and precision as in Phase 1. Controls *(to agree)*:
  - Negative: pseudobulk from cells shuffled among donors within each cell type (keeps composition, removes donor-level activity): activity programs should disappear from the LVs. Gene-shuffled LVs as the null for r.
  - Unmatched LVs are not automatically false positives on real data: the silver standard is incomplete, and bulk also sees donor-level signals with no cell program (sex genes, genotype-driven genes, batch). Report them with database labels and donor covariates (sex, batch, disease).
- [ ] 2.4 Other manuscript single-cell datasets (`pseudobulk.yaml`): Mathys2023 / Xiong2023 (brain), Heart_Datar2026, Lung_Sikkema2023, OneK1K (redone with the standard preprocessing).

### Later / future ideas
- CLAMP at the single-cell level (low priority; Milton, 2026-12-07).
- Simulations with batch effects (not in scsim2: our addition, a deviation).
- Consensus / ensemble LVs: parked on branch `consensus-lvs` (hierarchical consensus gained on synthetic data and tied single runs on real data).

## Results carried over from `consensus-lvs` (its Phase 4)

These used our donor layer (sim) and, on OneK1K, **no batch correction** (cNMF's recommended Harmony step was skipped), plus our own constructs (visibility, noise floor, pool share). The OneK1K part is preliminary; Phase 2 redoes it the standard way.
- **Sim (scsim2 + donor layer; 200 donors x 200 cells, 10 identity + 2 activity programs):** bulk LVs recover identity programs (= cell-type proportions). They recover the varying activity program only above a threshold of donor variation not explained by proportions: fails at 1x, 2x only at a larger K, at 4.5x CLAMPbase r 0.79 = the oracle (score with the true usages). Training K on all programs picks K 10 and hides activity programs, so K must be chosen per program type.
- **OneK1K (healthy PBMC, 980 donors, 75 sequencing pools):** most donor-variable cNMF programs were technical (immediate-early genes; the pool explained 70% of their donor variation). An interferon (ISG) program was the clean candidate: bulk LVs (CLAMPbase, NMF, ICA_paper) tracked it at K 30 (partial r 0.86–0.93 after removing proportions, null 0.10) but not at K 15. cNMF found it only at K 60 on 5,000 genes; CSI-GEP (as published) found identity programs only (its database labels used a smaller ORA universe than the cNMF ones; see the scratch README).
- Code: `data/sc_programs/scratch/code/` (first commit of the scratch repo). Outputs: `data/sc_programs/scratch/prev/{sim,onek1k}` (read-only links).

## Deviations from published methods

| ID | What | Why | Affects | Status |
|---|---|---|---|---|
| D1 | Donor layer on scsim2 (`code/sim.py`): donor cell-type proportions ~ Dirichlet, per-donor activity prevalence ~ Beta; replaces scsim2's usage step | Neither scsim2 nor the CSI-GEP simulator has donors; bulk needs them | Phase 1 from 1.2 | Used in `consensus-lvs` 4.2; re-agree in 1.2 |
| D2 | Prior for prior-informed methods on simulated data: planted program gene sets, partly corrupted, plus decoy sets; shuffled prior as control | Simulated genes are anonymous; CLAMPfull / PLIER / MOFA-FLEX need gene sets | 1.3 onward | Proposed, to agree |
| D3 | ICA_paper (FastICA, genes as observations, sources as loadings) reported next to the manuscript ICA (samples as observations, mixing matrix as loadings) | The Saelens benchmark used the former; the manuscript orientation scored 5.7 vs 13.2 there (`consensus-lvs` 3.4a) | Every ICA result | Reference only; manuscript ICA unchanged |
| D4 | scsim2's `get_usages` overwrites `activity_pct` (activity programs 2+ get the wrong prevalence); our donor layer sets usages instead | Bug in scsim2 | Sims with more than one activity program | Avoided by D1 |

## Key facts

- **Worktree setup (2026-12-07):** `lib/{CLAMP,module-evaluation,scsim2}` and `data/module_eval` are symlinks to the `consensus-lvs` checkout (`/home/miltondp/projects/clamp/clamp-analyses`); don't write into them. `data/pathways/` is tracked (MSigDB, Azimuth, CellMarker); only the gitignored `go_bp.Hs.symbols.gmt` is a symlink to that checkout. Scratch code imports `scripts/consensus_eval/cev.py` (ORA) and `scripts/module_eval/mev.py`, which is why this branch starts from `consensus-lvs`. `code/fits.sh` now `cd`s to this worktree's root (it hardcoded the old checkout).
- **Envs:** `clamp-analyses` (R + Python; cNMF with `PYTHONPATH=/home/miltondp/projects/pivlab/ai-comp-exp/lib/cNMF/src`); `module-eval` (py 3.9; `code/icapaper.py`, `code/score.py`); CSI-GEP: `csi-gep` (GPU) and `csi-gep-r`, code in `ai-comp-exp/lib/CSI-GEP`.
- **cNMF (paper + package):** programs are identity (one cell type) or activity (across types). Paper settings: sklearn NMF, random init, tol 1e-4, max 400 iterations; outlier filter rho 0.3, tau per dataset; K-means then per-gene median; NNLS usages; refit on all genes (TPM). Use `gene_spectra_score` (all genes) for top genes and scoring. The paper reports that batch effects split programs by donor and says to batch-correct first; the package's `Preprocess` does it with Harmony.
- **Bulk fits** (from `code/fits.sh`; N = `norm.csv`, O = output dir with `k.csv`): CLAMPbase `Rscript scripts/pseudobulk/clamp.R --norm N --k O/k.csv --base-dir O --full-dir O --model base --seed 0`; NMF / PCA / ICA `python scripts/pseudobulk/pca_nmf_ica.py --norm N --k O/k.csv --models-dir O --method NMF --flat-output --seed 0` (`clamp-analyses`); ICA_paper `python data/sc_programs/scratch/code/icapaper.py --norm N --k K --seed 0 --out O` (`module-eval`). Pseudobulk preprocessing: `scripts/pseudobulk/preprocess.R --input-scale cpm --mean-cutoff 0.5 --var-cutoff 0.1 --seed 123` (manuscript settings, `pseudobulk.yaml`).
- **Manuscript single-cell data:** on pico (`dbmila`; password, so open a shared connection first: `ssh -fN -o ControlMaster=yes -o ControlPath=~/.ssh/cm-dbmila -o ControlPersist=8h dbmila`, then `-o ControlPath=~/.ssh/cm-dbmila`). Raw: `/pividori_lab/marc_projects/clamp-analyses/data/pseudobulk/raw/` (e.g. `PBMC_Perez2022/PBMC_Perez2022_raw.h5ad`); processed `.../data/pseudobulk/`. Not on this machine; copy each before its step. Local OneK1K (Zenodo release): `/home/miltondp/projects/pivlab/other/lv-qtl-exploration/data/zenodo/OneK1K_updated_14_celltypes_980_donors.h5ad`; its gene symbols carry a leading space.
- Hardware: 32 cores, 125 GB RAM, RTX 4090 24 GB.

## Log

- 2026-12-07: Worktree and plan created from `consensus-lvs` (its Phase 4 results above). Scratch code copied into the nested repo `data/sc_programs/scratch/` (scratch commit `2bfb24b`); old outputs linked read-only under `prev/`. Checked: scsim2 and the CSI-GEP simulator have no batch effects; our OneK1K cNMF run skipped the recommended Harmony batch correction.
- 2026-12-07: Review before 1.1 (/code-review, /simplify; scratch commits `6b55952`, `a4e675d` on `main`). Fixed: `data/pathways` setup (stray nested link, missing GO BP), `fits.sh` stale scratchpad path, `score.py` (baseline-cache race and key, `best_lv` off by one after dropping zero-SD LVs). The carried-over results are unaffected: all fits are scored, there are no NaN, and no zero-SD cNMF columns. Added the scratch `README.md` (script status, known debt). 1.1 now runs scsim for the gate, then compares scsim2 with it; density threshold 0.03 (Milton).
