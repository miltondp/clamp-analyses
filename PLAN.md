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
| scsim (the cNMF paper's simulator) | `lib/scsim` (own clone of github.com/dylkot/scsim at `2001165`, gitignored; env `scsim-py37`) |
| eLife Fig. 2 source data (exact Fig. 2b/d/e numbers, the paper's seeds) | `data/sc_programs/scratch/gate/paper/` (`elife-43803-fig2-data1-v2.zip`, unzipped; `seeds.csv`) |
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
11. **Use the repo's code when it exists** (Milton, 2026-12-07): call it, or check that ours matches it; write our own only when nothing fits, and say why in the scratch README. Marc reviews this branch before it merges (Phase 3), and running his code on data with known truth also reviews it: report anything it gets wrong.

### Step workflow (code)

- Scratch code is versioned in a **nested git repo** at `data/sc_programs/scratch/` (inside the gitignored `data/`; local only, never pushed). It tracks `code/` and `README.md`; outputs and `prev/` (read-only links to earlier results) are ignored.
- Starting a step: `git -C data/sc_programs/scratch switch -c step-<n>-<topic>` from scratch `main`.
- Ending a step: Milton asks for /simplify and/or a code review over both repos (this worktree's diff and the scratch step branch); then commit on the step branch. When the step is ticked, merge into scratch `main` and record the scratch commit hash in the Log entry.
- Commit (either repo) only when Milton asks. Code moves into the Snakemake pipeline only when a result goes into the manuscript (CLAUDE.md, "New analysis").

## Status

**Next:** plan 1.3 with Milton (scratch: branch `step-1-3-<topic>` from scratch `main`). Open for 1.3:
- Pseudobulk through Marc's `scripts/pseudobulk/build_pseudobulk.py` (agreed, Milton 2026-12-07; it matches `sim.py`'s, Log): `sim.py` always saves the cells, and its own pseudobulk goes.
- Truth vector for bulk LVs: 4.2 scored LV loadings against the true log DE ratio (`score.py`); the gate used (iii) for cNMF (Key facts). Pick one, or both.
- Test data: 1.2 built rep 1 only (`none`, `1x`, `2x`); 4.2 chose K and cutoff on rep 1 and tested on rep 2.
- Donor-variation levels: 1x and 2x exist; 4.2's 4.5x also put A1 in more cell types, which the gate settings fix at types 1–4.

**Deadline:** collaborator meeting Friday 2026-12-11: present Phase 1 results (Phase 2 if ready).

**Blocked on:** nothing.

### Phase 1: Simulations, all manuscript methods (first main result)

Idea: on simulated single cells with known programs, summed to per-donor pseudobulk, bulk methods recover an activity program once its usage varies enough between donors. Measure where each manuscript method stands as the data get harder.

Batch effects: neither scsim2 nor the CSI-GEP simulator models batches (checked 2026-12-07), so Phase 1 follows the paper without batches (Milton, 2026-12-07). Real data with batches is Phase 2.

- [x] 1.1 **Gate: reproduce the cNMF paper's simulation.** scsim (pinned `2001165`, unmodified, env `scsim-py37`) at the paper's settings: 15k cells, 25k genes, 13 identity + 1 activity program (1,000 genes, in 35% of the cells of 4 types, D5; usage U(0.1, 0.7)), 6% doublets, DE probability 2.5%, DE location 1.0 / 0.75 / 0.5, 20 sims per level; the paper's cell/gene filter; cNMF as published (2,000 over-dispersed genes, 200 replicates, K 14, density threshold 0.03). Then scsim2 vs scsim at the same settings. *Result:* scsim 19 / 13 / 6 of 20 recover the activity program (r > 0.8) vs the paper's Fig. 2d 20 / 16 / 6 (Fisher p ≥ 0.48); scsim2 as published 14 / 7 / 1, explained by its ≈ 625 activity genes; with ≈ 1,000 (D6) 16 / 20 at DE 0.75. Details: Log, Key facts.
  - **Metric (agreed for all of Phase 1, Milton 2026-12-07):** Kotliar's measure: per true program, best Pearson r of any inferred program or LV with it over genes; "recovered" at r > 0.8. Plus **precision** (from 1.3): share of a method's LVs (after QC) that match some true program. Truth vector: fixed in 1.1b from the truth alone, before any cNMF run: the Fig. 5 legend's (iii) (Key facts).
- [x] 1.2 **Add donors** (Deviations D1, D6, D7): the donor layer of `code/sim.py` on the 1.1 gate settings, with mean activity prevalence 0.35 (D5), ≈ 1,000 activity genes (D6), 200 donors x 200 cells and no doublets (D7) (Milton, 2026-12-07); pseudobulk per donor, preprocessed with the manuscript's `scripts/pseudobulk/preprocess.R`. *Check:* the donor layer matches its settings; `sim.py`'s old defaults rebuild the `consensus-lvs` 4.2 data and CLAMPbase refits match. *Result:* all checks pass; cNMF on the `2x` cells recovers all 14 programs (activity r 0.98). Details: Log.
- [ ] 1.3 **All manuscript methods** (`workflow/config/pseudobulk.yaml` `methods:`; recovery over a K grid, plus at each method's K as the manuscript chooses it; recommended, to agree): CLAMPbase, CLAMPfull, PLIER, PCA, NMF, ICA (plus ICA_paper, Deviation D3), Flashier, MOFA-FLEX, GSSig, CoGAPS, through the manuscript's scripts in `scripts/pseudobulk/`. Prior-informed methods need gene sets but simulated genes are anonymous: proposal D2 *(to agree)*. Estimate cost first (CoGAPS took 12–81 min per fit in `consensus-lvs` 3.4a).
- [ ] 1.4 **Harder data** (through scsim2 settings; Milton, 2026-12-07): a few levels on each axis: donor variation of the activity program (have 1x / 2x / 4.5x), number of donors, DE strength (the paper's DE location levels), activity gene count (D6 baseline ≈ 1,000; 625 already lowers cNMF's recovery, 1.1e). Controls: scenario `none` (no donor variation in the activity program: nothing should be recovered); gene-shuffled LVs (null for r). Replicates per level *(to agree)*.
- [ ] 1.5 Summary for Friday: recovery and precision vs difficulty per method; a draft Methods paragraph from Deviations.

### Phase 2: Real single-cell data with a silver standard

Idea: cNMF on the single cells finds programs (identity and activity); those whose usage varies between donors are a silver standard that bulk methods should recover from the pseudobulk. Programs flat across donors are invisible to any bulk method, so they are not ground truth.

- [ ] 2.1 **Gate: cNMF tutorials as published:** `analyze_pbmc_example_data.ipynb` and `analyze_batcheffectcorrect_BaronEtAl.ipynb` (`Preprocess` with Harmony). *Check:* our outputs match theirs.
- [ ] 2.2 **Perez2022** (lupus vs healthy PBMC; manuscript dataset): raw h5ad from pico (Key facts); standard QC and Harmony on its batch variable as in the tutorial, then cNMF; label programs from databases. Expected positive control: an interferon program that varies with disease. Silver-standard rule (which programs vary between donors) *(to agree; keep it simple)*.
- [ ] 2.3 Bulk methods on the Perez2022 pseudobulk: recovery and precision as in Phase 1. Controls *(to agree)*:
  - Negative: pseudobulk from cells shuffled among donors within each cell type (keeps composition, removes donor-level activity): activity programs should disappear from the LVs. Gene-shuffled LVs as the null for r.
  - Unmatched LVs are not automatically false positives on real data: the silver standard is incomplete, and bulk also sees donor-level signals with no cell program (sex genes, genotype-driven genes, batch). Report them with database labels and donor covariates (sex, batch, disease).
- [ ] 2.4 Other manuscript single-cell datasets (`pseudobulk.yaml`): Mathys2023 / Xiong2023 (brain), Heart_Datar2026, Lung_Sikkema2023, OneK1K (redone with the standard preprocessing).

### Phase 3: Merge into `main` (Marc reviews)

Idea: what goes into the manuscript leaves the scratch repo and enters the pipeline (rule 11).

- [ ] 3.1 Inventory: for each scratch script behind a manuscript result, the repo code that does the same job (used, or checked to match), or why none fits.
- [ ] 3.2 Port into the pipeline as CLAUDE.md "New analysis" says (scripts in `scripts/<area>/`, rule, config, tests, notebook). The Deviations table becomes the Methods text.
- [ ] 3.3 Pull request to `main` (origin), for Marc's review.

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
| D1 | Donor layer on scsim2 (`code/sim.py`): donor cell-type proportions ~ Dirichlet(10 x uniform), cells per donor ~ Multinomial, per-donor activity prevalence ~ Beta (mean 0.35); replaces scsim2's usage step | Neither scsim2 nor the CSI-GEP simulator has donors; bulk needs them | Phase 1 from 1.2 | Agreed (Milton, 2026-12-07; on the gate settings in 1.2) |
| D2 | Prior for prior-informed methods on simulated data: planted program gene sets, partly corrupted, plus decoy sets; shuffled prior as control | Simulated genes are anonymous; CLAMPfull / PLIER / MOFA-FLEX need gene sets | 1.3 onward | Proposed, to agree |
| D3 | ICA_paper (FastICA, genes as observations, sources as loadings) reported next to the manuscript ICA (samples as observations, mixing matrix as loadings) | The Saelens benchmark used the former; the manuscript orientation scored 5.7 vs 13.2 there (`consensus-lvs` 3.4a) | Every ICA result | Reference only; manuscript ICA unchanged |
| D4 | scsim2's `get_usages` overwrites `activity_pct` (activity programs 2+ get the wrong prevalence); our donor layer sets usages instead | Bug in scsim2 | Sims with more than one activity program | Avoided by D1 |
| D5 | Activity program in 35% of eligible cells, not the 30% of the paper's Methods text | The paper's own example sim (Fig. 2a source data) has 35.4%, and scsim's run scripts default to `progcellfrac = .35`; at 30% the gate failed (17 / 11 / 3 of 20), at 35% it passed (19 / 13 / 6) | 1.1 gate and every sim built on its settings | Agreed (Milton, 2026-12-07) |
| D6 | scsim2 activity program with `activity_deprob` 0.04 (≈ 1,000 genes, as scsim and the cNMF paper), not scsim2's default (the identity DE probability, 2.5%, ≈ 625 genes) | With 625 genes cNMF recovers the activity program much less often than in the paper (1.1e: 14 / 7 / 1 vs scsim 19 / 13 / 6); with ≈ 1,000 it matches (16 / 20 at DE 0.75, paper 16). Keeps later steps on the validated baseline; the gene count becomes a difficulty axis in 1.4 | Every scsim2 sim from 1.2 on | Agreed (Milton, 2026-12-07) |
| D7 | No doublets in the donor sims (the gate sims have 6%) | Our donor layer bypasses scsim2's `simulate()`, which makes the doublets; pseudobulk averages ≈ 200 cells per donor, so doublets barely change donor means, and adding them would be more of our own code | Every donor sim from 1.2 on | Agreed (Milton, 2026-12-07) |

## Key facts

- **Worktree setup (2026-12-07):** `lib/{CLAMP,module-evaluation,scsim2}` and `data/module_eval` are symlinks to the `consensus-lvs` checkout (`/home/miltondp/projects/clamp/clamp-analyses`); don't write into them. `data/pathways/` is tracked (MSigDB, Azimuth, CellMarker); only the gitignored `go_bp.Hs.symbols.gmt` is a symlink to that checkout. Scratch code imports `scripts/consensus_eval/cev.py` (ORA) and `scripts/module_eval/mev.py`, which is why this branch starts from `consensus-lvs`. `code/fits.sh` now `cd`s to this worktree's root (it hardcoded the old checkout).
- **Envs:** `clamp-analyses` (R + Python; cNMF with `PYTHONPATH=/home/miltondp/projects/pivlab/ai-comp-exp/lib/cNMF/src`); `module-eval` (py 3.9; `code/icapaper.py`, `code/score.py`); CSI-GEP: `csi-gep` (GPU) and `csi-gep-r`, code in `ai-comp-exp/lib/CSI-GEP`.
- **cNMF (paper + package):** programs are identity (one cell type) or activity (across types). Paper settings: sklearn NMF, random init, tol 1e-4, max 400 iterations; outlier filter rho 0.3, tau per dataset; K-means then per-gene median; NNLS usages; refit on all genes (TPM). Use `gene_spectra_score` (all genes) for top genes and scoring. The paper reports that batch effects split programs by donor and says to batch-correct first; the package's `Preprocess` does it with Harmony.
- **Bulk fits** (from `code/fits.sh`; N = `norm.csv`, O = output dir with `k.csv`): CLAMPbase `Rscript scripts/pseudobulk/clamp.R --norm N --k O/k.csv --base-dir O --full-dir O --model base --seed 0`; NMF / PCA / ICA `python scripts/pseudobulk/pca_nmf_ica.py --norm N --k O/k.csv --models-dir O --method NMF --flat-output --seed 0` (`clamp-analyses`); ICA_paper `python data/sc_programs/scratch/code/icapaper.py --norm N --k K --seed 0 --out O` (`module-eval`). Pseudobulk preprocessing: `scripts/pseudobulk/preprocess.R --input-scale cpm --mean-cutoff 0.5 --var-cutoff 0.1 --seed 123` (manuscript settings, `pseudobulk.yaml`).
- **Manuscript single-cell data:** on pico (`dbmila`; password, so open a shared connection first: `ssh -fN -o ControlMaster=yes -o ControlPath=~/.ssh/cm-dbmila -o ControlPersist=8h dbmila`, then `-o ControlPath=~/.ssh/cm-dbmila`). Raw: `/pividori_lab/marc_projects/clamp-analyses/data/pseudobulk/raw/` (e.g. `PBMC_Perez2022/PBMC_Perez2022_raw.h5ad`); processed `.../data/pseudobulk/`. Not on this machine; copy each before its step. Local OneK1K (Zenodo release): `/home/miltondp/projects/pivlab/other/lv-qtl-exploration/data/zenodo/OneK1K_updated_14_celltypes_980_donors.h5ad`; its gene symbols carry a leading space.
- **cNMF paper, code vs text (found in 1.1):** (1) activity in 35% of cells, not 30% (D5). (2) The paper's seeds don't rebuild its datasets with scsim `2001165` (the first cell of their example sim never matches), so scsim changed after the paper; our 60 sims are new draws at the same settings. (3) Doublets: the Methods sum two cells' counts and down-sample to the larger library; scsim's code averages the two cells' means 50/50 and keeps the first cell's library size. (4) Fig. 2e's FDR is the observed false-discovery share along the ranked gene list (truth known: FC ≥ 2 true, FC = 1 false, 1–2 ignored), not Benjamini–Hochberg.
- **Gate truth vector (1.1b, Fig. 5 legend):** true program means on cNMF's 2,000 over-dispersed genes divided by each gene's counts SD, against the consensus spectra (`code/gate_score.py`). Raw program means don't separate programs well (median r between true programs 0.94 on the pilot, 0.69 on the 35% sim of the same seed; with (iii) 0.22–0.25).
- **scsim2 vs scsim (1.1e):** for cNMF recovery they differ only in the activity program's gene count (D6). Other code differences, which didn't change recovery at DE 0.75 (only level tested with D6): scsim2's activity genes can also be identity-DE (≈ 28%); it mixes unnormalized spectra; its doublets add and renormalize usages, so some doublets outside types 1-4 carry the activity. Its truth means are geneparams columns `Identity_<g>.genemean`, `Activity_1.genemean` (`code/scsim2_run.py` renames them to scsim's).
- **Why the activity program is the hard one:** only about 74 of its 1,000 genes are among cNMF's 2,000 over-dispersed genes (pilot). DE location 1.0 means a mean log2 fold change of 1.67 (median FC 2.83, 66% of DE genes with FC ≥ 2).
- Hardware: 32 cores, 125 GB RAM, RTX 4090 24 GB.

## Log

- 2026-12-07: Worktree and plan created from `consensus-lvs` (its Phase 4 results above). Scratch code copied into the nested repo `data/sc_programs/scratch/` (scratch commit `2bfb24b`); old outputs linked read-only under `prev/`. Checked: scsim2 and the CSI-GEP simulator have no batch effects; our OneK1K cNMF run skipped the recommended Harmony batch correction.
- 2026-12-07: Review before 1.1 (/code-review, /simplify; scratch commits `6b55952`, `a4e675d` on `main`). Fixed: `data/pathways` setup (stray nested link, missing GO BP), `fits.sh` stale scratchpad path, `score.py` (baseline-cache race and key, `best_lv` off by one after dropping zero-SD LVs). The carried-over results are unaffected: all fits are scored, there are no NaN, and no zero-SD cNMF columns. Added the scratch `README.md` (script status, known debt). 1.1 now runs scsim for the gate, then compares scsim2 with it; density threshold 0.03 (Milton).
- 2026-12-07: 1.1 planned against the paper (PDF Fig. 2, Methods; scsim repo). Corrected: the gate target is Fig. 2d (activity program, % of replicates: ≈ 100 / 80 / 30%), not "every program"; preprocessing is the paper's filter (cells ≥ 1,000 UMIs, genes in ≥ 1/500 cells), not raw counts; 200 replicates, K 14. scsim needs pandas < 1.0 (`.ix`): old env, code unmodified. Truth vector fixed from the truth alone (1.1b). Cost ≈ 10–15 h unattended for 1.1d–e (pilot measures it). All agreed by Milton.
- 2026-12-07: 1.1a–d run (scratch branch `step-1-1-gate`; `code/{scsim_run,truth_check,cnmf_gate,gate_score}.py`, `gate_run.sh`; outputs `gate/scsim/`, `gate/scsim_pilot/`; paper source data `gate/paper/`). Exact targets from eLife Fig. 2 source data: cNMF activity r > 0.8 in 20 / 16 / 6 of 20 at DE 1.0 / 0.75 / 0.5; 61% sensitivity at 5% FDR (DE 1.0). Truth vector (1.1b): (iii), the Fig. 5 legend's (true means on cNMF's 2,000 genes / gene SD vs consensus spectra); true programs inter-correlate at median 0.22 vs 0.94 for raw means. **Gate fails:** ours 17 / 11 / 3 (95% intervals around the paper 20–20 / 12–19 / 2–10); identity programs match the paper (median r 0.95 / 0.93 / 0.89 vs 0.96 / 0.94 / 0.91); null r ≤ 0.14; sensitivity 56% at DE 1.0. Post hoc TPM-spectra variant: 19 / 11 / 4 (also fails). Likely cause: the paper's example sim has the activity program in 35.4% of eligible cells (run-script default 0.35), not the Methods' 30% (ours 30.3%). Also: the paper's seeds don't rebuild its datasets, and scsim's doublet code differs from the Methods text. Stopped for Milton (rule 9).
- 2026-12-07: 1.1d rerun with the activity program in 35% of eligible cells (observed 33–37%; `gate/scsim_p35/`; same seeds and cNMF settings). Ours 19 / 13 / 6 of 20 at DE 1.0 / 0.75 / 0.5 vs paper 20 / 16 / 6: 0.75 and 0.5 inside the intervals; **1.0 misses the degenerate 20–20 interval by one sim** (seed 29975, activity r 0.744, also 0.731 at 30%). Fisher test ours vs paper p = 1.0 / 0.48 / 1.0. Sensitivity at 5% FDR 62% (paper 61%); identity r unchanged; null r ≤ 0.12. Post hoc TPM variant: 20 / 15 / 8. Pass/fail call left to Milton: the pre-set rule cannot absorb any miss at a 100% target.
- 2026-12-07: **Gate (1.1d) accepted by Milton at 35%** (D5). Code-vs-text differences in Key facts. /simplify of the gate scripts: cNMF's own saved gene SDs in scoring (scores unchanged within 1e-6), sims 5 in parallel. Next: plan 1.1e in a new session.
- 2026-12-07: 1.1e planned and agreed: scsim2 `simulate()` as published (≈ 625 activity genes vs scsim's 1,000), Fisher pass rule vs scsim_p35. Pilot (seed 9485, DE 1.0; `code/scsim2_run.py`, `gate/scsim2_pilot/`; 1 min, 15 GB RAM): settings reproduced; 641 activity genes (180 also identity-DE), 77 in cNMF's 2,000 genes (scsim 82); activity r 0.84 vs 0.93 for scsim on the same seed.
- 2026-12-07: 1.1e run, 60 scsim2 sims (`gate/scsim2_p35/`, `compare_vs_scsim_p35.csv`; new `code/compare_sims.py`, checked on scsim 35% vs 30%: 19/13/6 vs 17/11/3, Fisher p 0.45-0.75). cNMF recovers the activity program (r > 0.8) in **14 / 7 / 1** of 20 sims at DE 1.0 / 0.75 / 0.5 vs scsim 19 / 13 / 6: **pre-set rule passes** (Fisher p 0.09 / 0.11 / 0.09), but lower at every level: Mann-Whitney on activity r p 0.0002 / 0.018 / 0.38 (medians 0.88 / 0.50 / 0.43 vs 0.93 / 0.86 / 0.52); post hoc pooled test across levels (Cochran-Mantel-Haenszel) p 0.0007, odds ratio 0.19; vs the paper's 20 / 16 / 6 Fisher p 0.02 / 0.01 / 0.09. Identity programs unchanged (median r 0.95 / 0.93 / 0.90), null r ≤ 0.09, cells kept the same. Likely cause: fewer activity genes (median 614-630 vs 1,000; 55-63 vs 77-86 in cNMF's 2,000 genes). Stopped for Milton (rule 9).
- 2026-12-07: 1.1e diagnostic (`gate/scsim2_dp04/`, `scsim2_run.py --activity-deprob 0.04`, 20 sims at DE 0.75, same seeds as `scsim2_p35`; rule fixed before the run). With ≈ 1,000 activity genes (median 994; 92 in cNMF's 2,000 genes) cNMF recovers the activity program in **16 / 20** (scsim 13, paper 16, scsim2 as published 7): vs scsim Fisher p 0.48, Mann-Whitney on activity r p 0.32 (median r 0.91 vs 0.86); vs scsim2 as published p 0.01 / 0.0006. **The gene count explains the 1.1e gap**; identity r, null r, cells kept unchanged. Scratch branch `step-1-1e-scsim2`.
- 2026-12-07: **1.1 ticked** (Milton): scsim reproduces the paper's Fig. 2d, and scsim2 reproduces scsim once its activity program has ≈ 1,000 genes. From 1.2 on scsim2 runs with `activity_deprob` 0.04 (D6); the gene count is a difficulty axis for 1.4. /simplify of code and docs; scratch step branches merged into `main` (`130e6a7`).
- 2026-12-07: **1.2 done** (scratch `step-1-2-donors`; `code/sim.py` flags, `code/donor_qc.py`; outputs `donors/`, `regress42/`). Planned with Milton: gate settings + donor layer, no doublets (D7), seeds unchanged. `sim.py` defaults rebuild 4.2's `high_r1` byte for byte; CLAMPbase K 10 refits match (Z diff 1e-14).
  - New sims `none` / `1x` / `2x` (donor prevalence SD 0 / 0.15 / 0.30), rep 1, 2 min each; all QC within expectation (`donors/qc.csv`): 972 activity genes, visibility after proportions 0.008 / 0.021 / 0.044 (4.2: 1x 0.019, 2x 0.040); `preprocess.R` keeps ≈ 20,050 genes (800 activity genes); its K is 4 for `none` and hits its cap (49 = (200 − 1) / 4) for the others.
  - Kill test passed: cNMF (gate settings) on the `2x` cells recovers all 14 programs: activity r 0.98, identity median 0.98, null r ≤ 0.08, sensitivity 83% at 5% FDR (gate at DE 1.0: 0.93, 62%; likely more cells and no doublets, not tested).
- 2026-12-07: Committed 1.2 (scratch `1d38e42`, `af62b40` on `step-1-2-donors`, not merged). Check (rule 11): Marc's `build_pseudobulk.py` on the `2x` cells (`donors/2x_r1/marc_pb/`: a minimal config + cohort manifest, run unmodified) gives the same pseudobulk as `sim.py`, 0 difference over 25,000 genes x 200 donors; cell-type fractions identical; only the gene order differs (sorted by name). Note: some manuscript datasets (e.g. Brain_Mathys2023) use the lab's prepared export (`prepared_source`) rather than rebuilding. Added Phase 3 (merge into `main`, Marc reviews) and rule 11 (Milton).
- 2026-12-07: /simplify of 1.2 (outputs unchanged, rechecked): `sim.py --save-cells` writes only `cells.h5ad` (`cnmf_gate.py` reads it) plus `params.json`; `gate_score.py` takes any sim directory. Step branch merged into scratch `main` (`aa5c645`).
