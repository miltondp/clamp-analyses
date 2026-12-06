# PLAN: evaluating and improving consensus LVs (metaLVs / MGMs)

This is a living plan on branch `consensus-lvs`. Work through it one step at a time, across sessions.

## How to resume

1. Read this file. Find the first unchecked box in **Status**, and read the **Log**.
2. Read **Key facts** before touching rules, configs or `cluster_metalv.py`.
3. Run `snakemake --profile workflow/profiles/local --dry-run <target>` before any real run. The dry run must list only the current area's jobs (`cev_*` in Phase 2, `mev_*` in Phase 3): no unplanned CLAMP fits, no `technical_noise_*`, no `crispercas_*`.
4. When a step is done, tick its box and add a dated line to the **Log**.
5. Working style:
   - Follow "How we work" in CLAUDE.md: a plan for each step (idea, minimal experiment, kill criterion) before implementing it, short reports, and Log entries of 3–5 lines. Existing Log entries stay as they are.
   - Closely tied steps can be grouped, with a checkpoint between them.
   - Commit only when the user asks.
   - Analyze the input data before using it (user, 2026-12-05): quality-check every input (e.g. the CLAMP fits that feed consensus, the fits a benchmark scores) for degenerate cases such as single-gene LVs, and report what was found before building on it.

## Status

**Next:** 4.4b (OneK1K ground-truth benchmark): plan it with the user, starting with its first sub-step, the 5,000-gene cNMF rerun. 4.4a passed (ISG bulk pilot, 2026-12-06). 3.5 is closed (user, 2026-12-05). Later: human data (3.4c) and the full Saelens evaluation (Future idea 4), only if consensus is worth continuing.

**Blocked on:** nothing. Every legacy input is now staged in `data/legacy_archs4/` (see Key facts). The CLAMPfull per-run noise dirs were never found, but none of the steps need them any more.

Renumbered 2026-12-02: old Phases 3/4/5 are now 4/5/6, and 2.6 is now 5.1. Log entries before that date use the old numbers.
Renumbered 2026-12-05: Future idea 3 (single-cell programs) is the new Phase 4; old Phases 4/5/6 (ensembles, comparison, GTEx) are now 5/6/7, with their steps renumbered the same way (old 4.4 is 5.4, old 5.4 is 6.4, ...). Log entries before that date use the old numbers.

### Phase 0: Setup and data staging (local)
- [x] 0.1 Create the missing envs (`snakemake`, `gpu-kmeans`), register the kernel, and run `scripts/check_setup.py` (it also runs both `--check` pin scripts).
- [x] 0.2 Symlink `data/clamp_archs4` to the `ai-comp-exp` fits (md5 check skipped at the user's request; see Log).
- [x] 0.3 ~~Rsync the noise outputs and the legacy `00_mgm` outputs from pivlab01.~~ They aren't there. Instead, staged the old 4-rep and 6-rep consensus folders, the canonical S123 Z/summary and `gene_properties.csv` under `data/legacy_archs4/`. The 6-rep `noise_flags.csv` is the flag source (see Key facts).
- [x] 0.4 Export Z.csv, summary.csv and manifest.json from the 10 `.rds` files (`cev_export_run`). Check that the S123 export equals `data/legacy_archs4/canonical_S123/{Z,summary}.csv` byte for byte.
- [x] 0.5 Build the GO BP gmt for ORA if it is missing (`generate_archs4_go_bp_gmt`).

### Phase 1: Reproduce the existing consensus sets (stop if this fails)
- [x] 1.1 Scaffold the new area: config, `.smk`, Snakefile include and target, staging rules (`cev_zcache`, `cev_flags`, `cev_reproduce_set`, `cev_reproduction`; CLI `scripts/consensus_eval/run.py`).
- [x] 1.2 Check that the exported `Z_all.npz` has the same (model, LV) keys as the legacy `noise_flags.csv`, plus 18,423 genes with no NaNs (`cev_zcache_check`). There's no legacy `Z_all.npz` to compare against.
- [x] 1.3 Check that `cl_c050_m4_r015` equals `Z_4reps.csv` exactly, and that its members equal `data/legacy_archs4/consensus_4reps/mgm_mapping.csv`.
- [x] 1.4 Check that `cl_c050_m6_r025` equals `Z_6reps.csv`, and that its members equal `data/legacy_archs4/consensus_6reps/mgm_mapping.csv`. If they differ, the member lists show where.
- [x] 1.5 Notebook `00_reproduction`, kept short: an internal check, needed only because the legacy `Z_all.npz` and noise dirs were never found. Show the two `report/reproduction/*.csv` tables and one plot of clusters by number of runs spanned (`reproduce/{set}/cluster_model_count_distribution.csv`). Nothing in Phase 2 depends on it. It gets removed in 6.4.

### Phase 2: Real-data evaluation of the ARCHS4 consensus sets (done)
- [x] 2.1 `cev.py` metrics and unit tests (toy data).
- [x] 2.2 Computational metrics on Z_4reps, Z_6reps and the hierarchical grid (`cev_evaluate`).
- [x] 2.2b Revise the computational metrics after the 2026-11-26 review (see Key facts, "Metric review"):
  - A new "reproducible LV" definition: reciprocal best hit, cos ≥ 0.5, and top-gene Jaccard above the gene-permutation null, in ≥ `ceil(0.4 × n_runs) − 1` other runs.
  - `overlap_to_consensus` replaces `jac_to_consensus`.
  - Drop `iq` and `silhouette`.
  - Write a headline table.
  - Details are in Implementation, "Step 2.2b".
- [x] 2.2c Hierarchical clustering on top-gene overlap (`topj_*` sets): distance = 1 − Jaccard of each LV's top-185 positive genes, instead of cosine on raw loadings. Same grid machinery and the same evaluation. Grid `min_jac` [0.05, 0.1, 0.15, 0.2, 0.3] × both linkages × `min_frac` [0.3–0.6] (40 sets). Also added `recall_multi_c0.9` to the headline. Results are in the Log and Key facts.
- [x] 2.2d Wrap `CEV_SCRIPT` / `CEV_LIB` (`run.py`, `cev.py`) in `ancient()`, so code edits no longer rerun the cev area (166 jobs today, about 2k after 2.4). Results are in the Log and Key facts.
- [x] 2.4 Robustness: split-half and LORO for the hierarchical sets (both `hier_*` and `topj_*`), plus both nulls. Why first, and the decisions taken (2026-11-27): Implementation, "Step 2.4". Numbering is kept, so older references to "2.4" still mean split-half.
- [x] 2.3 Biological metrics: ORA, member pathway coherence, technical leakage. Details: Implementation, "Step 2.3". The ORA half covers **all 75 sets** (user, 2026-11-30: the vectorised ORA removed the cost that limited it to the shortlist). The GSEA half (R `fgsea`, "is it better than ORA?") comes after the ORA review and covers the benchmark and the shortlist only. Shortlist (user, 2026-11-27), still what the decision is made on:
  - `hier_complete_c070_f04`, `hier_complete_c060_f05`, `hier_average_c070_f04`, `hier_average_c060_f05`;
  - `topj_complete_j020_f05`, `topj_average_j030_f04`, `topj_average_j020_f04` (all `_r015_median`);
  - plus Z_4reps and Z_6reps (their twins) as references.
  - Biology has to break the tie: on reproducibility the two families are level for multi-gene modules (see Log).
  - Outcome (user, 2026-12-02): ticked. ORA (top-185, overlap >= 3) is the biology measure; fgsea did not beat it (Log, 2026-11-30). Biology does not break the hier/topj tie, so the choice stays open for Phase 3. **GSEA dropped (user, 2026-12-02): stick with ORA.** No further fgsea work (seed-averaged `rank0` not pursued), and `select_metalvs.py gsea-best` stays as it is. The GSEA code (`cev_gsea_*` / `cev_fgsea_*` rules, `gsea.py`, `fgsea.R`, `envs/fgsea.*`, `eval.bio.gsea`) was deleted; it is in commit f0ce10d if ever needed. Later steps use ORA only.
- [x] ~~2.5 Semi-synthetic benchmark.~~ Superseded (user, 2026-12-02) by Phase 3, which uses the published Saelens et al. 2018 benchmark and its ground truth instead of our own generator.

### Phase 3: External benchmark: Saelens et al. 2018 module-detection evaluation
Paper (Nat Commun 9:1090) and code are in `lib/module-evaluation/` (gitignored; code commit pinned in `workflow/config/module_eval.yaml`). It has ground truth: 2 GeneNetWeaver synthetic datasets (E. coli RegulonDB, yeast MacIsaac) and real E. coli, yeast and human (GTEx, TCGA, SEEK) datasets with known regulatory modules; 4 scores (recovery, relevance, recall, precision) as fold over permuted known modules; a training/test parameter protocol. ICA-based decomposition won there. Question: how well does each manuscript method (`pseudobulk.yaml` `methods:`) recover known modules, first alone and then with consensus?
- [x] 3.1 Stage and reproduce (stop if this fails). Data (Zenodo 5532578): check the size first and fetch only the archives needed, pinned in a `*_inputs.json` manifest fetched by `scripts/inputs/reference_inputs.py`. Reuse its `results/` (published scores, permuted-module baseline) instead of regenerating them. Build a Python env for the framework (py ≤ 3.9, Cython extensions, `cython-munkres`). Load `module_eval.yaml` in the Snakefile when the first rule needs it. Gate: rerun one of their ICA settings on one synthetic dataset and match their published score; keep the ICA loadings for 3.2.
- [x] 3.2 Explore (scratch script, no rules): one synthetic dataset, ICA (positive control, the 3.1 loadings) vs CLAMPbase, one seed, with the paper's permuted-module baseline as the null. CLAMPbase has no gene-set prior (Y + SVD only), so no leakage gate here. Includes the adapter that turns an LV loading matrix into modules (the paper's z-score cutoff; plus top-n% positive genes). Check: ICA through our adapter equals their ICA result. Details (adapter, metrics) settled with the user on 2026-12-02; see Log.
- [x] 3.3 Decide with the user whether to build. Build, with these settings (user, 2026-12-02, as recommended after 3.2):
  - Datasets: the two synthetic datasets (E. coli RegulonDB, yeast MacIsaac) first; real datasets later.
  - Prior-informed methods (CLAMPfull, PLIER, MOFA-FLEX, GSSig): synthetic genes are anonymised (`G1`…`G1509`), so they run only on the real datasets (`gsets/go.pkl`, `kegg.pkl`), hence later.
  - Adapter: one rule for every method: orient each LV's sign (heavier tail positive), keep the positive tail, z-score cutoff (`stdcutoff` grid 0.5–7). ICA's native both-tails rule only as the published reference.
  - Metric: F1rprr_permuted (mean over the known-module definitions) primary; F-aucodds (q <= 0.1, their code) secondary.
  - Parameters: the paper's training/test protocol over a K x cutoff grid for every method (K is the biggest lever: CLAMPbase K 22 scored 6.5 vs 11.8 at K 100).
  - Duplication: both metrics reward duplicate modules (3.2), so the 3.5 plan fixes a correction (deduplicate modules or match module counts) before consensus is compared with single runs.
- [x] 3.4 Single runs (3.4a and 3.4b done; 3.4c deferred): every manuscript method, one seed (the first of the 3.5 seeds, so 3.5 only adds the rest), on the chosen datasets; scores per dataset and module definition. Prior-informed methods: no leakage check (user, 2026-12-02); instead compare how well each uses its prior, i.e. prior-informed vs its prior-free counterpart (CLAMPfull vs CLAMPbase, ...): a well-used prior should recover more. Snakemake area `module_eval`, rule prefix `mev_`, config `workflow/config/module_eval.yaml` (CLAUDE.md "New analysis").
  - [x] 3.4a Prior-free methods (CLAMPbase, PCA, ICA, NMF, Flashier, CoGAPS) on the 2 synthetic datasets, K {25, 50, 100, 200, 300} x z cutoff 0.5–7, seed 0 (`module_evaluation` target; `output/module_eval/report/summary.csv`).
  - [x] 3.4b Real E. coli/yeast datasets with gene sets (`ecoli_colombos`, `ecoli_dream5`, `yeast_gpl2529`, `yeast_dream5`), every method, plus the prior-informed vs prior-free comparison. Prior = the framework's `gsets/go.pkl`; counterpart = the same method with a gene-shuffled GO prior (and CLAMPbase for CLAMPfull). Decision rule (fixed 2026-12-03): a method uses its prior if real-prior test F1rprr beats shuffled-prior by > 0.5 on both organisms. Plan settled 2026-12-03 (Log). First fix in `run.py score`: known modules are keyed by definition name only, so a dataset with several regulatory networks would overwrite one with another (no effect on 3.4a: one network per synthetic dataset). Both ICA orientations are reported (`ICA` = manuscript, `ICA_paper` = the paper's); changing the manuscript ICA is a future item ("Improvements to the CLAMP manuscript").
    - Outcome (user, 2026-12-05): closed. No prior method passes the rule; the GO prior gives no clear gain on regulatory modules, and no CLAMPfull option changes that (Log, 2026-12-05). The prior question is closed; it does not feed 3.5.
  - [ ] 3.4c **Deferred** (user, 2026-12-05): after 3.5 and Phase 4 (single-cell programs), and only if consensus is worth continuing; part of Future idea 4. Skip methods that are too slow on human data (e.g. CoGAPS). Human datasets (GTEx, TCGA, SEEK): the paper scores them by regulatory-circuit coverage (`ModevalCoverage`, aucodds_permuted), not known modules; needs that scorer, and fits are 4–19x the synthetic size (CoGAPS never converged on GTEx).
- [x] 3.5 Hierarchical consensus vs single runs (plan agreed with the user 2026-12-05; results in Log). **Closed (user, 2026-12-05):** consensus gains on synthetic data from every diversity source (seeds, subsamples, K), but ties with single runs on real data in every case (3.5b–d); 3.5e not run; the build items below wait until consensus is kept. The diversity idea moves to Phase 5. Scope: only the Phase 2 builders (hierarchical clustering of pooled LVs + median); ensembles (Phase 5) and cNMF-style combiners are tested later, so a fail here would mean "hierarchical consensus does not help", not "consensus does not help". Module rule: the paper's z-score rule (`--z-both`: both tails, one module per LV) is primary, positive tail secondary. Standard LV QC on every Z before scoring (drop all-zero LVs, drop an LV at |cos| > 0.9 to one already kept, flag top1_share > 0.5). Decision rule (fixed in advance): consensus test F1rprr (both tails) >= single-run median + 0.5, > single-run max, and both 5-fit halves > the median. Scratch only: `data/module_eval/scratch_consensus/`.
  - [x] 3.5a Seed diversity: 10 seeds, K 100, synthetic, NMF / ICA_paper / CLAMPbase, the 7 shortlist builders as a training parameter. NMF passes; ICA_paper has no seed diversity.
  - [x] 3.5b Data diversity: 80% sample subsamples, same setup, baseline = full-data single runs. All three pass.
  - [x] 3.5c Real-data pilot (user, 2026-12-05): 3.5b on `ecoli_dream5` + `yeast_dream5`. All three fail the rule (gains +0.04 to +0.38), but consensus F1rprr rises in all 6 method x data-type cases (3.5b + 3.5c). User's reading: positive about hierarchical consensus overall. Top-gene builders are the safer choice for dense non-negative LVs (NMF on real data: cosine builders merge a run's 100 LVs into 3–21).
  - [x] 3.5d K-diversity pilot (parameter diversity, step one; user, 2026-12-05). Idea: consensus over fits at several K beats the single run with K tuned, so K need not be chosen. Zero new fits: pool the existing 3.4 seed-0 fits at K 25/50/100/200/300 per method and dataset (`output/module_eval/fits/`), build with the 7 shortlist builders (training parameter), standard LV QC, score with `run.py score --z-both`. Methods NMF, ICA_paper, CLAMPbase; datasets the 2 synthetic + `ecoli_dream5` + `yeast_dream5`. 84 scores, about 15–20 min. Baseline: the K-tuned single run from the 3.4 protocol (K x cutoff, seed 0), with the K 100 seed spread from 3.5a / 3.5c as the noise scale. Rule (5 fits, so no halves): consensus test F1rprr (both tails) >= tuned single run + 0.5, on both synthetic and real. Reuse `data/module_eval/scratch_consensus/code/cons35.py` (`build_consensus`, `lv_qc`, `weighted_scores`); fits of different K have different LV counts, which the builders handle (min_frac of 5 fits: f0.4 -> 2, f0.5 -> 3).
  - [ ] ~~3.5e~~ Not run (3.5d failed); moved to Phase 5 as a diversity source. Method-parameter diversity, only if 3.5d helps: first review each method's relevant parameters and sensible ranges (CLAMP penalties and `max.U.updates`, `multiplier` for CLAMPfull only; NMF regularization, loss, init; ICA contrast function, tolerance), then the same pilot. Combining sources (K x subsamples: 50 fits per method and dataset) only if each helps on its own.
  - [ ] Build phase, with 3.6: 3.4d (paper z rule primary for every method + the LV QC in the pipeline, rescore every 3.4 fit, no refits; check how CoGAPS moves); then, if consensus is kept, consensus rules, config and the per-seed `run.py summary` fix below.
  - Original 3.5 text: several seeds per stochastic method, combined with the Phase 2 builders (the 2.3 shortlist settings, hier and topj) and scored the same way. Compare against the same method's single runs (median and spread over seeds) at matched module count. PCA is deterministic, so it gets no consensus. Decision rule fixed in the 3.5 plan. First fix in `run.py summary` / `mev.train_test`: a setting is only (K, cutoff), so with several seeds the chosen setting and the score become the best seed's; run training/test per seed, then report the median and spread over seeds.
  - **First (user, 2026-12-05): input QC of the LVs that feed consensus.** Single-gene LVs make members cluster only through their top gene (Key facts, "Single-gene-dominated LVs", 2026-12-05 check). Decide in the 3.5 plan how to handle them: flag/remove input LVs like the noise flags, or a similarity that ignores the shared top gene, or label single-gene consensus LVs as genes rather than programs. Also check the Saelens fits for the same pattern.
  - Inputs from 3.4 for the 3.5 plan: `output/module_eval/report/summary.csv` (classes `synth` and `ecoli_yeast`) is the single-run baseline. Test F1rprr, synthetic / real: Flashier 13.32 / 1.72, ICA_paper 12.67 / 4.97, CLAMPbase 11.22 / 3.62, NMF 10.01 / 3.33, CoGAPS 8.27 / 1.26, PCA 7.30 / 1.56, ICA 5.69 / 2.12, GSSig 2.82 / 1.12; PLIER (real only) 4.74. One seed moved CLAMPbase by about 0.3 on synthetic, so smaller differences need seeds.
  - Open for the 3.5 plan: which methods get consensus (CLAMPbase at least; NMF and ICA are stochastic too; CoGAPS on real yeast_gpl2529 takes 3–6 h per fit), which datasets (synthetic, real, or both), and the number of seeds.
- [ ] 3.6 Notebook: per-method results and consensus vs single runs.

### Phase 4: Single-cell programs as ground truth for bulk LVs (from Future idea 3, 2026-12-05)
Steps fixed in 4.1 (2026-12-05): a simulation pilot first (4.2), then the decision (4.3), then OneK1K (4.4) and consensus on the sim (4.5). Background and the user's design notes:

Proposed by the user on 2026-12-04. **Priority (user, 2026-12-05): run after 3.5, before human data; may become the preferred benchmark if it works.** The manuscript claims that B (sample scores, cell-type proportions) captures extra biology, but that evidence looks thin; this tests Z instead: do bulk LVs capture the gene programs present at the single-cell level? The pseudobulk single-cell datasets (`pseudobulk.yaml`: Brain_Mathys2023, Brain_Xiong2023, Heart_Datar2026, PBMC_1k1k, PBMC_Perez2022, Lung_Sikkema2023) give both the single cells (for the ground-truth GEPs) and the pseudobulk (for the methods); the raw single-cell files are not on this machine (`data/pseudobulk/` is empty here). Tests the manuscript claim that bulk/pseudobulk LVs capture cell-level patterns (cell-type proportions and beyond). Learn gene expression programs (GEPs) on single cells (cNMF, Kotliar 2019; CSI-GEP, Liu 2025; papers and code in `ai-comp-exp/bib/`), sum the cells to per-donor pseudobulk, fit our methods, and score how well LVs recover the GEPs, reusing the Phase 3 adapter and F1rprr. Design points, with the user's notes:
- (a) Bulk only sees between-donor variation, so score recovery against each GEP's visibility (between-donor variance of its total usage). First check: if most GEPs are flat across donors, this reduces to the manuscript's cell-type proportion test. *User: keep it, but unsure; it may assume too much about the methods applied to bulk.*
- (b) cNMF/CSI-GEP programs are NMF output, which may favour NMF-like methods. Start with simulated data that has planted identity and activity programs (Kotliar's simulator; CSI-GEP `simulations.py`). Then run OneK1K (`PBMC_1k1k`) with a non-NMF reference next to cNMF (marker programs per annotated cell type). *User: true, but try it anyway. NMF is among the best methods at the single-cell level, and the key difference is that it sees the single-cell data, so its programs should match what happens at the cellular level much better. Agrees: the simulators first (confirmed 2026-12-05: start from the cNMF / CSI-GEP simulators).*
- (c) cNMF's consensus step mirrors our metaLV builder, so this can also test consensus (Phase 3 builders, Phase 5 ensembles) against ground truth.
- Data and compute: the user will get the OneK1K h5ad (not on this machine yet); use CSI-GEP on the GPU for the real data (agreed).
- OneK1K sources (user, 2026-12-04; not checked yet):
  - pico (ssh/rsync host `dbmila`): raw `/pividori_lab/marc_projects/clamp-analyses/data/pseudobulk/raw/PBMC_1k1k/PBMC_1k1k_raw.h5ad`; processed `/pividori_lab/marc_projects/clamp-analyses/data/pseudobulk/PBMC_1k1k/`.
  - Local: `/home/miltondp/projects/pivlab/other/lv-qtl-exploration/data/zenodo/` (probably from https://zenodo.org/records/18910121).
  - From Marc: https://zenodo.org/records/16649011.
- Reading notes for 4.1 (2026-12-05; papers read via their summaries, simulator code read; nothing run):
  - Sources: summaries `/home/miltondp/projects/pivlab/ai-comp-exp/bib/{Kotliar2019,Liu2025}/*.md` (PDFs next to them); code `ai-comp-exp/lib/{cNMF,CSI-GEP}`. The notes below come from the summaries; the Methods were then read from the PDFs in 4.1 (additions in "From the PDFs" below).
  - cNMF (Kotliar 2019): many NMF seeds on the same data, l2-normalise, drop outlier components (mean distance to the 30% nearest neighbours > tau), k-means, per-gene median; K by stability (silhouette) vs error. Preprocessing: 2,000 over-dispersed genes, unit-variance scaling, no log, no per-cell normalisation. Programs = identity (one cell type) and activity (across types, e.g. cell cycle, hypoxia). Caveats: rare cell types missed; donor/batch effects give donor-specific identity programs (islets), so batch-correct first.
  - CSI-GEP (Liu 2025): GPU NMF (torchNMF, beta = 2), 100 runs per K in each of two independent data splits, over a range of K; keeps programs replicated across the splits (Jaccard test on top-x genes, graph communities), rank by an elbow on communities vs K. This is 3.5b (subsamples) + 3.5d (K) combined: relevant to Phase 5 too.
  - Simulators: CSI-GEP `lib/CSI-GEP/simulations.py` (198 lines, numpy/pandas, self-contained; Splatter-like, parameters from Quadrato organoids): equal-sized groups (identity programs, 2.5% of genes DE per group), one activity program (1,000 genes) in 35% of the cells of groups 1–4 at usage U(0.1, 0.7), Poisson counts. Kotliar's simulator is external (`github.com/dylkot/scsim`, `run_scsim.py`, used in `lib/cNMF/Extras/simulate_example_data.ipynb`; not cloned) and adds doublets and several activity programs. **It has a newer version, scsim2 (https://github.com/dylkot/scsim2); the user prefers it (2026-12-05).** Not read yet: check what it adds over scsim (e.g. donors or batches) before designing the donor layer. Ground truth per gene is in `geneparams` (`group{g}_DEratio`, `prog_gene`); usages in `cellparams`.
  - **Gap: neither simulator has donors.** Pseudobulk needs a donor layer: per-donor cell-type proportions (e.g. Dirichlet) and per-donor activity prevalence/usage, then sum each donor's cells. That layer sets each program's between-donor visibility (design point a), so it is the main design choice of 4.1.
  - Scale: `simulations.py` builds dense cells x genes pandas frames (default 250k x 25k, far too big here); scale down (fewer genes and cells per donor).
  - Scoring: `run.py score` reads Saelens framework datasets (dataset conf, known-module JSON, permuted baseline `results/modeval_knownmodules/baseline.tsv`). Simulated data needs either those files (known modules = each identity program's DE genes + the activity genes; a permuted-module baseline) or a scratch scorer calling the framework's `modevalscorer` with our modules.
  - From the PDFs and scsim2 (4.1, 2026-12-05):
    - Kotliar sims: 15k cells, 13 identity + 1 activity program (30% of the cells of 4 types, usage U(0.1, 0.7)), 6% doublets, 25k genes, DE probability 2.5%, `diffexpdownprob = 0`, DE location 1.0 / 0.75 / 0.5 (noise levels), 20 replicates. Gene-level scoring: Pearson r between true and inferred GEP, r > 0.8 = recovered (Fig. 2b, d), plus sensitivity vs FDR for the activity genes. cNMF: sklearn NMF (random init, tol 1e-4, max_iter 400); l2-normalise; drop components with mean distance to their rho*R nearest neighbours > tau (rho 0.3, tau 0.03 for sims); k-means with K clusters; per-gene median; NNLS usage refit; then a refit of the programs on all genes (TPM). 2,000 overdispersed genes is a speed/noise trade-off, not a limit.
    - CSI-GEP sims: the same Splatter scheme at 1M cells (40 types, one activity program in 35% of types 1–4); scored on cell assignments (MI, ARI, silhouette), not genes, so Kotliar's r is the gene-level precedent.
    - scsim2 (MIT, numpy/pandas): any number of activity programs; truth in `spectra` (programs x genes) and `geneparams` `*.DEratio`; no donors or batches. Bug: `get_usages` overwrites `activity_pct`, so activity programs 2+ get the wrong prevalence.
    - cNMF imports in the `clamp-analyses` env with `PYTHONPATH=ai-comp-exp/lib/cNMF/src`. The Saelens permuted baseline is `Modules.shuffle` of the known modules scored against the originals (`baseline_permuted`).
- [x] 4.1 Plan (user, 2026-12-05). Idea: pseudobulk LVs recover single-cell *activity* programs (identity programs = cell-type proportions, which the manuscript already tests) when their usage varies between donors.
- [x] 4.2 Simulation pilot (scratch: code `data/sc_programs/scratch/code/`, outputs `data/sc_programs/scratch/`; scsim2 cloned to `lib/scsim2` at a pinned commit).
  - Sim: scsim2 gene parameters and count model, our donor layer instead of its usage step. 200 donors x 200 cells, 5,000 genes, 10 identity types (uniform base proportions), no doublets, DE location 1.0, `diffexpdownprob = 0`. Proportions ~ Dirichlet(alpha * p0): scenario `high` alpha = 10, scenario `none` exactly p0. A1: types 1–3, donor prevalence ~ Beta(mean 0.3, sd 0.15); A2: types 4–6, prevalence 0.3 for every donor; usage U(0.1, 0.7); prevalence independent of proportions. Visibility = between-donor SD of the donor's mean usage. 2 scenarios x 2 replicates (rep 1 training, rep 2 test).
  - Bulk: sum each donor's cells, `preprocess.R` (counts; cutoffs as `pseudobulk.yaml`), fit CLAMPbase, PCA, NMF, ICA, ICA_paper at K {10, 15, 20, 30}, seed 0. Single-cell positive control (not ground truth): cNMF on the cells of rep 1 (2,000 overdispersed genes, K 12, 20 replicates, all-gene refit); no CSI-GEP and no K-selection test in the sim (user).
  - Scoring: per program, best |r| between LV loadings and the true log-DE spectrum; aggregate F1rprr (Phase 3 adapter, both tails, our permuted baseline; known modules = DEratio > 1 genes kept by `preprocess.R`), training/test over K x cutoff. Controls: gene-shuffled LVs, true spectra as LVs, scenario `none`.
  - Checks: donor-layer means/SDs; our baseline reproduces `baseline.tsv` and the 3.4a CLAMPbase K100 score on `synth_ecoli_regulondb`; input LV QC before scoring.
  - Decision rule (fixed): build only if (1) cNMF recovers all 12 programs (r > 0.8) and true spectra score far above the null; (2) at least one bulk method recovers A1 (best |r| > 0.8) in `high`; (3) A2 and every program in `none` stay near the null; (4) test F1rprr range across methods > 1.0.
  - Rule changes before any bulk fit (user, 2026-12-05): (1) uses Kotliar's measure (cNMF TPM spectra vs true spectra). (2) becomes A1 best |r| (LV vs true log DE) >= 0.8 x the oracle r: the same marker regression with the true usages, which reaches only 0.73–0.83 (A1 0.76). (3) uses only scenario `none` as the null; A2 in `high` is reported outside the rule, since its donor usage follows the type 4–6 proportions (SD 0.018, 0.0077 after regressing them out = the noise floor). Kill: (2) fails (bulk sees only proportions) or (4) fails (does not rank methods). Cost: under 1 h, a few GB RAM.
- [x] 4.3 Decided (user, 2026-12-05): don't build the sim benchmark yet. First measure on OneK1K whether real activity programs vary between donors as much as the 2–4x sim levels (4.4a). Bulk LVs see an activity program only above a visibility threshold, so this is the cheapest test that could still kill Phase 4.
  - Terms: *visibility* = SD across donors of a program's donor mean usage (cNMF usage, rows normalised to sum 1) after regressing out the donor's cell-type proportions (OLS with intercept), i.e. the part bulk cannot get from composition. Sim levels: 0.019 (1x, fails rule 2), 0.040 (2x, passes only at a larger K), 0.088 (4.5x, passes; identity programs vary about 0.08 through proportions). *Oracle* = cNMF's marker regression with the true usages (r about 0.75 vs log DE).
  - K per program type (user, 2026-12-05): F1rprr summed over all known modules is driven by the identity programs (training picked K 10 everywhere and hid A1 at 2x). From now on, run training/test separately on the identity and the activity known modules (as Saelens score each known-module definition separately); the "best K" of the dose-response was post hoc (chosen on the test rep), not a valid choice.
- [x] 4.4a OneK1K visibility check (scratch: code `data/sc_programs/scratch/code/`, outputs `data/sc_programs/scratch/onek1k/`).
  - Idea: some real activity programs vary between donors beyond cell-type proportions about as much as the sim levels where bulk LVs recovered A1.
  - Data (read only): `/home/miltondp/projects/pivlab/other/lv-qtl-exploration/data/zenodo/OneK1K_updated_14_celltypes_980_donors.h5ad` (2.9 GB; 1,266,401 cells x 32,738 genes; integer counts in `X`; obs `individual` (donor), `cell_label` (14 types), `pool` (batch), `nCount_RNA`). Read it with `backed="r"`: loaded whole it needs about 15 GB. It is the Zenodo release, not the manuscript's `PBMC_1k1k_raw.h5ad` on pico; fine for this check.
  - Steps (each with its check):
    1. Sim check of the visibility code: on `sim/high_r1`, use the existing cNMF fit (`fits/cNMF/run/run.usages.k_12.dt_0_1.consensus.txt`, rows normalised to sum 1). Match programs to the truth by spectra r, then compute visibility and the noise floor (step 4) from the cNMF usages and the true identities as cell types. *Check:* the cNMF A1 visibility is within about 20% of the truth (`donors.csv`, about 0.019); A2 and the identity programs sit at the floor.
    2. Input QC: cells per donor (distribution; donors under 200), cells per type, UMI per cell, donors per pool. Then subsample up to 200 cells per donor (seed 0; about 196k cells) to `onek1k/cells.h5ad`.
    3. cNMF on the subsample, as `code/cnmf_run.py` (2,000 overdispersed genes, 20 replicates, density threshold 0.1), at K {15, 20, 30} (activity programs often split off only at higher K), 8 workers. *Check:* the stability/error plot; the top genes of each program by eye (expect the 14 cell types, plus programs like interferon response, MHC-II, cell cycle; flag ribosomal/mito-only programs).
    4. Visibility per program and K: donor mean usage (subsampled cells), regressed on the donor's cell-type proportions in the same subsample (13 types + intercept); residual SD. Noise floor: shuffle donor labels among cells within each cell type (keeps every donor's proportions, removes real donor effects), 20 shuffles, 95th percentile per program. Pool share: the fraction of the residual variance explained by `pool` (one-way, donors nested in pools).
  - Step 1 result (2026-12-05; `code/visibility.py`, `sim/*/visibility_check.csv`): code right (true-usage A1 0.0187 = dose42), but cNMF usages read 0.53–0.57x the true usages (donor residual r 0.97), so the check "within 20%" fails on scale only. Calibrated (user): cNMF K 12 on the 2x / 4x sim cells gives A1 cNMF visibility 0.0101 / 0.0228 / 0.0446 at 1x / 2x / 4x (floor 0.0055–0.0078); A2 and identities 4–10 at the floor. **Rule thresholds are now in cNMF units: 0.023 (2x) replaces 0.04, and 0.010–0.023 (1x–2x) replaces 0.02–0.04.**
  - Rule (fixed before running; thresholds restated in cNMF units above): a program is an *activity candidate* if its visibility is >= 0.04 (the 2x sim level), it is above its noise floor, pool explains < 50% of its residual variance, and its top genes are not only ribosomal/mito. **Build** (4.4b) if at least one candidate exists at any K. **Kill** Phase 4 if none do: real activity programs are below the level where bulk recovered A1 in the sim. If the only candidates are in 0.02–0.04 (between the 1x and 2x levels), report and decide with the user. Caveat: the thresholds come from the sim, whose program size and DE strength differ from real programs, so they are approximate.
  - Steps 1–4 result (2026-12-06; Log): by the letter, two programs pass (a 90–97% ribosomal program; an S100A4/VIM/IL32 memory-T program at 0.025, K 15 only); by intent, a borderline result. The most donor-variable programs are technical (immediate-early JUNB/FOS, pool share 0.70; HNRNPH1, 0.89). Extra check (user): an ISG gene-set score (20 ISGs, only 5 among cNMF's 2,000 overdispersed genes, so cNMF missed it) has vis/floor 3.7 (sim A1 2x: 4.1; the IEG control reproduces cNMF's IEG program: 6.3 vs 7.4, pool 0.69 vs 0.70) and pool share 0.14. ISG is the one clean candidate.
  - Step 5 (agreed with the user 2026-12-06): **ISG bulk pilot**. Idea: bulk LVs on OneK1K pseudobulk carry the proportion-independent donor ISG signal. Scratch, code `code/onek1k_bulk.py`, outputs `onek1k/bulk/`.
    1. Pseudobulk from all 1.27M cells (backed, chunks): donor mean of per-cell CPM (as `build_pseudobulk.py`), donors with >= 400 cells (`min_cells`); `preprocess.R --input-scale cpm`, cutoffs from `pseudobulk.yaml` (mean 0.5, var 0.1). *Check:* donor count, genes kept, all 20 ISGs kept?
    2. Targets per donor (all cells): ISG score (fraction of UMIs), IEG score, residualised on the 13 type proportions + intercept. Controls: IEG residual (positive: donor-variable, batch-driven); Mono C proportion (positive: the manuscript's composition result).
    3. Fits, seed 0, K {15, 30}: CLAMPbase (B), NMF (B), ICA_paper (donor scores = least-squares projection of norm on its sources).
    4. Score: per method and K, best |partial r| over LVs between LV donor scores and the ISG residual, both residualised on the proportions. Null: the same max over LVs with donor-permuted targets (100 permutations, 95th percentile). Also: ISGs among the top-100 genes of the best LV.
  - Pilot rule (fixed before running): **pass** if any method x K has an LV with partial |r| >= 0.5 to the ISG residual, above its null. **Kill Phase 4** if none does. The positive controls must work (Mono C proportion and IEG residual each matched by some LV at |r| >= 0.5), or the pilot is inconclusive. Cost: pseudobulk about 5 min, fits about 10–15 min, a few GB RAM.
  - Step 5 result (2026-12-06): **passes** (Log). At K 30 every method has an ISG LV (partial r 0.86–0.93, null95 about 0.10, all 20 ISGs in its top 100 genes); at K 15 none does (best 0.50). Controls pass (Mono C proportion r 0.95–0.99; IEG residual 0.73–0.89).
  - Cost: subsample and QC a few minutes; cNMF 60 NMF runs on about 196k cells x 2,000 genes, about 1–2 h on 8 workers, peak about 30–50 GB RAM, under 10 GB disk; visibility seconds. Total about 2 h.
- [ ] 4.4b (only if 4.4a passes) OneK1K (real single cells, already in the manuscript), with K chosen per program type: cNMF and CSI-GEP on the cells as ground truth. First report how well they agree (matched programs = trusted reference; programs found by one only scored separately), plus a marker-program reference per annotated cell type; then score the bulk methods on the OneK1K pseudobulk.
  - First (user, 2026-12-06): rerun cNMF on the same subsample with the top 5,000 overdispersed genes (not hand-picked activity sets, to avoid biasing toward what we look for). Check: ISG comes out as its own program; which other activity programs appear (heat shock, hypoxia, MHC-II). About 15–30 min.
- [ ] 4.4c (gate passed 2026-12-06: the 4.4a ISG pilot; user, 2026-12-06) The other manuscript single-cell datasets (`pseudobulk.yaml`): Perez2022 first (lupus PBMC: SLE gives a strong donor-variable interferon signature, close to a positive control), then Mathys2023 / Xiong2023 (brain; microglial states), Heart_Datar2026 and Lung_Sikkema2023 (expect heavy batch effects). Same visibility check (subsample, QC, cNMF, visibility, pool share), then the bulk pilot. Raw files are on pico (`/pividori_lab/marc_projects/clamp-analyses/data/pseudobulk/raw/`), not here: copy each one before its step.
- [ ] 4.5 Consensus on the sim (design point c): Phase 3 builders and Phase 5 ensembles against the planted programs.

### Phase 5: Ensemble (consensus-index) clustering
Before designing this phase (user, 2026-12-04): read cNMF (Kotliar 2019) and CSI-GEP (Liu 2025) in depth together with the user (papers and code in `ai-comp-exp/bib/{Kotliar2019,Liu2025}/`). Both build consensus programs from many NMF runs: cNMF filters outlier components, clusters components across runs and takes the cluster medians, and picks K by stability and error; CSI-GEP adds a scalable GPU NMF. Goal: keep what works in them and improve it with our ideas (e.g. the Phase 2 top-gene distance, split-half/LORO checks), then fix the 5.x steps. The same papers are read first for Phase 4.
Diversity sources for the ensembles (user, 2026-12-05, from 3.5): combine fits that differ by seed, data (80% sample subsamples) and parameters (K; later each method's own parameters, the 3.5e review: CLAMP penalties and `max.U.updates`, NMF regularization / loss / init, ICA contrast and tolerance), alone and combined. 3.5 evidence (Saelens benchmark, hierarchical builders): seeds diversify only NMF (ICA_paper and CLAMPbase are near-identical across seeds); subsamples and K diversify every method; each source gave consensus gains on synthetic data (+0.4 to +2.8 test F1rprr) but none beat seed noise on real E. coli / yeast data. Scratch fits and code: `data/module_eval/scratch_consensus/`.
- [ ] 5.1 k-means ensemble on the GPU (`km_full`), k-means only.
- [ ] 5.2 Co-association, EAC average linkage, and agreement-vs-k with k selection.
- [ ] 5.3 Build ensemble sets with replication filter, trim and the five combination functions.
- [ ] 5.4 Run the same evaluation on the ensemble sets, including split-half, LORO and the Phase 3 benchmark.
- [ ] 5.5 Variants: add hierarchical cuts to the ensemble, PCA-256, and (later) spectral consensus. After 2.2c: k-means on raw loadings is cosine-like, so it will likely inherit the single-gene problem. Consider adding the `topj` cuts to the ensemble, or k-means on a transformed input (binary top-gene sets, or sqrt/rank loadings), and score it with `frac_single_gene` and `recall_multi_c0.9`.
- [ ] 5.6 Notebook `01_ensemble`.

### Phase 6: Comparison and recommendation
- [ ] 6.1 Notebooks `02_computational` and `03_biological`.
- [ ] 6.2 Notebook `04_summary`: trade-off curves, size-matched comparisons, recommended set.
- [ ] 6.3 (Later) Connect the chosen set to the `consensus.smk` downstream steps (projection, LINCS, GLS).
- [ ] 6.4 Cleanup once everything else is done: remove the `00_reproduction` notebook (and its `.executed.ipynb`) and its `cev_report_00` rule, and drop it from the aggregate. Before that, move any number later notebooks cite (flag counts, set sizes) into `02_computational` or `04_summary`. Keep the `cev_reproduction` / `cev_zcache_check` rules: they are cheap, and they guard the inputs of every set.

### Phase 7: GTEx extension (if 5-vs-5 split-half on ARCHS4 is too noisy)
- [ ] 7.1 Stage the GTEx inputs: TPM gct, FBM, canonical S124 and the existing 10 runs.
- [ ] 7.2 Add a per-compendium `compendia.gtex.extra_seeds: [1008..1017]` in `consensus.yaml` (not global, so recount2's `CON_SEED_PATTERN` is unchanged), and make `con_seed_index` continue past `len(seeds)`.
- [ ] 7.3 Fit the 10 extra runs and their noise screens with the existing `consensus_seed_full` / `consensus_model_noise` rules (48 GB, 8 threads each, two at a time). No `cev_export_run` for GTEx: consensus.smk already writes Z.csv, summary.csv and manifest.json.
- [ ] 7.4 Add `compendia.gtex` to `consensus_eval.yaml`, deriving its 20 models from `con_models("gtex")` plus the extras and its paths from `con_model_dir` / `con_noise_dir`, then run the evaluation with a 10-vs-10 split-half.

## Future ideas (assess later)

1. **Harder synthetic data.** Use the authors' generator setup (GeneNetWeaver, multifactorial perturbations) to make a series of increasingly hard datasets (e.g. more noise, fewer samples, more module overlap, weaker regulation) and test the methods at each level. The paper already varies noise and sample number for its own methods (its Fig. 4 and noise analysis), a starting point.
2. **Human Perturb-seq benchmarks.** Blood cell types, liver cell types, K562, etc., with known perturbations as ground truth. Before starting, read the existing Perturb-seq worktrees: the abandoned benchmark (reasons in its PLAN.md, last Log entry) and the CD4 T plan (`clamp-analyses-perturbseq-cd4t`).
3. **Single-cell programs as ground truth for bulk LVs:** promoted to Phase 4 (user, 2026-12-05).
4. **Full Saelens et al. 2018 evaluation** (user, 2026-12-05), once the consensus part is settled and if it is worth continuing: every dataset class (synthetic, E. coli/yeast, human), every metric, and their protocol end to end, comparable to the paper's published table. Most of it exists (adapter, training/test protocol reproducing all 12 published numbers, published reference scores); missing: the human regulatory-circuit coverage scorer (3.4c). Notes for human data:
   - Skip methods that take too long (e.g. CoGAPS; it never converged on GTEx in the manuscript).
   - Beyond the paper's datasets: build regulatory circuits from the Perturb-seq data in `clamp-analyses-perturbseq` (not examined yet) and score the methods on that data with the same coverage metric.

## Improvements to the CLAMP manuscript (future)

Found during Phase 3; none is changed in this branch.
1. **ICA orientation.** `pca_nmf_ica.py` fits FastICA with samples as observations and uses `mixing_` as gene loadings; the Saelens paper treats genes as observations and uses the sources (genes x K) as loadings. On the synthetic benchmark: test F1rprr 5.7 vs 13.2 (3.4a). The paper orientation still gives sample scores (its mixing matrix, samples x K, the analogue of CLAMP's B). Before switching, check that those sample scores capture cell-type proportions as well in the pseudobulk evaluation (the manuscript's focus, probably why it used the sample orientation).
2. **Initialization across methods.** CLAMPbase and NMF (`init="nndsvd"`) both start from a seeded randomized SVD; PCA also uses it; ICA and CoGAPS start randomly. Scratch test 2026-12-03 (Log) found random starts change neither CLAMPbase's nor NMF's results much on synthetic data; revisit only if consensus needs more seed diversity on real data.
3. **CLAMPfull package issues** (found in the 3.4b option sweep, pinned CLAMP 748559a; same code in devel):
   - The tolerance stop can never fire with the default `max.U.updates = Inf`: U is updated every iteration, so `iter > u.iter + 2 * num.U.updates + 5` is never true. All 40 CLAMPfull grid fits stopped on "Bdiff not decreasing" instead.
   - `doCrossval = FALSE` with a prior that covers every gene (yeast GO) crashes with NaNs. Likely cause (not checked): `getVarMultiplier` takes the mean over an empty set of non-prior genes.

## Log

- 2026-11-26: Explored the repo, the PhenoPLIER ensemble code and the ai-comp-exp data, then wrote this plan. Nothing executed yet.
- 2026-11-26: Simplify pass on the plan: derive models/paths/top_n/ORA settings from existing config; one `{subset}` wildcard replaces the split-half/LORO rule variants; cached linkages, uint8 co-association, deduplicated ORA, `Z.npy` storage, `min_frac` replication, manifest.json export, GTEx via the existing consensus.smk chain.
- 2026-11-26: Step 0.1, partly done. Created `snakemake` (8.30.0, SLURM plugin 2.8.0) and `gpu-kmeans` (cuml 25.12, cupy 13.6, CUDA 12.9) from the locks and registered the gpu-kmeans `python3` kernel. A cuML KMeans smoke test on the 4090 passed. `check_setup.py` passes snakemake, R notebook packages, GPU packages and workflow parsing, but fails three `clamp-analyses` checks (CLAMP revision, comparison packages, pip imports); see Key facts. Waiting on a decision about the `clamp-analyses` env.
- 2026-11-26: Step 0.1 done. Per the user's choice, removed and recreated `clamp-analyses` from `envs/clamp-analyses.lock`, then ran setup.sh's remaining clamp-analyses steps. `check_setup.py` now exits 0 with all checks PASS.
- 2026-11-26: Step 0.2 done. Linked `data/clamp_archs4` to the ai-comp-exp fits (10 rds files plus `consensus/Z_{4,6}reps.csv`). md5 verification was skipped at the user's request. `MD5SUM.txt` lists all 10 rds files. Note: `seed123.rds` dates from 2026-09-17, while the other nine are from 2026-11-23.
- 2026-11-26: Step 0.3 probe (read-only, via ssh to pivlab01). The planned source paths don't exist. `/home/marc/Documents/pivlab/clamp-analyses/output/03_model_biology/` holds only `01_gtex`. There's no `02_archs4` (so no `06_technical_noise` and no `04_crispercas*/00_mgm`), and the folder isn't a git checkout. The `pivlab` group gets traverse-only ACLs, so directories can be stat'ed but not listed. The old 6-rep manifest's `reference_model` points at `/home/msubirana/Documents/pivlab/clamp-analyses/...`, which doesn't exist on pivlab01 and is probably on another machine. What *is* on pivlab01 is `output/98_final_models/consensus_models/archs4/`, the old 6-rep consensus model:
  - `Z.csv` has the same md5 as the local `Z_6reps.csv` (`4865841…`).
  - `mgm_mapping.csv` and `cluster_summary.csv` hold the true 6-rep member lists (618 metaLVs).
  - `noise_flags.csv` has columns `model, LV, gene_flag, technical_joint, sample_flag, any_flag` for all 17,280 LVs (1,728 × 10). Checked: `sample_flag == (technical_joint >= 0.25)` and `any_flag == gene_flag | sample_flag` for every row, with no NAs. So flags at any `noise_r2` can be derived from this file: at 0.25, 873 gene, 550 sample and 1,324 any; at 0.15, 1,495 sample and 2,117 any (15,163 kept).
  - Also there: `ora/{archs4_cell_lines,azimuth,bp,canonical,cellmarker}/`, `traits/`, `manifest.json`, `lincs-projection.*`, `phenoplier_*`, and `B.csv` (7.5 GB, not needed).

- 2026-11-26: Step 0.3 closed, as the user chose: fetched the 6-rep folder without `B.csv` to `data/legacy_archs4/consensus_6reps/` (231 MB, 53 files; `Z.csv` md5 checked). The flag source is now the legacy `noise_flags.csv`. Revised 1.2 and 1.4, the `cev_flags` and `cev_zcache_check` rules, and the config sketch to match.
- 2026-11-26: Searched pico (dbmila) at the user's suggestion and found the 4-rep consensus folder (`Z.csv` = `Z_4reps.csv`, true members), the canonical S123 Z/summary and the gene-level `gene_properties.csv`. Staged all three under `data/legacy_archs4/` (see Key facts). Added member checks to 1.3, an export byte-check to 0.4, and config keys. Leakage is no longer blocked.
- 2026-11-26: Step 0.4 done. Added `scripts/consensus_eval/export_run.R`, a minimal `workflow/config/consensus_eval.yaml`, `workflow/rules/consensus_eval.smk` (`cev_export_run`, `cev_export_check`, `consensus_eval_archs4`), and the Snakefile configfile/include plus the public `consensus_evaluation` target (pulled forward from 1.1). The dry run listed only the 10 `cev_export_run` jobs, `cev_export_check` and the target. Ran in about 1.5 min with 6 jobs in parallel. Output is `{root}/archs4/runs/S*/{Z.csv, summary.csv, manifest.json}` (966 MB). `cev_export_check` passed: S123 `Z.csv` and `summary.csv` are byte-identical to `data/legacy_archs4/canonical_S123/`, even though the local `seed123.rds` (re-saved Sep 17) is 9,479 bytes larger than the original fit's rds. The manifest md5 is read from `MD5SUM.txt`, not recomputed: the user had already verified the rds md5s, so don't re-check them.
- 2026-11-26: Step 0.5 done. `data/pathways/go_bp.Hs.symbols.gmt` was missing, so ran `generate_archs4_go_bp_gmt` (the dry run listed only that job; it took about 25 s). It has 15,413 GO BP terms, and its sha256 matches the rule's pin (`33e559d…`).
- 2026-11-26: Steps 1.1–1.4 done. As the user chose, the two reproduction sets are built by the **unchanged** `cluster_metalv.py` (`cache` + `cluster`), so Phase 1 tests only our inputs; cev.py's builder is checked against these outputs in 2.1. Added `run.py` (`flags`, `zcache-check`, `reproduction`), the `reproduce:` config block (each entry carries its `external` Z and legacy `members` file) and rules `cev_zcache`, `cev_zcache_check`, `cev_flags`, `cev_reproduce_set` (→ `{root}/archs4/reproduce/{set}/`) and `cev_reproduction` (→ `report/reproduction/{set}.{csv,log}`). The dry run listed only those 9 jobs; the whole run took about 2.5 min. Results: the cache has 17,280 LVs × 18,423 genes, with keys equal to the legacy flags. Flags: 2,117 at r2 0.15 (15,163 kept) and 1,324 at 0.25 (15,956 kept). `cl_c050_m4_r015` gives 7,860 clusters and keeps 1,058; `cl_c050_m6_r025` gives 8,025 and keeps 618. **Both `metaZ.csv` files are byte-identical to `Z_4reps.csv` / `Z_6reps.csv`** (max|ΔZ| = 0), and every metaLV's member set, `n_models` and `n_lvs` equal the legacy `mgm_mapping.csv`. This confirms the `A4_METALV_MODELS` order and the re-thresholded legacy flags.
- 2026-11-26: Step 1.5 done. Added `nbs/03_model_biology/02_archs4/06_consensus_eval/00_reproduction.ipynb` (R) and its `.executed.ipynb`, run by rule `cev_report_00` (→ `report/00_reproduction.complete`, wired into `consensus_eval_archs4`). Re-added the `notebooks:` config key, and declared `cluster_model_count_distribution.csv` as a `cev_reproduce_set` output. The notebook shows both reproduction tables (all pass) and a bar plot of clusters by runs spanned, with totals of 7,860 / 1,058 and 8,025 / 618. Step 4.3 removes the notebook, its `.executed.ipynb`, `cev_report_00` and its aggregate line. Machine note: a stale fontconfig cache made R/Cairo plots render "sans" with `EBGaramond-Initials`; `fc-cache -f` at user and system level fixed it.
- 2026-11-26: Steps 2.1 + 2.2 done (grouped). Added `scripts/consensus_eval/cev.py` with only what 2.2 uses: pool loading, the copied cosine distance, hier linkage/partition, `resolve_min_models` (rounds first: 0.3 × 10 → 3), `replicated` / `build_set` (`median` only), and metrics (`top_genes` as `run_ora.R`: top 185 *positive* loadings, since about 90% of loadings are 0 and some LVs have < 185 positive genes; `cluster_metrics`, `iq_silhouette`, `redundancy`, `pool_best_hits`, `reproducible`, `coverage`, `summarize`). Added `tests/test_cev.py` (8 tests, all pass). One of them shows the builder equals `cluster_metalv.cluster_main` on toy data at three settings, loaded via importlib, not edited. Added `run.py` subcommands `linkage`, `hier-set`, `set-check`, `pool-hits`, `evaluate` and `aggregate`, the config `grids.hier` / `eval` / resources, and rules `cev_linkage` (3 jobs), `cev_hier_set` (34 sets = 2 reproduce + 32 grid), `cev_set_check`, `cev_pool_hits`, `cev_evaluate` and `cev_aggregate` (→ `report/metrics_all.csv`), all wired into `consensus_eval_archs4`. The whole target took 3 min 14 s, peaking at 4.5 GB; `sets/` is 2.2 GB. **Both `cev_set_check`s pass with float32 Z bit-identical** to `reproduce/{set}/metaZ.csv` and the same names and members. A float64 absolute tolerance of 1e-6 failed at 7.6e-6 on loadings up to about 350 (relative 6e-8), so `set-check` now requires exact float32 equality. `hier_complete_c050_f04_r015_median` has the same metrics as `cl_c050_m4_r015`. The evaluation pool is fixed at r2 0.15 for every set (15,163 LVs, 8,727 reproducible at cos ≥ 0.5 in ≥ 4 runs). Sanity: within a linkage, raising min_cos raises cohesion and lowers coverage, and raising min_frac shrinks the set and lowers coverage. Purity *falls* slightly with min_frac (complete c040: 0.979 → 0.969), because sets spanning more runs pick up more same-run duplicates. Z_6reps vs Z_4reps: 618 vs 1,058 LVs, median mean_cos 0.797 vs 0.759, silhouette 0.71 vs 0.64, coverage at 0.5 0.37 vs 0.54, recall at 0.5 0.63 vs 0.90. Average linkage is much less redundant than complete (frac of LVs with another at cos ≥ 0.5: 0.04–0.18 vs 0.13–0.29), but its members are less tight (median min_cos 0.36–0.72). Note: every rule lists `run.py` as an input, so editing it reruns the whole cev chain, about 3 min, cheap for now. Deferred from the `cev.py` list below: `coassoc`/`eac`/`agreement`/`trim` and the other combine functions (Phase 3), `hungarian_match`/`run_subsets`/nulls (2.4), `synthetic` (2.5). `assign_members` was dropped because every set has members.
- 2026-11-26: Reviewed the 2.2 metrics with the user, using read-only scratch scripts (not kept; 2.2b re-implements their logic). Findings are in Key facts, "Metric review" and "Single-gene-dominated LVs". Decisions:
  - Headline = size (`n_lvs`), fidelity (`overlap_to_consensus`), separation (`frac_redundant_c0.5`) and `recall_c0.9`, with split-half (2.4) as the main score on top.
  - Drop `iq` and `silhouette`.
  - Adopt the new reproducible-LV definition (7,981 LVs vs 8,727).
  - Added step 2.2b (metric revision) and step 2.2c (clustering on top-gene overlap, which the user wants prioritized, before 2.3).
- 2026-11-26: Step 2.2b done. Changes:
  - `cev.pool_best_hits` now also returns the best hit's pool row (`arg`) and its top-gene Jaccard. New functions: `reciprocal`, `jaccard_null` (`rng.permuted` within each top-gene row of run b), `overlap`, `top1_share`, `jaccard_rows` and `quantiles`. `hit_stages` builds the cos / +reciprocal / +Jaccard qualifying-hit masks and `reproducible(ok, min_runs)` counts runs over one mask. The single-gene cutoff is `eval.single_gene` in the config (`--single-gene`).
  - Dropped `iq_silhouette`, `indicator`, `jac_to_consensus`, `iq` and `silhouette`.
  - `cev_pool_hits` now computes the reproducible mask once and writes `best_hits.npz` (`hits, arg, jac, repro, …`; `recip` is `cev.reciprocal(arg, models, runs)`) plus `null.json` (null quantiles, observed Jaccard quantiles, counts at each stage). `cev_evaluate` reads `repro` from that file. `cev_aggregate` also writes `report/headline.csv`; its leading set-definition columns are `CEV_SET_PARAMS` in the smk (derived from the `CEV_SETS` keys).
  - Config: `eval.reproducible` gained `jac_null_q 0.999, null_pairs 3, null_seed 3`, and there is a new `eval.headline`.
  - Ran 10 unit tests (all pass), then the whole chain (84 cev jobs, 1 min 53 s, 4.6 GB peak).
  - Results:
    - Null p99.9 = 0.0306 (max 0.036).
    - The reproducible cascade is **8,727 → 8,071 → 7,981**, exactly as in the exploration.
    - 1.4% of reciprocal cos ≥ 0.5 hits have Jaccard within the null.
    - `cev_set_check` and `cev_reproduction` still pass.
  - Headline:
    - Z_4reps: 1,058 LVs, overlap 0.554, redundant 0.187, recall_c0.9 0.428.
    - Z_6reps: 618, 0.612, 0.100, 0.324.
    - At about 1,040 LVs, average c070_f03 vs complete c050_f04: overlap 0.597 vs 0.554, redundant 0.182 vs 0.187, recall 0.451 vs 0.428.
  - Informativeness (Spearman ρ over the 32 grid sets): `median_overlap_to_consensus` is still the cohesion axis (ρ 0.99 with mean_cos and cos_to_consensus). It becomes independent only for the 2.2c sets. New diagnostic `frac_single_gene` (share of consensus LVs with top1_share > 0.5) is 0.44–0.63, higher than the pool's 28%, and has ρ 0.94 with n_lvs. See Key facts.
- 2026-11-27: Step 2.2c done, run as planned (`topj_*` sets). Changes:
  - `cev.condensed_jaccard_distance` (sparse intersections; distance 1 for empty rows) and `hier_linkage_jac`; `hier_partition(L, min_sim)`.
  - `run.py linkage --dist {cos,jac} --top-n` (npz stores `dist`; `hier-set` asserts it), `grids.topj` (40 sets), `cev_topj_name()`, a `dist` key on every `CEV_SETS` entry, and linkages at `linkage/r{r2}/{dist}_{linkage}/` (old dirs deleted).
  - 2 new tests (Jaccard vs `pdist` over several blocks with empty rows; planted-module recovery), 13 in all, all pass.
  - Run: 166 cev jobs in 4 min 54 s, about 5 GB peak. Both reproductions and set checks still pass bit-identically. Pool top-185 sets: 27 LVs have fewer than 185 positive genes (min 71), none are empty.
  - Set sizes: 198–1,918, nothing degenerate, so no grid cuts were dropped. Only complete j030_f06 (198), average j030_f06 (274) and complete j005_f03 (1,918) fall outside 300–1,700.
  - Size-matched against the hier set of the same linkage, median topj − hier differences:
    - `frac_single_gene` −0.14, lower in every pair (−0.03 to −0.26). topj spans 0.13–0.54, hier 0.44–0.63. **The main question: yes.**
    - `frac_redundant_c0.5` +0.01: lower at loose cuts (j0.05–0.10), higher at strict ones (j0.2–0.3).
    - `recall_c0.9` −0.07, lower in every pair.
    - `median_cos_to_consensus` −0.05, `median_mean_cos` −0.09 (lower at loose cuts, about equal at j ≥ 0.15).
  - The recall drop is mostly single-gene LVs at about 450–550 LVs, but not at Z_4reps' size. So, as the user chose, added `recall_multi_c0.9` (recall over the 4,735 reproducible pool LVs with top1_share ≤ 0.5) to `cev.coverage` / `summarize` and the headline:
    | Set | n_lvs | frac_single_gene | recall_c0.9 | recall_multi_c0.9 |
    |---|---|---|---|---|
    | Z_4reps (= hier_complete_c050_f04) | 1,058 | 0.57 | 0.428 | 0.359 |
    | topj_complete_j010_f04 | 1,077 | 0.45 | 0.343 | 0.290 |
    | hier_average_c070_f03 | 1,040 | 0.59 | 0.451 | 0.382 |
    | topj_average_j015_f03 | 1,091 | 0.50 | 0.332 | 0.254 |
    | hier_complete_c070_f05 | 453 | 0.49 | 0.306 | 0.293 |
    | topj_complete_j020_f05 | 464 | 0.28 | 0.257 | 0.289 |
    | hier_average_c060_f06 | 560 | 0.50 | 0.317 | 0.297 |
    | topj_average_j020_f05 | 526 | 0.31 | 0.254 | 0.266 |
  - Z_4reps vs the size-matched topj sets: 62% (complete j005_f05) and 69% (average j015_f03) of Z_4reps LVs have a topj counterpart at cos ≥ 0.9. The unmatched ones are no more single-gene than the matched ones (top1_share median 0.62 vs 0.66). The topj LVs with no Z_4reps counterpart are clearly multi-gene (median top1_share 0.21–0.28): modules that cosine clustering missed.
  - Informativeness within topj: overlap and cosine cohesion still move together (ρ 0.98). `frac_redundant_c0.5` now follows cohesion (ρ 0.6) rather than size (−0.04), and `recall_c0.9` depends less on size (0.52 vs 0.87 for hier).
  - Decisions (user, 2026-11-27): tick 2.2c, keep `recall_multi_c0.9` in the headline, and **run 2.4 (split-half/LORO) before 2.3**. The rationale is in Implementation, "Step 2.4". Not run yet.
- 2026-11-27: Step 2.2d done. Wrapped `CEV_SCRIPT` / `CEV_LIB` in `ancient()` at their definitions (one edit; all 13 uses are `{input.script}` / `{input.lib}`, so shell commands are unchanged). Checks: the dry run said "Nothing to be done" before the edit and again after `touch scripts/consensus_eval/{run,cev}.py`. `--forcerun cev_evaluate` lists only 74 `cev_evaluate` + `cev_aggregate` + the target (76 jobs), with no linkage, set or pool-hits builds. Rendered commands still show `scripts/consensus_eval/run.py`.
- 2026-11-27: Step 2.4 done. Changes:
  - `cev.load_pool(runs=, gene_perm_seed=)`; `hungarian_match`, `split_half_scores`, `loro_recovery`, `label_perm_null`, `unit_cols` (an all-zero consensus LV gets cosine 0, so it never matches).
  - `run.py hier-sets` (batched; shares `build_hier_set` with `hier-set`), `compare`, `label-null`; `aggregate --robust` writes `report/robustness.csv` and adds `sh_share_c0.9_{all,multi}` and `loro_recovery_c0.9_all` to the headline.
  - smk: `cev_run_subsets` (`report/subsets.json`), `cev_subset_sets`, `cev_null_label`, `cev_compare`. A grid entry may now be a list of grids, which is how the Z_6reps twin is added. `CEV_CHECK_REF` set-checks the twins.
  - Config: `nulls:` (not `null:`, which YAML reads as None).
  - 18 tests, all pass.
  - Run: 395 jobs in 15.5 min (4.8 GB peak). The 4 `topj_average_j005` compares failed: in `half4a` that cut chains 205 LVs into one cluster whose median is all zeros. After the `unit_cols` fix, all 73 compares were rerun (`--forcerun cev_compare`, 2.5 min).
  - All 4 set checks pass: both twins are bit-identical to Z_4reps / Z_6reps.
  - **Disk: `subsets/` is 133 GB.**
  - Results (`report/robustness.csv`):
    - **Precision is enough on ARCHS4.** Split-to-split SD of `sh_share_c0.9_all` has median 0.010 (max 0.016), against a range of 0.11–0.54 across sets and about 0.1 between families. The 10 splits overlap, so the SD understates sampling error, but the gaps are about 10 SD.
    - **Cosine wins split-half at matched size, in every pair.** topj − hier medians: `sh_share_c0.9_all` −0.115, multi −0.144, single −0.076. But the matched top-gene Jaccard favors topj in 60% of pairs (median +0.04; +0.06 to +0.18 at j ≥ 0.2), and LORO is about tied (−0.02; topj is ahead at j0.2–0.3). The split-half score matches on cosine, so it leans toward the cosine family, just as overlap leans toward topj. The tie is only half broken.
    - **The single-gene worry did not hold.** In hier sets at strict cuts, multi-gene LVs reproduce *better* than single-gene ones (c070: 0.58–0.59 vs 0.49–0.50), and hier's lead is largest in the multi stratum.
    - **Gene-permutation null:** 0 consensus LVs for every topj set. Cosine sets get chance clusters at f0.3 (c040 102–125, c050 48–64, c060 21–26, c070 10–11) and at c040–c050 f0.4 (2–7). Shuffled single-gene LVs collide on a hub gene. So min_frac ≥ 0.4 for cosine sets.
    - **Run-label null is weak:** the shuffled-label count is 48–95% of the observed count at the set's m. It shows that run span is mostly a size filter, and it does not calibrate min_frac. Don't headline it.
    - **Prune topj j0.05 and j0.10:** split-half 0.11–0.33, LORO 0.72–0.86, plus the degenerate chain cluster.
    - **Z_4reps is dominated.** hier_complete_c070_f03 (1,023) and hier_average_c070_f03 (1,040) score split-half 0.44–0.45 vs 0.357, multi 0.43–0.44 vs 0.30, and LORO 0.91 vs 0.89, though at f0.3 they carry 10–11 null clusters. Z_6reps' twin (618): 0.496 / 0.488 / 0.839; hier_complete_c060_f05 (598): 0.507 / 0.516 / 0.865 with 0 null clusters.
    - LORO rises as min_frac falls (looser thresholds survive losing a run), so LORO alone can't choose min_frac.
  - Follow-up, as the user chose: a **Jaccard-matched** split-half (Hungarian on top-gene Jaccard, share at Jaccard ≥ `eval.match_jac` 0.25: `jshare_*`) and LORO (`loro_recovery_j0.25_*`). Only `cev_compare` was rerun (4.8 min). Its split SD is 0.009 (range 0.23–0.72).
    - Size-matched topj (j ≥ 0.15) − hier (f ≥ 0.4), 24 pairs:

      | Metric | Median | topj wins |
      |---|---|---|
      | `sh_share_c0.9_all` | −0.107 | 0% |
      | `sh_jshare_j0.25_all` | +0.081 | 100% |
      | `sh_jshare_j0.25_multi` | +0.011 | 75% |
      | `loro_recovery_c0.9_all` | +0.029 | 79% |
      | `loro_recovery_j0.25_all` | +0.046 | 96% |

    - So **each family wins split-half in its own metric**, and for multi-gene LVs the Jaccard-matched gap is about 0. topj's overall Jaccard lead comes from hier's single-gene LVs, whose top-185 tails don't reproduce. LORO slightly favors topj at strict cuts. Reproducibility does not separate the families, so biology (2.3) decides.
    - Shortlist, as `n_lvs`, then sh cos / sh jac / LORO cos (multi-gene in brackets):

      | Set | n_lvs | sh cos | sh jac | LORO cos |
      |---|---|---|---|---|
      | hier_complete_c060_f05 | 598 | 0.51 (0.52) | 0.61 (0.76) | 0.87 |
      | hier_average_c060_f05 | 747 | 0.50 (0.51) | 0.62 (0.78) | 0.87 |
      | topj_complete_j020_f05 | 464 | 0.43 (0.42) | 0.70 (0.78) | 0.86 |
      | topj_average_j030_f04 | 451 | 0.41 (0.39) | 0.69 (0.77) | 0.91 |
      | Z_4reps | 1,058 | 0.36 (0.30) | 0.49 (0.67) | 0.89 |
      | Z_6reps | 618 | 0.50 (0.49) | 0.62 (0.79) | 0.84 |

  - Decisions (user, 2026-11-27): the 2.3 shortlist is in Status. **Phase 5 (GTEx) is deferred:** 5-vs-5 ranks methods with gaps of about 10 SD, so it is needed only later, as a generalization check. Keep the subset sets (86 GB after /simplify) until Phase 3 is done.
- 2026-11-30: Step 2.3, ORA half run and reviewed.
  - Changes: `cev.py` "Biology" section (6 new tests, 24 in all, pass), `run.py bio-terms / bio-check / bio-runs / bio`, the `eval.bio` config, rules `cev_bio_*`, `report/biology.csv` (75 sets + 10 single-run rows) and headline columns (3 kept after the review, below). Run: 11 min, 78 jobs; every earlier `headline` / `metrics_all` / `robustness` column is identical to before.
  - `cev_bio_check` first failed on CellMarker (our reader trimmed a non-breaking space that readxl keeps, merging two spellings of one term). Fixed at the source at the user's choice, with the tolerance unchanged; now all 8 database x set tables match `run_ora.R` to 1e-12 and `gene_flag` differs for 0 of 17,280 run LVs.
  - Gene-shuffled nulls: 2–6% annotated in every set (bp and azimuth, overlap >= 3).
  - **Informativeness (75 sets).** Not independent of what we already have: `bp_best_all` (rho 0.93), `coh_bp` (0.98) and `coh_sum` (0.99) follow `median_overlap_to_consensus`, i.e. cohesion; `bp_recovered` / `azimuth_recovered` follow size (0.86 / 0.94); `azimuth_best_multi` is 0 in most sets. `yield_bp_strong_multi` follows size (0.70; 0.94 within hier). Annotated shares span only about 0.1 across the shortlist.
  - **Family comparison (multi-gene LVs), by two matchings; pairs reuse hier sets, so they are not independent.**
    - Same `n_lvs` (22 pairs): topj has about 100 more multi-gene LVs (22/22), lower per-LV strength (median bp best −1.0, wins 5%), higher strong yield (+25, wins 91%), lower `coh_bp_multi` (wins 27%).
    - Same number of multi-gene LVs (23 pairs): the gaps shrink to about nothing (bp best −0.5, wins 35%; strong share −0.01; coherence +0.01). The topj sets get there with about 280 fewer LVs, the difference being single-gene LVs.
    - Per LV (multi-gene; counterpart in the other family at cos >= 0.9 or Jaccard >= 0.25): modules both find are equal (bp best 9.2 topj vs 9.4 hier; the same module has the same best hit in half the pairs). topj-only modules (about 100 per set) are weaker: bp best 5.7, 65% annotated, 29% strong, 17.5% leakage (shared: 74%, 47%, 11%). They are far above the shuffled null (4%) and look like a single run's own multi-gene LVs (77%, 28%). hier-only modules are few (16 per set) but strong (8.5).
  - Consensus vs members: the median member and the consensus are equal (median gain 0; about half of the LVs gain). The median combine neither adds nor loses bp strength.
  - Leakage (|r| >= 0.2): topj +0.02 overall in every pair; 6–10% across sets vs 9–12% in single runs.
  - top-50 and top-185 agree in direction.
  - Reading: biology does not break the tie in either direction.
  - Review (user, 2026-11-30): headline `bp_best_multi`, `yield_bp_strong_multi`, `leak_r0.2`; `coh_bp` and `azimuth_annotated_multi` stay in `biology.csv` only. Correction to that review: strong GO BP share of multi-gene LVs is 0.42–0.49 in 8 of the 9 shortlist/reference sets and 0.39 in `topj_average_j020_f04` (single runs: mean 0.28).
- 2026-11-30: Step 2.3, GSEA half run. Reviewed and 2.3 ticked by the user on 2026-12-02; next is 2.5 (present a plan first).
  - Changes (all deleted on 2026-12-02; see commit f0ce10d): `envs/fgsea.{yaml,post-deploy.sh}` (fgsea 1.40.0, Bioconductor RELEASE_3_24 commit a32f814, R 4.5.3; `clamp-analyses` untouched, `check_setup.py` passes), `scripts/consensus_eval/{fgsea.R,gsea.py}`, config `eval.bio.gsea`, rules `cev_gsea_*` / `cev_fgsea_*`, both hooked into `consensus_eval_archs4`, 28 tests. Benchmark 62 min, shortlist 42 min (2,932 distinct LVs of 9 sets), `report/biology_gsea.csv`. Earlier report files byte-identical; its ORA rows equal `biology.csv`.
  - **Decision rule (fixed before the run): ORA stays the default.** Every method passes the null (share of shuffled LVs with a hit <= 7%, limit 10%), but no fgsea ranking beats ORA on replicability and on planted recovery in both patterns.
    - Hit Jaccard of reciprocal-best-hit pairs, GO BP / Azimuth: ORA top-185 0.22 / 0.18; `rank0` 0.16 / 0.10 (paired difference −0.11 [−0.14, −0.09] / −0.09 [−0.11, −0.06]); `raw_p1` and `log1p_p1` 0.04–0.06 / no hits. Spearman is not used: ORA's is mostly untouched terms tied at p = 1.
    - Planted GO BP power at strengths 0.1 / 0.2 / 0.4: concentrated, ORA185 0.79 / 1 / 1, `rank0` 0.01 / 0.31 / 0.97; spread, ORA185 0.03 / 0.16 / 0.43, `rank0` 0 / 0.25 / 0.95. `raw_p1` (PhenoPLIER's) <= 0.05 everywhere.
    - `raw_p1` annotates 12% of run LVs on GO BP and 0% on Azimuth; without the leading-edge >= 3 rule 26% and 0%. The newer version does not change this; 1.40.0 is conservative for the weighted rankings (raw p < 0.05 in 2.6–3.5% of null tests, 1.32.2: 5%).
    - `rank0` depends on the seed (random order of the ~94% zero loadings): mean hit Jaccard between seeds about 0.4 (GO BP) and 0.31–0.38 (Azimuth). A seed-averaged version was not tested.
    - Hub removal (single-gene LVs, top gene set to 0): ORA185 keeps its hits (Jaccard 0.91). `rank0` gives 0.29, but kept and removed LVs use different tie orders and two seeds of one LV already give about 0.4, so that is mostly seed noise.
  - **Shortlist:** in the two hier/topj pairs of similar size (`hier_average_*` vs `topj_average_j020_f04`) `rank0` points the same way as ORA: hier annotates and is strong more often, and GO BP strong yield is about equal. Across the 9 sets the methods' rankings agree only partly (Spearman of ORA185 with `rank0`, GO BP / Azimuth: annotated 0.78 / 0.67, strong share 0.47 / 0.39, yield 0.53 / 0.78), so a per-method ranking of 9 sets is not reliable. For Azimuth `rank0` finds more strong LVs than ORA (+34–62% yield); for GO BP it finds 34–46% fewer.
  - **fgsea crashes:** a worker died with `malloc(): unsorted double linked list corrupted` four times (one in the aborted first run, one in the benchmark, two in the shortlist), always fgsea 1.40.0 on GO BP; never with 1.32.2, but its 4,500 GO BP fits are too few to say it is version-specific (fewer than one crash expected at the 1.40.0 rate). Cause unknown. `fgsea.R` retries a dead LV with the same seed and recomputes 10% of LVs; all 4,878 re-checks (LV x database; 3,120 benchmark, 1,758 shortlist) matched bit for bit. It does not rule out a corruption that changes nothing we re-check.
  - **`select_metalvs.py gsea-best` (noted, not changed; the user's decision).** It takes the minimum p / padj and maximum NES over fgsea's 10 repetitions (PhenoPLIER takes the maximum p), with BH only over the 2 gene sets within an LV. A scratch re-run of the CRISPR fgsea step on Z_4reps (seed and version dependent; the real `gsea_best.csv` is not on this machine): current rule 52 of 1,058 metaLVs, maximum p over reps 32, BH over all 2,116 LV x set pairs 0 (min, median or max p). Raw p < 0.05 (max over reps): 60 LVs, no excess over chance. It feeds the supplementary table, `supp8` and Figure 5's `pass_gsea`.
  - **Bug caught before use:** fgsea p-values are floored at eps = 1e-10, so `strong` (p < 1e-10) would have scored every fgsea set 0. `strong` is now p <= 1e-10 and the best p is capped for every method.
- 2026-12-02: /simplify of the 2.3 ORA code.
  - Changes:
    - `cev.ora` tests each distinct (overlap, term size, query size) once over all blocks; this cut `hypergeom.sf` calls about 7x.
    - `bio-runs` reuses the pool-pass top-n hits for each run's baseline row.
    - `bio` reads the gene order from `terms.npz` and no longer decompresses `Z_all.npz`.
    - Smaller fixes: scipy `false_discovery_control` replaces our own BH; `term_jaccard` uses `jaccard`; shared `member_rows` / `clean_mask` / `CEV_BIO_ARGS`; config `bio.shared_min`.
    - Resources: `bio` 4 GB / 30 min, and a new `bio_pool` 8 GB / 60 min for the check and the runs.
  - Rerun of `cev_bio_check`, `cev_bio_runs`, 75× `cev_bio` and the aggregate: 4 min in all. `bio-runs` went from 7 min 20 s to 2 min 13 s, and the `cev_bio` fan-out from about 3.7 min to 70 s.
  - Results:
    - `bio.log` is identical (still 1e-12 against `run_ora.R`, and 0 `gene_flag` differences).
    - `baseline.csv` is identical.
    - `biology.csv` and `bio_per_lv.csv` are identical except the `coh_*` columns, which differ by <= 1.4e-7: the old Jaccard divided in float32.
- 2026-12-02: Replanned (user). 2.5 is superseded by the Saelens et al. 2018 module-detection benchmark (`lib/module-evaluation/`), which already has synthetic and real data with known modules. New Phase 3 runs it on every manuscript method, first as single runs and then with consensus. Old Phases 3/4/5 are now 4/5/6, and 2.6 is now 5.1. Two future ideas noted (harder synthetic data; human Perturb-seq). Nothing run.
- 2026-12-02: Step 3.1 done (both gates pass). Staged Zenodo 5532578 v2.0.0 (`workflow/config/module_eval_inputs.json`, md5s match) in `data/module_eval/{data,results}` (6.3 GB extracted), symlinked into the clone. New env `envs/module-eval.yaml` (py 3.9, numpy 1.23.5, pandas 1.5.3, sklearn 1.0.2, R fdrtool + rpy2, fisher 0.1.14; 0.2.0 pulls numpy 2). `results/` has published modules + scores for dummy, agglom, kmeans, meanshift, ica_zscore, spectral_biclust (no ica_fdr); the active `lib/clustering.py` has no FDR post-processing (it is in `lib/methods/clustering.py`), and all their ICA runs were unseeded.
  - Gate A (scoring): re-scored every published synth E. coli setting x 11 known-module defs (ica_zscore 168, agglom 24, dummy 4): max |Δ F1rprr_permuted| 3.6e-15.
  - Gate B (methods): agglom best setting rerun gives identical modules (11.968). ica_zscore best (k 100, std 3) published 13.743 vs ours 13.766 ± 0.031 over 10 seeds (range 13.70–13.79); FDR q<1e-3 on the same sources 13.19 ± 0.06 (no reference); dummy (null) 0.79–0.84. Sources (genes x 100, 10 seeds) kept in `data/module_eval/scratch_ica/` for 3.2. ICA takes 0.5 s per seed here.
- 2026-12-02: Step 3.2 done (scratch `fit_clampbase.R` + `score_32.py`; Z, `scores_32.csv` and log in `data/module_eval/scratch_clamp/`). synth E. coli, seed 0, CLAMPbase on per-gene z-scored E, K = 22 (GD x2), 68 (elbow x2), 100; best over each adapter's grid. Checks: adapter == `_ica_zscore` (13.755); known modules as modules 16.0 / F-aucodds 0.88; gene-shuffled nulls <= 0.79 / 0.06.
  - F1rprr / F-aucodds: ICA native (both tails) 13.8 / 0.74; ICA sign-oriented positive z 12.3 / 0.73; CLAMPbase K100 positive z 11.8 / 0.76, K68 11.1 / 0.76, K22 6.5 / 0.49 (agglom 12.0). Top-n%: 1% best for every model (CLAMPbase K100 8.6, ICA 8.0), falling with n to 4.6 / 3.6 at 5%; the variable-size z rule beats any fixed n.
  - **Both metrics reward duplication:** +100 copies of the best module raise CLAMPbase K100 top-1% from 8.57 to 9.63 (F1rprr) and 0.731 to 0.776 (F-aucodds). This matters for 3.5 (consensus removes duplicates).
  - Metrics disagree on order (F1rprr: ICA > CLAMPbase; F-aucodds: CLAMPbase >= ICA, but it spans only 0.73–0.77 across all models with K >= 68); flagged for 3.3. CLAMPbase passes the null by far: go to 3.3.
- 2026-12-02: Step 3.3 decided (user, as recommended): build, with the settings listed under 3.3 in Status. Next: 3.4 (present a plan first).
- 2026-12-02: Step 3.4a done. New area `module_eval` (`scripts/module_eval/{run.py,mev.py}`, 4 tests; `workflow/rules/module_eval.smk`, rules `mev_*`; target `module_evaluation`): fits reuse `scripts/pseudobulk/` unchanged. 117 jobs, about 2 h wall (CoGAPS 12–81 min per fit; the others under 2 min). Gates: published ICA training/test reproduced (13.631 / 13.040); every gene-shuffled null <= 0.91; CLAMPbase K100 12.01 vs 11.81 in 3.2, because `clamp.R` passes no `rseed` (deterministic SVD start; equals the pipeline Z to 2e-12), so CLAMPbase seeds differ only through `rsvd` (seed 5 vs 0: median best |cor| per LV 0.98).
  - Test F1rprr (training) / F-aucodds test: Flashier 13.3 (13.6) / 0.81; CLAMPbase 11.2 (12.9) / 0.81; NMF 10.0 (11.3) / 0.80; CoGAPS 8.3 (9.0) / 0.71; PCA 7.3 (7.7) / 0.68; ICA 5.7 (6.3) / 0.66. Published: ica_zscore 13.04, agglom 12.34. Chosen K is 100 for all but ICA (50); Flashier stops at 134–147 factors.
  - **Manuscript ICA is gene-mixing, not gene-source:** `pca_nmf_ica.py` fits FastICA on samples x genes and uses `mixing_` as gene loadings. Scratch check (E. coli, K100, same FastICA settings, genes as observations): 13.4 (z_both) / 12.2 (z_pos) vs 4.4 / 4.6 for the manuscript orientation. Not changed; the user decides (affects the manuscript's ICA too).
  - Also noted, not changed: pseudobulk `cogaps.R` applies `log1p` to already-log2 `cpm_filt.csv` (no effect here: synthetic E is linear).
- 2026-12-02: 3.4a review (user). Added `ICA_paper` (reference method: the framework's own `_ica_fastica`, sources as loadings; rule `mev_fit_paper`). Its E. coli K100 seed 0 equals 3.1/3.2 (13.755). Test F1rprr: ICA_paper 13.2 (z_both) / 12.7 (z_pos), next to Flashier 13.3; manuscript ICA stays at 5.7. Both reported from now on.
  - CLAMPbase seeds (user asked to check `lib/CLAMP`): the seed is meant to act through `set.seed()` before the randomized SVD, which is what `clamp.R` and the ARCHS4 runs do (`rseed` only shuffles B's SVD start; the GTEx seed script also passes it). On these 1.5k x 1.5k matrices `rsvd` is nearly exact (top-100 singular values differ < 0.1% between seeds), so seeds 0–4 give pairwise median best |cor| per LV 0.98 (svd seed only) / 0.96 (plus `rseed`). Input for the 3.5 plan: CLAMPbase consensus over seeds has little diversity to work with here.
- 2026-12-03: Init test (user idea: random starts if seeds give too little diversity). Scratch, E. coli K100, seeds 0-4, scored with `run.py score`; seed 0 of each default init equals the pipeline Z exactly. Similarity = median best |cor| per LV between seed pairs; score = E. coli F1rprr, best cutoff per definition, paper weights.
  - CLAMPbase SVD init vs random-normal B: similarity 0.98 vs 0.96, score 12.02 vs 12.08 (ranges 11.96-12.28 / 11.75-12.18). NMF nndsvd vs random: similarity 0.79 vs 0.82, score 9.98 vs 10.22. Nulls <= 0.71.
  - Reading: CLAMPbase reaches nearly the same solution from any start (stable, not an init artifact); NMF already varies across seeds with nndsvd. Random init buys no diversity for either: keep the manuscript inits. For 3.5: seed consensus can only help where seeds differ (NMF, ICA, CoGAPS); for CLAMPbase, diversity would have to come from data resampling instead.
- 2026-12-03: CoGAPS double-log check (user). Correction to the 3.4a note: synthetic E is in [0, 1], where log1p is mildly concave (slope 1 to 0.5), not an identity. Scratch, E. coli K100: rerun of the pipeline fit is exact; similarity log1p vs none 0.63, seed 0 vs seed 1 with log1p 0.59; score log1p 7.92 / 7.92 / 8.15 (pipeline, seed 0, seed 1) vs none 8.82 (seed 0). The log1p effect is within seed variation for the loadings; the +0.8 score is one seed, not conclusive.
- 2026-12-03: Retraction: there is no double log in the manuscript CoGAPS. Pseudobulk `cpm_filt.csv` is linear CPM (`preprocess.R`: `prepare_linear_cpm` with `--input-scale cpm`, then `preprocessCLAMP`, which only filters genes), so `cogaps.R` fits log1p(CPM), a single log. The earlier "already log2(CPM+1)" notes were wrong; the manuscript item was removed. In this benchmark CoGAPS gets log1p(E) of the linear [0, 1] synthetic E (above).
- 2026-12-03: Step 3.4b planned, protocol fixed, pilot run. Found: the paper pairs test datasets by network organism (not regnet) with weights per organism x definition, and scores human by regulatory-circuit coverage (so human is now 3.4c); real gene IDs are anonymised but the framework ships GO/KEGG matrices on them; `gss.R` (GSSig) is prior-free (PCA + clustered loadings), so the 3.3 note was wrong.
  - Fixes (`mev.train_test` / `weighted`, regnet keying in `run.py score`; 4 new tests, 8 pass): `published-check` now reproduces all 12 published numbers (ica_zscore, agglom x synthetic / E. coli-yeast / human x training / test); 3.4a synthetic summary unchanged (max |diff| 0). Published reference on our 4 datasets, training / test: ica_zscore 6.35 / 5.00, agglom 4.78 / 4.03.
  - Pilot (scratch, `data/module_eval/scratch_prior/`; ecoli_dream5 / yeast_dream5, K 100, training F1rprr): CLAMPbase 5.73 / 3.43; CLAMPfull real vs shuffled GO 5.62 vs 5.03 / 3.49 vs 3.11; PLIER 5.87 vs 5.58 / 3.60 vs 3.61; MOFA-FLEX 3.22 vs 2.37 / 2.32 vs 1.49; GO terms as modules 3.63 / 2.28. Gene-shuffled nulls <= 1.17, except MOFA-FLEX with the shuffled prior (1.72 / 1.78). Fits 3–12 min each. Not killed (MOFA-FLEX gains > 0.5 on both), so built: `run.py prior`, rule `mev_prior`, GSSig / CLAMPfull / PLIER / MOFA-FLEX (+ `-shufGO`), `report/prior_gain.csv`, target `module_eval_report`; CoGAPS skipped on `ecoli_colombos` (log ratios, E < 0). Full grid launched (user): 265 fits + 20 ICA_paper + 289 scores.
- 2026-12-05: Step 3.4b done (user). Full grid: 7.5 h, 578 steps, no failures; ICA_paper test 4.97 vs the published 5.00 on our 4 datasets; 3.4a synthetic rows unchanged. Test F1rprr, real minus shuffled GO prior (E. coli / yeast): MOFA-FLEX 0.30 / 0.67, PLIER 0.45 / 0.40, CLAMPfull 0.04 / 0.23; CLAMPfull vs CLAMPbase -0.12 / -0.29. No method passes the > 0.5-on-both rule. GO terms as modules score 2.74 (test). CLAMPfull does align LVs with GO (held-out AUC > 0.9: 28–62 LVs with the real prior vs 4–18 shuffled, K 100), but GO terms are not the regulatory modules.
  - CLAMPfull option sweep (scratch, `data/module_eval/scratch_clampopts/`; ecoli_dream5 / yeast_dream5, K 100 + 200, training): `multiplier` 20 / 50 and `doCrossval = FALSE` give gains -0.26 to 0.50, none > 0.5 on both. `var.prior = FALSE` (PLIER-style update) beats CLAMPbase by 0.29 / 0.29, but the shuffled prior gets almost as much (gain 0.06 / 0.21): the update helps, the GO content does not. Package issues: "Improvements to the CLAMP manuscript" item 3.
  - Loose end, not investigated: MOFA-FLEX with the shuffled prior scores 1.63 (test) on its gene-shuffled null; all others <= 1.08. Decision (user): close the prior question, defer 3.4c, plan 3.5 in a new session.
- 2026-12-05: 3.5 planned with the user (scope, module rule, LV QC, decision rule: Status 3.5). Input QC of the seed-0 K100 fits, 6 datasets: single-gene LVs about 0 (max 7%), so no filter needed; within-fit duplicates (|cos| > 0.9) about 0 except CoGAPS 17–50% on real data and NMF 14% on yeast_dream5. The module rule matters only for signed methods (ICA_paper test, positive / both tails: 12.67 / 13.24 synthetic, 4.97 / 4.74 real). Correction to the 3.4b entry: "4.97 vs the published 5.00" compares our positive-tail score; the like-for-like both-tails score is 4.74.
- 2026-12-05: 3.5a + 3.5b done (scratch `cons35.py`; outputs `data/module_eval/scratch_consensus/{a,b}/`). Test F1rprr, both tails, synthetic, K 100; single = full-data seeds 0–9 median (max) → consensus of 10 seeds / 10 subsamples: NMF 11.06 (11.29) → 12.52 / 12.60; ICA_paper 13.33 (13.48) → 13.29 / **14.01**; CLAMPbase 12.09 (12.23) → 12.52 / **13.32**. Fit similarity seeds → subsamples: NMF 0.80 → 0.76, ICA_paper 0.999 → 0.91, CLAMPbase 0.98 → 0.91. Consensus has fewer modules (76–85 vs 97–99), so not the duplicate effect.
  - Checks: seed-0 refits equal the pipeline Z; scores equal the pipeline (NMF z_pos 11.279 vs 11.265: one duplicate dropped by the QC); gene-shuffled null F1rprr <= 0.81; builder-only control (consensus of 10 copies of one seed) gains <= +0.14; builders merge similar LVs within one run (15–35% of NMF LVs).
  - Decision (user): diversity is what consensus needs, and subsamples give it to every method; pilot on real data (3.5c) before building.
- 2026-12-05: 3.5c done (scratch; `data/module_eval/scratch_consensus/real_{a,b}/`). `ecoli_dream5` + `yeast_dream5`, K 100, 10 subsamples vs full-data seeds 0–9; test F1rprr, both tails, single median (max) → consensus: NMF 2.62 (2.70) → 2.73, ICA_paper 4.36 (4.70) → 4.73, CLAMPbase 3.71 (4.00) → 3.75; all fail the rule. Subsample similarity is lower than on synthetic (CLAMPbase 0.67 / 0.58), so diversity is not the limit. Null F1rprr <= 0.97. F-aucodds: CLAMPbase 0.406 → 0.434, ICA_paper 0.370 → 0.397, NMF 0.407 → 0.377.
  - NMF on real data: within-run LVs are alike (median max cos to another LV of the run 0.85 yeast / 0.75 E. coli vs 0.56 synthetic; 8 duplicates per yeast run), so cosine builders merge a run into 3–21 LVs; not the per-gene shift added before NMF (only 1 of 14 duplicated LVs tracks it). Reading: dense non-negative loadings have a high baseline cosine; topj builders are safer for them.
  - Decision (user): positive about hierarchical consensus (gains in all 6 cases); next session runs 3.5d (K-diversity pilot from existing fits), then 3.5e only if it helps. 3.4d moves to 3.6. Future idea 3 is promoted to Phase 4; old Phases 4/5/6 are now 5/6/7.
- 2026-12-05: 3.5d done (scratch `code/k35d.py`; outputs `data/module_eval/scratch_consensus/kdiv/`). Consensus of the 3.4 seed-0 fits at K 25-300 vs the K-tuned single run (K x cutoff), test F1rprr both tails, single → consensus (gain): synthetic NMF 10.03 → 12.84 (+2.81), ICA_paper 13.24 → 14.32 (+1.08), CLAMPbase 11.22 → 11.96 (+0.74); real NMF 2.82 → 2.82 (0.00), ICA_paper 4.44 → 4.58 (+0.14), CLAMPbase 3.53 → 3.79 (+0.26). Fails the rule (real < +0.5); real results are ties within the K100 seed spread. F-aucodds gains -0.04 to +0.07.
  - Checks: QC'd singles equal the pipeline z_pos scores (NMF +0.02 from dropped duplicates); null F1rprr <= 0.99. Input QC: NMF real duplicates 4-16%, NMF synthetic K300 single-gene 19%; others <= 2%.
  - Caveat: K tuning itself costs on synthetic (K-tuned single is below the K100 seed range for NMF and CLAMPbase); against fixed K100 seeds, CLAMPbase consensus is level (11.96 vs 11.80-12.23).
- 2026-12-05: 4.1 planned with the user (Status 4.1–4.5). Read the cNMF and CSI-GEP Methods from the PDFs and scsim2 (notes under Phase 4). Pilot: scsim2 + a donor layer, a varying (A1) and a fixed-prevalence (A2) activity program, `high` vs `none` donor variation; bulk methods scored by per-program r and F1rprr; cNMF only as the positive control. User: CSI-GEP and the cNMF/CSI-GEP agreement go to OneK1K (4.4); cNMF on 2,000 genes as in the paper.
- 2026-12-05: 4.2 done (scratch `data/sc_programs/scratch/`; `code/{sim,score,cnmf_run,cnmf_ceiling,fits.sh,summary42}.py`; `sim/summary42.csv`). Checks pass: donor layer as set; our permuted baseline = `baseline.tsv` once pooled over the 3 datasets of a network; true spectra as LVs F1rprr 22.7 (shuffled 0.14); cNMF recovers all 12 programs (Kotliar r 0.975–0.99); input LVs clean (2 duplicates in 1,500). Rules 2 and 3 were recalibrated before any bulk fit (Status 4.2).
  - Test (rep 2, K x cutoff on rep 1), `high`: F1rprr / identity median r / A1 r: CLAMPbase 9.83 / 0.80 / 0.23, NMF 9.23 / 0.48 / 0.11, ICA_paper 7.09 / 0.60 / 0.12, ICA 6.01 / 0.58 / 0.15, PCA 2.50 / 0.40 / 0.16. Best A1 at any K: CLAMPbase K15 0.41 = 0.54 x oracle (0.75). cNMF on cells: A1 0.75.
  - `none`: F1rprr 1.6–2.1 (gene-shuffled null <= 1.55), A1/A2 r <= 0.07, identity median r 0.12–0.26 (multinomial proportion noise is real signal).
  - Verdict: rules 1, 3, 4 pass; **rule 2 fails** (no bulk method reaches 0.8 x oracle for A1), so by the kill rule bulk LVs here capture identity (= proportions) but not the activity program. Reading: A1's proportion-independent donor visibility is small (SD 0.019 vs 0.08 for identity); CLAMPbase A1 r rises with K (0.23 at K10 to 0.41 at K15).
- 2026-12-05: 4.2 dose-response (user; `code/dose42.py`, `sim/dose42.csv`; `sim.py --a1-sd --a1-types`, defaults reproduce the pilot). A1 proportion-independent donor visibility 0.019 / 0.040 / 0.088 (1x; SD 0.30; SD 0.30 + types 7–10; identity level is 0.08). Test A1 r at the trained K (K 10 for every method) / best K, oracle 0.75–0.77: CLAMPbase 0.23 / 0.41 → 0.05 / 0.70 → **0.79 / 0.79**; ICA_paper 0.12 / 0.27 → 0.51 / 0.53 → 0.61 / 0.62; NMF, ICA, PCA <= 0.52. Rule 2 passes at 4x (CLAMPbase) and at 2x only with a larger K.
  - Reading: the 4.2 fail is a visibility threshold, not a method limit: bulk LVs recover an activity program once its donor variation independent of proportions is about 2–4x our first setting, and CLAMPbase then matches the single-cell oracle. Training always picks K 10 (F1rprr is dominated by the 10 identity programs), which hides A1 at 2x. Whether real activity programs are that visible can only be measured on real cells (OneK1K).
- 2026-12-05: 4.3 decided (user): no sim benchmark yet; 4.4a measures on OneK1K cells whether real activity programs reach the 2x sim visibility (0.04), with a noise floor (within-type donor shuffles) and a pool (batch) check; one cNMF fit on up to 200 cells per donor at K {15, 20, 30}, about 2 h. K is chosen per program type (identity vs activity known modules) from now on. Plan, rule and cost under Phase 4.
- 2026-12-06: 4.4a steps 1–4 (scratch `code/{visibility,onek1k_subsample,cnmf_onek1k,onek1k_visibility,onek1k_isg}.py`, outputs `onek1k/`). Sim check: cNMF usages read 0.53–0.57x true usages, so thresholds restated in cNMF units (0.023; discuss 0.010–0.023) by cNMF on the 2x/4x sims (user). OneK1K QC clean (980 donors, 342–3,501 cells, 75 pools); cNMF K 15/20/30 on 196k cells took 14 min.
  - Visibility: top programs are technical (immediate-early, pool share 0.70; HNRNPH1, 0.89; ribosomal 0.032–0.044); one memory-T candidate at 0.025 (K 15 only); NK/CD8/B subtype programs 0.013–0.018; cell cycle at the floor; no ISG program (5/20 ISGs overdispersed). Pool shares mostly 0.3–0.5 (chance 0.08): batch is a large part of donor variation.
  - ISG gene-set score: vis/floor 3.7 (sim A1 2x 4.1), pool share 0.14. Decision (user): run the ISG bulk pilot (Status 4.4a step 5) before building 4.4b.
- 2026-12-06: 4.4a step 5, ISG bulk pilot (`code/onek1k_bulk.py`, outputs `onek1k/bulk/`, `pilot_scores.csv`): pseudobulk of all cells, 979 donors x 13,158 genes (all 20 ISGs kept); CLAMPbase / NMF / ICA_paper at K 15 and 30, seed 0; input LVs clean (no single-gene LVs, no duplicates). Best partial |r| (proportions regressed out) to the donor ISG residual, K 15 / 30: CLAMPbase 0.50 / **0.93**, ICA_paper 0.48 / **0.86**, NMF 0.29 / **0.87** (null95 0.10–0.11); the K 30 LVs have all 20 ISGs in their top 100 genes. Controls: Mono C proportion 0.95–0.99; IEG residual 0.73–0.89 (bulk LVs capture the batch-driven stress program too).
  - Reading: passes; bulk LVs recover a real activity program at about the 2x sim visibility, but only at the larger K, as in the sim. Phase 4 continues to 4.4b; 4.4c is ungated.

---

## Context

### Current method

`scripts/archs4/crispercas/cluster_metalv.py`, with rules in `workflow/rules/archs4_crispercas.smk:43-130` (ARCHS4) and `workflow/rules/consensus.smk` (GTEx, recount2, CLAMPbase). Config is in `workflow/config/consensus.yaml` and in `archs4.yaml`'s `crispercas:` section; the two copies must be kept in sync by hand.

1. **`cache`**: stack each run's Z.csv (18,423 genes × about 1,728 LVs per run, 17,280 LVs in total) into `Z_all.npz`.
2. **`noise` / `flags`**: flag an LV as technical if either of these holds:
   - `gene_flag`: Pearson correlation of loadings with log10 cDNA length or GC%, with |r| ≥ 0.2, BH FDR < 0.2 and |robust z| ≥ 4. The thresholds are hard-coded in `TH` in `scripts/archs4/technical_noise/run_analysis.R`.
   - `sample_flag`: 5-fold CV R² of the LV's B row on the technical covariates ≥ `noise_r2`, currently 0.15.
3. **`cluster`**: drop flagged LVs and L2-normalize the rest. Run complete linkage on 1−cos and cut at 1−`min_cos` (0.5), so every pair inside a cluster has cos ≥ 0.5. Keep clusters spanning ≥ `min_models` distinct runs (4). The consensus is the gene-wise median of the members' raw loadings. It is not renormalized, and a run that contributes several members counts several times.
4. Evaluation that already exists:
   - Within-cluster cosine (`cluster_summary.csv`).
   - ORA coverage (`run_ora.R` on the top 1% of genes, i.e. 185).
   - supp6: share of run modules that land in an MGM, CLAMPfull vs CLAMPbase.
   - Downstream: LINCS and PhenoPLIER GLS.
   - There is no top-gene Jaccard, no reproducibility analysis and no null.

### Existing consensus sets to compare against

These are in `/home/miltondp/projects/pivlab/ai-comp-exp/data/clamp_archs4/`.

| File | Contents |
|---|---|
| `CLAMPfull_canonical_seed{123,456,789,1001..1007}.rds` | The 10 fits, about 7.6 GB each. `MD5SUM.txt` is alongside. |
| `consensus/Z_4reps.csv` | 18,423 × 1,058. `min_models` 4, `noise_r2` 0.15 (current config). |
| `consensus/Z_6reps.csv` | 18,423 × 618. `min_models` 6 with the **old** `noise_r2` 0.25. Byte-identical to Marc's published set, whose `manifest.json` is in `clamp-gtex-thyroid`. |

### Goal

1. Build a way to measure, computationally and biologically, how well any method combines LVs, and apply it identically to every set.
2. Try consensus-index (ensemble) clustering as in PhenoPLIER: a k-means ensemble over many k and seeds, then a co-association matrix, then a consensus function, then choosing k by ARI agreement with the ensemble.
3. Compare the new approach against Z_4reps and Z_6reps.
4. If 10 ARCHS4 runs aren't enough, add GTEx runs.

### Decisions made (2026-11-25)

- Noise flags are not recomputed: that would need ARCHS4 preprocessing at about 200 GB RAM. (Revised 2026-11-26: the per-run noise dirs aren't on pivlab01, so flags come from the legacy `noise_flags.csv`; see Key facts.)
- Everything runs locally, including any extra GTEx fits.
- The work goes in a new Snakemake area, `consensus_eval` (rule prefix `cev_`), following the CLAUDE.md conventions from the start.

---

## Key facts (found during exploration)

- **Z_6reps is not a subset of Z_4reps.**
  - Its column names match the first 618 of Z_4reps, but its values differ: 87 of 618 columns have no Z_4reps match at cos ≥ 0.99, and 36 have none at ≥ 0.9.
  - The cause is commit `3085ab6`, which changed the config from `min_models` 6 / `noise_r2` 0.25 to 4 / 0.15.
  - Reproducing Z_6reps therefore needs flags at 0.25 and `min_models` 6.
- **Flag source (2026-11-26).** `data/legacy_archs4/consensus_6reps/noise_flags.csv` (fetched from pivlab01, from the old 6-rep consensus model) has exactly `cluster_metalv.py`'s `COLS` (`model, LV, gene_flag, technical_joint, sample_flag, any_flag`) for all 17,280 LVs. It was written at threshold 0.25. `technical_joint` is the 5-fold CV R² with no NAs, so flags at any r2 are `sample_flag = technical_joint >= r2` and `any_flag = gene_flag | sample_flag`, which is exactly `flags()` in `cluster_metalv.py:36-45`. `cev_flags` re-thresholds this file instead of calling `cluster_metalv.py flags`. The result plugs straight into `cluster_metalv.py cluster --flags`. Counts: 2,117 flagged at r2 0.15 (15,163 kept) and 1,324 at 0.25. `gene_flag` (873) is fixed, because it comes from `TH` in `run_analysis.R`.
- **Other legacy files in `data/legacy_archs4/consensus_6reps/`:** `Z.csv` (= `Z_6reps.csv`), `mgm_mapping.csv` / `cluster_summary.csv` (true 6-rep member lists), `manifest.json`, `ora/{bp,canonical,cellmarker,azimuth,archs4_cell_lines}/`, `traits/`, `lincs-projection.*`, `phenoplier_*`. Fetched from pico (`dbmila`, `/pividori_lab/marc_projects/`) on 2026-11-26:
  - `data/legacy_archs4/consensus_4reps/` comes from `clamp-analyses/output/98_final_models/consensus/archs4/`, minus `B.csv` (12.9 GB). `Z.csv` md5 = `Z_4reps.csv` (`44ce257…`). `mgm_mapping.csv` has the true 4-rep members (1,058 metaLVs, 6,591 members). Also present: `cluster_summary.csv`, `manifest.json` (min_models 4), `CLAMPfull_consensus.rds`, `ora/` (7 dbs, incl. reactome and gtex_tissues), `traits/`, `lincs-projection.*`, `projection.json`, `samples.tsv`, `annotations.csv.gz`.
  - `data/legacy_archs4/canonical_S123/{Z,summary}.csv, manifest.json` come from `clamp-analyses/output/98_final_models/clampfull/canonical/archs4/`. They're the reference for the byte-level export check in 0.4.
  - `data/legacy_archs4/noise_inputs/gene_properties.csv` comes from `tmp_clampbase_noise/inputs/`. It's gene-level (cDNA length, GC% per gene, 18,423 genes, mapped from the ARCHS4 h5), so it doesn't depend on the model and is fine for leakage (2.3).
  - Checked: no 4-rep member is flagged under the derived r2 = 0.15 flags, and no 6-rep member at 0.25.
  - **Don't use** `tmp_clampbase_noise/archs4_noise/`, `archs4_flags_r2_0.15.csv` or `archs4_zcache.npz`. They're the **CLAMPbase** screen: technical_joint correlates with CLAMPfull at r = 0.05, and gene_flag agrees on only 93% of LVs.
  - Not reachable: `clamp-analyses/output/98_final_models/consensus_models/` (owner-only `drwx------`). The CLAMPfull ARCHS4 `06_technical_noise/` and `04_crispercas*/00_mgm/` (incl. `Z_all.npz`) weren't found on either server. Marc's original checkout was at `/home/msubirana/Documents/pivlab/clamp-analyses` on an unknown machine.
  - Access: dbmila needs a password, so open a shared connection first (`ssh -fN -o ControlMaster=yes -o ControlPath=~/.ssh/cm-dbmila -o ControlPersist=8h dbmila`), then use `-o ControlPath=~/.ssh/cm-dbmila`. pivlab01 is the sakaiza server.
- **Do not edit `cluster_metalv.py`.** Nine rules list it as an input without `ancient()` (`archs4_crispercas.smk:79,95,109`; `consensus.smk:272,291,309,658,673,691`), so any edit reruns the existing consensus chain (ORA, GLS, LINCS) for every compendium. `rerun-triggers: mtime` doesn't help, because an edit changes the file's mtime. Call its subcommands, or load it via importlib like `tests/test_crispr_l1000.py` does. Possible follow-up: wrap those 9 inputs in `ancient()` (precedent: `archs4_crispercas.smk:50`), then factor `cluster_main` into importable functions.
- **`technical_noise_z` takes `Z.csv` without `ancient()`.** Never write a Z.csv into `output/98_final_models/clampfull/canonical/archs4/`: that triggers a rerun which needs the raw h5.
- **Model completeness gating** (`archs4_canonical.smk:12-34`).
  - A model counts as complete only when all of these exist and are non-empty: rds, B.csv, Z.csv, summary.csv, manifest.json, complete.
  - A partly filled folder raises `ValueError` while the job graph is being built.
  - The new area therefore stages its own files under its own root and never fills those folders.
- **What the `.rds` contains.** A list with `B, Z, U, C, L1, L2, Z2, heldOutGenes, Uauc, Up, summary, priorMatCV, priorMat, withPrior` (+ `call` in S123 only). Z is already an 18,423 × 1,728 data.frame with gene rownames, B a 1,728 × 605,614 data.frame, and summary has `LV`; L2 ≈ 456.94 in every run (one run differs at the 11th digit). Loading takes about 40 s and 12 GB RSS. `fit_clampfull.R:179-215` writes `write.csv(Z)` with gene rownames, `write.csv(B)`, and `write.csv(summary, row.names=FALSE)` with `LV_index` renamed to `LV`. Exporting the same way reproduces those files exactly. B is about 1,728 × 580k, about 18 GB as CSV. It isn't needed, so skip it.
- **Legacy model order:** `S123, S1001..S1007, S456, S789` (`A4_METALV_SEEDS` is sorted with key `(s<1000, s)`). The order decides linkage tie-breaks and metaLV numbering, so it is required for exact reproduction.
- **ORA** queries the top `ceil(18423 × 0.01)` = **185** positive genes. `run_ora.R` takes `--model-manifest`, like the existing metaLV ORA rules (n_samples is metadata only). The GO BP gmt is at `data/pathways/go_bp.Hs.symbols.gmt` (built in 0.5).
- **Local profile limits.** `large_fit_slot=0` blocks only `fit_canonical_clampfull` (archs4). ARCHS4 stability fits request `mem_mb=400000`, more than the local 96000, so they can't be scheduled locally (good). GTEx seed fits request 48 GB and *can* run, so dry-run first.
- **Environment state (2026-11-25).**
  - Conda is miniforge3 at `/home/miltondp/software/miniforge3`. `setup.sh` uses whatever conda is on PATH.
  - As of 2026-11-26 all three repo envs are built from their locks and `scripts/check_setup.py` passes every check. `clamp-analyses` was rebuilt from scratch (old env had CLAMP `818e13b`, no pip deps or comparison packages), then had setup.sh's pip, kernel, `install_analysis_packages.R` and `install_clamp.R` steps run (CLAMP now at the pinned `748559a`). `phenoplier-cli-neo` is untouched.
  - The user-level `ir-clamp` kernel (`~/.local/share/jupyter/kernels/ir-clamp`) points into the `clamp-analyses` prefix, so it now runs the rebuilt env.
  - Note: `conda create --file <explicit lock> --download-only` ignores `--download-only` and installs the env anyway.
  - Don't rerun `setup.sh`: it would reinstall pip, R packages and CLAMP into the existing `clamp-analyses`.
  - Hardware: 32 cores, 125 GB RAM, RTX 4090 with 24 GB.
- **Local data and outputs.**
  - The ARCHS4 h5 exists at `../clamp-technical-artifacts/base/input/human_gene_v2.5.h5`. It isn't needed for this plan.
  - Local `output/` uses an old layout and holds none of the consensus or noise outputs.
- **Hard-coded run counts.** `cluster_metalv.py:127` prints "/10 models" (text only). In new code, express replication as `min_frac` of the runs in the compendium or run subset (min_models = ceil(min_frac × n_runs)), and keep an absolute `min_models` only for the two frozen reproduction sets. This covers split-half (5 runs), LORO (9) and GTEx (20) with one rule. Likewise, set the k grid relative to the median number of LVs per run.
- **Metric review (2026-11-26, the 34 sets of step 2.2).** Spearman ρ across sets shows the 2.2 metrics collapse into three independent axes:
  - **Cohesion:** `mean_cos`, `min_cos`, `cos_to_consensus`, `jac_members`, `jac_to_consensus`, `iq` and `silhouette` correlate at 0.97–1.00.
  - **Size:** `coverage_c*` and `recall_c0.5` correlate at 0.99 with `n_lvs`.
  - **Redundancy:** `frac_redundant_c0.5` has ρ 0.06 with cohesion and 0.55 with size.
  - `recall_c0.9` (ρ 0.88 with size) is the only coverage measure that also asks whether the consensus looks like the run LVs.
  - Separation candidates tried:
    - Member-level ones collapse into cohesion or size: silhouette and Iq (ρ ≥ 0.98 with cohesion), assignment margin (own consensus − best other; ρ 0.93 with cohesion, −0.90 with size), misassigned members (0–1.3% in every set, no spread), and the pool-LV best-minus-second margin (ρ −0.99 with size).
    - Between-consensus separation does carry information: `frac_redundant_c0.5`, and the share of covered pool LVs matching ≥ 2 consensus LVs (ρ 0.96 with `frac_redundant_c0.5`, so the same thing). It separates complete from average linkage (13–29% vs 2–18%).
  - Cohesion metrics are partly circular for cosine-built sets: complete linkage guarantees `min_cos` ≥ the cutoff.
  - Purity barely varies: 8% of Z_4reps clusters have a duplicate run.
  - After 2.2b (32 grid sets): `median_overlap_to_consensus` has ρ 0.99 with `median_mean_cos` and `cos_to_consensus`, and −0.71 with `n_lvs`. For cosine-built sets it is the cohesion axis under another name. It is headlined because it stays non-circular for the 2.2c (Jaccard-built) sets, where cosine becomes the independent check.
- **Null calibration and reproducible LVs (r2 0.15 pool, 15,163 LVs).** The null shuffles gene order within every LV of one run, which keeps each LV's loading distribution and sparsity; it was run on 3 run pairs, seed 0.
  - Null best-hit cosine: median 0.103, p99 0.545, p99.9 0.841, max 0.93. So cos 0.5 is about the 1%-by-chance level for one run pair, and requiring 3 other runs makes chance matches negligible.
  - Observed best-hit cosine: median 0.454.
  - Top-gene Jaccard (top 185) null best hit: p99.9 = max = 0.031, against an observed best-hit median of 0.114 (p25 0.076, p75 0.221). Much better calibrated than cosine.
  - Only 57% of best hits are reciprocal: 71% at cos ≥ 0.3, 88% at ≥ 0.5, 98% at ≥ 0.7.
  - Replication score (cos of the 3rd-best other-run hit) is spread evenly with no break: p10 0.29, p50 0.56, p90 0.90.
  - Reproducible counts with m = 4 runs including its own:

    | Definition | LVs |
    |---|---|
    | best hit cos ≥ 0.5 (2.2) | 8,727 |
    | + reciprocal | 8,071 |
    | + Jaccard > null p99.9 (**adopted**) | 7,981 |
    | reciprocal + Jaccard > null, no cos cutoff | 11,212 (too lenient: 0.031 ≈ 11 shared genes) |

  - Among reciprocal cos ≥ 0.5 hits, only 1.4% have Jaccard within the null, so the Jaccard guard costs little here. It may matter more for 5-run halves or GTEx.
- **Single-gene-dominated LVs.** 28% of pool LVs carry > 50% of their squared norm on one gene (median share 0.24, p90 0.79). CLAMP loadings are non-negative and about 90% zeros.
  - Cosine between such LVs is driven by that gene: the null best hits at cos ≥ 0.5 come from LVs with a median top-gene share of 0.73.
  - 39% of the reproducible LVs (3,387 of 8,727) are single-gene dominated.
  - Consensus sets are *more* single-gene dominated than the pool (2.2b `frac_single_gene`):
    - 0.44–0.63 across the grid, against 28% of pool LVs;
    - Z_4reps 0.57, Z_6reps 0.46;
    - ρ 0.94 with n_lvs, so larger and looser sets admit more of them.
  - Check 2026-12-05 (user; scratch, read-only, Z_4reps = `cl_c050_m4_r015`, 1,058 metaLVs):
    - Pool (17,280 input LVs): top1_share > 0.5 25%, > 0.94 1.2%. Z_4reps: > 0.5 57%, > 0.94 25.5% (270). So the consensus is far more single-gene than its inputs.
    - In the 270 single-gene metaLVs, every member has the same top gene, but the members are only moderately dominated (median member share 0.75). Median pairwise member cosine is 0.74 with the top gene and 0.09 without it (multi-gene metaLVs: 0.77 and 0.67). For 91% of them the members' remaining genes disagree (cos < 0.3 without the top gene), against 11% of multi-gene metaLVs.
    - Example metaLV180 (WNT11, consensus share 1.00): 9 members with WNT11 shares of 0.53–0.97 and different tails: adipose stroma (S123:LV1534 CXCL14/FABP4/DPT; S1005:LV842 CCN5/PDGFRL/CFD), hedgehog/BMP (S1004:LV1356 PTCH2/GLI1/BMP8), nephron progenitor (S1006:LV554 OSR1/SIX2/FOXC2; S456:LV564 EYA1/SIX2/ITGA8). Counter-example metaLV1 (chrY: KDM5D, ZFY, UTY, DDX3Y, TXLNGY, EIF1AY, RPS4Y1, PRKY): members share the program even when their top gene differs (XGY2, WNT2B, NKD2).
    - Reading: a top1_share filter on input LVs alone (> 0.94 removes 1.2%) would miss most of this; the members are merged through one gene, and the median combine then drops their disagreeing tails, pushing the consensus share to about 1.
  - Jaccard of reciprocal best hits by cosine bin (2.2b):
    | Cosine bin | Median Jaccard | p10 |
    |---|---|---|
    | [0.3, 0.5) | 0.082 | 0.031 |
    | [0.5, 0.7) | 0.146 | 0.048 |
    | [0.7, 0.9) | 0.289 | 0.118 |
    | ≥ 0.9 | 0.418 | 0.242 |

    Even near-identical-cosine pairs share less than half of their top-185 genes. Over all reciprocal hits, Jaccard quantiles are p25 0.079, p50 0.167, p75 0.321; over those with cos ≥ 0.5, p25 0.138, p50 0.25, p75 0.40.
  - So the legacy method (cosine on raw loadings) partly clusters by top gene. This motivates 2.2c, and it is why the fidelity metric uses top-gene overlap rather than cosine.
- **Top-gene (topj) vs cosine sets (2.2c).** Clustering on 1 − top-185 Jaccard cuts single-gene consensus LVs a lot at matched size (median −0.14 `frac_single_gene`), at no gain in redundancy. Strict cuts (j0.15–0.2, f0.5–0.6, about 450–650 LVs) keep multi-gene recall and cosine cohesion close to the hier sets. At about 1,000 LVs, topj loses multi-gene recall too (0.25–0.29 vs 0.36–0.38). `recall_c0.9` rewards recovering single-gene LVs, so read it with `recall_multi_c0.9` (headline). No 2.2 metric breaks the tie between the families; split-half (2.4) is meant to.
- **Robustness (2.4).** Split-half on ARCHS4 is precise (split SD ≈ 0.01) but metric-dependent: cosine matching favors hier, top-gene matching favors topj, and for multi-gene LVs they tie. Use both `sh_share_c0.9_*` and `sh_jshare_j0.25_*` and compare at matched size. In 5-run halves min_frac collapses (0.3/0.4 → 2, 0.5/0.6 → 3). The gene-permutation null rules out cosine sets at f0.3 (10–125 chance LVs), and topj sets are null-clean. The run-label null is uninformative. A loose average top-gene cut (j0.05) can chain hundreds of LVs into one cluster whose median is all zeros (`unit_cols` handles it).
- **Builder exactness.** Set Z is float32. Compare it to CSVs in float32 (exact equality), not with an absolute float64 tolerance: loadings reach about 350, so the float32→float64 rounding is about 1e-5.
- **Code inputs are `ancient()` (2.2d).** `CEV_SCRIPT` (`run.py`) and `CEV_LIB` (`cev.py`) are wrapped once at their definitions in `consensus_eval.smk`, so new rules inherit it. Editing either file no longer reruns anything. After a real logic change, rerun the affected rule with `--forcerun <rule>`; its downstream jobs follow because their inputs become newer. `export_run.R` and `CEV_METALV_SCRIPT` stay plain inputs on purpose: they change rarely (see "Do not edit `cluster_metalv.py`").
- **PhenoPLIER code to port** (`/home/miltondp/projects/phenoplier/phenoplier/libs/clustering/`):
  - What to port: `ensembles/utils.py` (`generate_ensemble`, `get_ensemble_distance_matrix`, `run_method_and_compute_agreement`), `ensembles/eac.py`, `ensembles/spectral.py` + `methods.DeltaSpectralClustering`, `ensembles/measures.py` (`aari`), and `utils.compare_arrays` (NaN-aware and weighted).
  - Dependencies are only numpy, pandas, sklearn and tqdm.
  - Required fixes:
    - sklearn ≥ 1.4 renamed `affinity=` to `metric=`.
    - sklearn ≥ 1.6 renamed `force_all_finite=` to `ensure_all_finite=`.
    - Replace the slow Python-callable co-association with a vectorized version.
    - Drop the `IPython.display` import.
  - PhenoPLIER settings, for reference:
    - Ensemble: k = 2..60 × 5 seeds per algorithm, about 4,400 partitions.
    - Consensus functions: EAC (single, complete or average linkage) and SCC (δ in 0.2–0.5).
    - Selection: ARI was chosen because AMI and NMI rise with k. They picked SCC and the top `ari_median` per k, and kept every k with `ari_median` ≥ the 75th percentile.

---

## Design ideas (for discussion)

1. **The main yardstick is reproducibility across independent runs.**
   - If a method finds real modules, consensus sets built from *disjoint* subsets of runs should agree: 5 vs 5 for ARCHS4, 10 vs 10 for GTEx with 20 runs.
   - Match the two sets with the Hungarian algorithm on cosine. Report the fraction matched at cos ≥ 0.9 and the median matched cosine.
   - Leave-one-run-out (LORO) gives a robustness score for each consensus LV.
   - This is the main reason to add GTEx runs.
2. **Semi-synthetic generator:** superseded 2026-12-02 by Phase 3.
3. **Nulls calibrate the thresholds.**
   - Shuffling gene labels within each LV, per run, calibrates `min_cos`.
   - Shuffling run labels while keeping clusters calibrates `min_models`: how many clusters span ≥ m runs by chance.
4. **Computational metrics, per set** (revised after the 2026-11-26 review; see Key facts):
   - **Headline**, one metric per independent axis:
     - size: `n_lvs`;
     - fidelity: `overlap_to_consensus`, the share of a member's top-185 genes that are in the consensus's top-185, median over members;
     - separation: `frac_redundant_c0.5`, the share of consensus LVs with another consensus LV at cos ≥ 0.5;
     - `recall_c0.9`, the share of reproducible LVs with a consensus LV at cos ≥ 0.9.
   - **Diagnostics** (in `per_cluster.csv` / `metrics.csv`, not headlined): member cosine (mean, min), `cos_to_consensus`, member top-gene Jaccard, purity (n_models / n_lvs), max cos / Jaccard to another consensus LV, and coverage of each run at cos ≥ t.
   - **Dropped:** Icasso Iq and silhouette (identical to cohesion here).
   - **Reproducible LV:** has a *reciprocal* best hit with cos ≥ 0.5 and top-gene Jaccard above the gene-permutation null's p99.9, in ≥ `ceil(min_frac × n_runs) − 1` other runs (min_frac 0.4). With 10 runs that is 3 other runs; in 5-run halves it is 1.
   - Always compare sets at matched size, because coverage and recall rise with `n_lvs`.
5. **Biological metrics, per set.**
   - ORA with bp, canonical, cellmarker and azimuth: % of LVs with ≥ 1 term, % of pathways recovered, specificity (terms per LV) and redundancy (terms hit by several LVs).
   - Member pathway coherence: Jaccard of each member's significant pathways, from the per-run `summary.csv` (AUC > 0.7, FDR < 0.05).
   - Technical leakage: the gene_flag test applied to the consensus Z.
   - Later: LINCS drug–disease and PhenoPLIER traits.
6. **Read results as trade-offs, not single numbers.** Stricter sets look more cohesive but cover less. Plot cohesion against coverage and reproducibility, like a precision–recall curve, and always compare at matched set sizes too.
7. **Test the combination step separately from clustering.** Candidates, each rescaled to the median member norm:
   - `median`: the current method.
   - `run_median`: average within a run first, then take the median across runs.
   - `mean_l2`: mean of L2-normalized members.
   - `medoid`.
   - `rank1`: rank-1 SVD, with the sign set to positive and clipped at 0.
8. **Pitfalls specific to k-means.**
   - k-means forces every LV into a cluster, so singletons inflate n_models. Trim members far from the cluster medoid (`min_member_cos`, in the spirit of cNMF's outlier filter).
   - Choosing k by ARI against the ensemble leans toward the middle of the k grid. Always show the agreement-vs-k curves and confirm the choice with split-half and the Phase 3 benchmark.
   - The expected k is about #LVs / #runs, roughly 1,500 plus singletons, so the grid is about 250–3,000.
9. **Later alternatives:**
   - (Promoted to step 2.2c.) Cluster on top-gene overlap instead of cosine on raw loadings. Possible follow-ups: rank-weighted overlap (e.g. RBO) or cosine on transformed loadings (sqrt / rank).
   - Spectral clustering as the consensus function (what PhenoPLIER chose).
   - A graph of reciprocal best hits across runs, partitioned with Leiden.
   - A constraint of at most one LV per run in each consensus LV.

---

## Implementation

### Phase 0 details

Steps 0.1–0.3 are done; the Log and Key facts record how (`data/clamp_archs4` is a symlink because `data/` is gitignored, which keeps the personal path out of tracked config).

4. (Done.) Export with `cev_export_run` (R, `clamp-analyses`; readRDS takes about 40 s and peaks at 12 GB, so the rule requests 16 GB). It writes `runs/S{seed}/{Z.csv, summary.csv, manifest.json}`. `manifest.json` uses the `fit_clampfull.R:217-226` keys (`samples` = ncol(B), `latent_variables`, `genes`) plus L2 and md5, so `cev_ora` can pass `--model-manifest` exactly like the existing metaLV ORA rules. No B.csv. All 10 rds files were saved by `fit_clampfull.R` after its conversions (Z is a data.frame with gene rownames, summary already has `LV`), so the export is plain `write.csv` and matches byte for byte.
5. Build the GO BP gmt with the existing rule `generate_archs4_go_bp_gmt`.

### New files

```
scripts/consensus_eval/
  README.md            staging steps, set naming, how to run
  export_run.R         --rds --model --out-dir  → Z.csv, summary.csv, manifest.json
  cev.py               library (numpy/scipy/pandas/sklearn; py3.11 + 3.13; no cuml at top level)
  run.py               CLI subcommands: linkage, hier, eac, build, evaluate, compare, null,
                       coherence, leakage, aggregate   (flags come from cev_flags)
  kmeans_ensemble.py   cuML KMeans ensemble (gpu-kmeans env), optional PCA / gene bagging; reuse the
                       seed scheme base_seed + k*1000 + rep and provenance() from
                       scripts/archs4/projections/benchmark.py:21-31,169-186
  tests/test_cev.py    unittest on toy data (load via importlib like tests/test_crispr_l1000.py)
workflow/config/consensus_eval.yaml
workflow/rules/consensus_eval.smk
nbs/03_model_biology/02_archs4/06_consensus_eval/
  00_reproduction.ipynb (temporary, removed in 5.4)  01_ensemble.ipynb  02_computational.ipynb  03_biological.ipynb  04_summary.ipynb
```

Edits to existing files:

- `workflow/Snakefile`: add `configfile: "workflow/config/consensus_eval.yaml"` and `include: "rules/consensus_eval.smk"` **after** `consensus.smk`, because the new rules reuse the `con_*` helpers from `consensus.smk` (`con_models`, `con_model_dir`, and `con_noise_dir` for GTEx only) and globals from `archs4_crispercas.smk` (`A4_METALV_MODELS`, `A4_METALV_ORA`, `a4_metalv_ora_args`, `A4_CRISPERCAS_CFG`). For ARCHS4, `con_noise_dir` / `A4_METALV_TN` point at the noise dirs that were never found, so don't use them. Add a public `rule consensus_evaluation` at the bottom.
- Don't add it to `all` or `archs4_biology` yet; doing so would make `all` depend on the external `.rds` files.

What to reuse:

- **`cluster_metalv.py`**: call its `cache` subcommand, and feed `cev_flags` output to `cluster --flags`. Don't edit it (see Key facts). Flags come from re-thresholding the legacy file, not from its `flags` or `noise` subcommands.
- **Config globals and helpers** instead of new literals: model order `A4_METALV_MODELS`, top genes `A4_CRISPERCAS_CFG["top_n"]` (185), ORA `--top-pct {A4_CFG[ora][top_pct]}`, ORA databases `A4_METALV_ORA`.
- **`scripts/archs4/coverage/run_ora.R`** (superseded by `cev.ora` for 2.3; its legacy tables are what `cev_bio_check` compares against): pass `--model-manifest`, and get the database arguments from `a4_metalv_ora_args(db)`. Use `--lv-subset` for ORA deduplication and size-matched subsets instead of writing subset Z files. Aggregate the results the way `consensus_ora_aggregate` (`consensus.smk:480`) does.
- **`run_analysis.R --stage gene_level`** (superseded by `cev.gene_property_tests`, checked against the legacy `gene_flag`): use it for leakage, with `gene_properties.csv` symlinked. Its output already has r, `_FDR` and `_robust_z` columns for every test, so the variant without the robust-z rule is a column filter (|r| ≥ 0.2 and FDR < 0.2, the `TH` values at `run_analysis.R:39`), not a separate Python implementation.
- **PhenoPLIER clustering code**: port it into `cev.py` with the fixes listed in Key facts.
- **Hungarian matching**: `scipy.optimize.linear_sum_assignment`. The repo has no matcher besides the greedy one in `benchmark.py:49-62`.

`cev.py` contents (2.1 implemented loading/distance, hier, `replicated`, `median` and the metrics except `hungarian_match`; the rest lands with the step that first uses it):

- **Loading and distance:**
  - `load_lvs(npz, flags)` returns `LVTable(X, models, lvs, genes)`; `Xn` is a lazy `cached_property`.
  - `condensed_cosine_distance(Xn)`: an exact copy of `cluster_metalv.py:109-117`, so results stay identical. It's inline in `cluster_main`, so it can't be imported without editing that file. The reproduction test guards the copy.
- **Clustering:**
  - `hier_linkage(Xn, method)`, computed once per (noise_r2, linkage, run subset) and saved (n−1 × 4, tiny). `hier_partition(L, min_cos)` is then just `fcluster`, and every min_cos / min_models set reuses the same dendrogram.
  - `coassoc(partitions)`: every partition labels every LV, so the denominator is the scalar P (number of partitions). Accumulate co-membership counts in a dense uint8 matrix (P < 256; about 225 MB at n = 15k), and write 1 − count/P straight into the condensed float64 array in row blocks. Avoid per-partition sparse `H @ H.T`, whose nnz is Σ size² and blows up when one cluster is huge.
  - `eac(D, ks, method="average")`: one linkage, then `fcluster(maxclust=k)` for each k.
  - `eac_threshold`.
  - `compare_arrays`, and `agreement(ensemble, part)` returning ARI mean, median and SD (AMI optionally, on a subsample).
- **Set building:**
  - `replicated(labels, models, m)`.
  - `trim(labels, Xn, min_member_cos)`.
  - Combination functions: `median`, `run_median`, `mean_l2`, `medoid`, `rank1`.
- **Metrics:** `top_genes(Z, n)` (n from `crispercas.top_n`), `cluster_metrics`, `redundancy`, `pool_best_hits`, `reproducible`, `coverage`, `summarize`, and `hungarian_match(Za, Zb)` (2.4). `iq_silhouette` is removed in 2.2b, and `assign_members` was dropped.
- **Robustness:** `run_subsets(models, n_splits, seed)` (full, half{i}{a,b}, loro_{model}), `compare_sets` (Hungarian match for split-half, per-LV recovery for LORO), `gene_perm_null`, `label_perm_null`. Subset sets are built by the normal set rules, not inside these functions.
- **Storage:** sets store `Z.npy` (float32) plus `lvs.csv`. Write a CSV only where R needs it (`run_ora.R`, `run_analysis.R`).

### Step 2.2b: metric revision (done; see Log)

- **`cev.pool_best_hits`** also returns the best-hit index for each (LV, other run), so reciprocity can be checked: LV a's best hit b in run B has a as its best hit in run A. It also returns the top-gene Jaccard of each best-hit pair.
- **`cev.jaccard_null(B, runs, pairs, seed)`** shuffles the gene order within every top-gene row of run b and takes the best-hit Jaccard of each run-a LV, over `null_pairs` run pairs chosen by `null_seed`. It returns the `jac_null_q` quantile.
- **Outputs:** `cev_pool_hits` writes `hits`, `arg`, `jac`, `runs` and pool keys to `best_hits.npz`, plus `null.json` (threshold, quantiles, pairs, seed).
- **`cev.reproducible(hit_stages(...)["cos_reciprocal_jaccard"], m)`** = ≥ m − 1 other runs where the hit is reciprocal, cos ≥ `cos`, and Jaccard > the null threshold. m = `ceil(min_frac × n_runs)`.
- **Per-cluster metrics:**
  - Add `overlap_to_consensus`: |top(member) ∩ top(consensus)| / |top(member)|, the mean over members per consensus LV. Members with fewer than 185 positive genes use their own size.
  - Drop `jac_to_consensus`, `iq` and `silhouette`, and remove `iq_silhouette` and its test.
  - Keep `cos_to_consensus` as a diagnostic: it becomes the non-circular check for the 2.2c sets.
- **Headline table:** `cev_aggregate` also writes `report/headline.csv`, with the set parameters plus the `eval.headline` columns.
- **Tests:** reciprocity on a hand-built case where a broad LV is the non-reciprocal best hit of two specific ones; the Jaccard null on a toy (shuffled rows give a small threshold); and `overlap_to_consensus` on hand-made sets.
- **Run:** `cev_pool_hits`, `cev_evaluate` and `cev_aggregate`; the rest of the chain also reruns because `run.py` changed (about 3 min).
- **Check:** `n_reproducible` ≈ 7,981. The exploration used null seed 0 (Jaccard null p99.9 0.031); the configured `null_seed` may move the count slightly. Record the new headline table in the Log.

### Step 2.2c: hierarchical clustering on top-gene overlap (done; see Log)

The plan below was written 2026-11-27, after 2.2b, and was run as written.

**Idea.** Use the same hierarchical machinery as the `hier_*` sets, with one change to the distance: 1 − Jaccard of the LVs' top-185 positive-gene sets (`cev.top_genes`, the `run_ora.R` selection), instead of 1 − cosine of raw loadings. The consensus is still the median of raw loadings, and the evaluation rules are unchanged.

**Grid** (`grids.topj` in `consensus_eval.yaml`, 40 sets):
```yaml
topj: {linkage: [complete, average], min_jac: [0.05, 0.1, 0.15, 0.2, 0.3],
       min_frac: [0.3, 0.4, 0.5, 0.6], noise_r2: [0.15], combine: [median]}
```
- Why these values (2.2b, Key facts "Single-gene-dominated LVs"):
  - The null maximum is 0.036, so 0.05 is the loosest cut that is still above chance.
  - Reciprocal cos ≥ 0.5 hits have Jaccard p25 0.14, p50 0.25 and p75 0.40.
  - Even cos ≥ 0.9 pairs have a median Jaccard of only 0.42. Complete linkage requires *every* pair to clear the cut, so complete at 0.2–0.3 will probably give very small sets. Average linkage is more forgiving.
- After the run, keep the cuts whose set sizes fall in the cosine grid's range (about 300–1,700 LVs). Drop the cuts that give tiny sets from the grid, and record that in the Log. Don't tune beyond that.
- Name: `topj_{linkage}_j{min_jac*100:03d}_f{min_frac*10:02d}_r{r2*100:03d}_{combine}`, e.g. `topj_average_j010_f04_r015_median`. Add `cev_topj_name()` next to `cev_hier_name()` with the same assert on min_frac, and expand `grids.topj` into `CEV_SETS` in the same loop.

**Code changes:**
- `cev.py`:
  - `condensed_jaccard_distance(B)`: same layout and 256-row blocks as `condensed_cosine_distance`.
    - Intersections come from a float32 matmul of the boolean rows; float32 is exact for counts up to 185.
    - union = |a| + |b| − intersection.
    - The distance is 1 − inter/union, and **1 when union = 0** (an LV with no positive loadings). Check how many pool LVs have fewer than 185 positive genes, or none, and log it.
    - Use a sparse `B @ B[block].T` if the dense version is slow. B has about 185 nonzeros per row out of 18,423.
  - `hier_linkage(X, method)` is unchanged. Add `hier_linkage_jac(B, method)` and keep the cosine path untouched, so the two reproduce sets stay bit-identical.
  - `hier_partition(L, min_sim)`: rename the argument only. It is still `fcluster(t=1 − min_sim)`.
- `run.py`:
  - `linkage` gains `--dist {cos,jac}` and `--top-n`. For `jac`, it builds `B = top_genes(pool.X, top_n)` and stores `dist` in the npz.
  - `hier-set` takes the cut from `p["min_cos"]` or `p["min_jac"]` according to `p.get("dist", "cos")`. It asserts that the linkage npz's `dist` matches.
  - `headline.csv` picks up `dist` and `min_jac` automatically (`CEV_SET_PARAMS` is derived from the `CEV_SETS` keys).
- `consensus_eval.smk`:
  - Every set definition in `CEV_SETS` gets a `dist` key: `cos` for the reproduce and `hier` sets, `jac` for `topj`. Existing set names don't change.
  - The linkage path becomes `linkage/r{r2}/{dist}_{linkage}/{subset}.npz`, with a `dist` wildcard constrained to `cos|jac`. `cev_linkage` passes `--dist {wildcards.dist} --top-n {A4_CRISPERCAS_CFG[top_n]}`, and `cev_hier_set` builds the path from `CEV_SETS[wc.set]["dist"]`.
  - The cosine linkages move to `cos_*`, so the whole chain reruns (about 2 min). Delete the old `linkage/r*/{complete,average}/` dirs after the run.
- No rule edits are needed for evaluation or aggregation: `cev_evaluate` and `cev_aggregate` expand over `CEV_SETS`, so the topj sets join `metrics_all.csv` and `headline.csv` automatically.

**Tests** (`scripts/consensus_eval/tests/test_cev.py`):
- `condensed_jaccard_distance` equals `pdist(B, "jaccard")` on boolean toys. The toys need several blocks (set `BLOCK` small or use n > 256) and include one all-False row, where we expect 1. Note that scipy gives 0 there, so compare that row separately.
- A planted-module toy: the jac linkage recovers the modules at a cut between the within-module and between-module Jaccard.

**Run:**
- Dry run `consensus_evaluation`. Expect only `cev_*` jobs: 5 linkages (3 cos at their new paths, 2 jac), 74 `cev_hier_set`, 74 `cev_evaluate`, plus the checks and the aggregate.
- Do the real run. Record the time and peak memory of a jac linkage in Pitfalls, next to the cosine figure of about 12 s.

**Review with the user (and record in the Log):**
- Set sizes over the grid, and which cuts land in 300–1,700.
- Compare at matched `n_lvs` against the `hier_*` sets: pair each topj set with the hier set of the same linkage closest in size, or plot each headline metric against `n_lvs` by family. Look at:
  - `frac_single_gene`: is it lower than the cosine sets' 0.44–0.63? This is the main question.
  - `frac_redundant_c0.5`: is it lower at equal size?
  - `recall_c0.9`: does it change? It is cosine-based, so it is the independent check here.
  - `median_cos_to_consensus` and `median_mean_cos`: the non-circular cohesion check for Jaccard-built sets. `median_overlap_to_consensus` is now partly circular.
- Informativeness: Spearman ρ of the headline metrics within the topj family, and whether overlap and cosine cohesion come apart there (they had ρ 0.99 for the cosine sets).
- How many of Z_4reps' consensus LVs have a close topj counterpart (cos ≥ 0.9) in the size-matched topj set, and what the unmatched ones look like (`top1_share`).
- Then tick 2.2c, add a Log line, and update Key facts. Split-half (2.4) and biology (2.3) then apply to the topj sets like every other set.

### Step 2.4: split-half and LORO (next; runs before 2.3)

Moved ahead of 2.3 on 2026-11-27, after the 2.2c review. Not run yet. Present a plan for it first (working style); the procedure is already sketched in Design ideas 1 and 3, "Rules" and "Split-half and LORO procedure" below.

**Why it goes first.**
- **It is the agreed main score, and nothing else can settle cosine vs top-gene.** The 2.2 metrics are either size-driven (coverage, recall), circular for one family (cohesion: cosine for `hier_*`, top-gene overlap for `topj_*`), or biased by single-gene LVs (`recall_c0.9` rewards recovering them). After 2.2c the two families trade off (topj: far fewer single-gene LVs; hier: higher recall at Z_4reps' size), and there is no neutral metric to break the tie. Split-half asks directly whether a method's consensus LVs come back when it is run on disjoint runs, and it applies identically to every family, including the Phase 5 ensembles.
- **It shrinks the grid before the expensive step.** 2.3 runs `run_ora.R` on 4 databases plus leakage and coherence. Running it on all 74 sets is wasteful when 2.4 can leave a few candidates per family. ORA is deduplicated by top-gene set, but the grid sets still differ enough that the union is large.
- **It decides Phase 7 early.** If 5-vs-5 halves on ARCHS4 are too noisy to rank methods, the fix is 10 extra GTEx fits (48 GB, 8 threads each). That's the biggest compute decision left, so it should be made before more analysis is built on ARCHS4 alone.
- **It is cheap and needs no new inputs.** It reuses `cev_linkage` / `cev_hier_set` through the `{subset}` wildcard (`CEV_SUBSETS`, today only `full`). A 5-run half has about 7.5k LVs, so each linkage costs about a quarter of the full one.
- **The label-permutation null calibrates `min_frac`.** Shuffling run labels while keeping clusters gives the number of clusters spanning ≥ m runs by chance. That number would justify (or prune) the `min_frac` axis of both grids before 2.3 and Phase 5 inherit it.

**Settle with the user before running.**
- **Scale.** With `split_half.n_splits: 10` there are 20 halves plus 10 LORO subsets, i.e. 30 subsets. That's 150 linkages (5 dist × linkage × r2 combinations) and 2,220 set builds. Each build reloads `Z_all.npz`, so this may take about an hour. Options: start with n_splits 5, build only the `full` set's family (not the reproduce sets), or build every cut of a subset in one job.
- **Reproduce sets.** `cl_c050_m4_r015` has the same metrics as `hier_complete_c050_f04_r015_median`, so leave it out of the subsets (an absolute `min_models` 4 means something else in a 5-run half). `cl_c050_m6_r025` (r2 0.25) has no grid twin. Either skip it, or add a `hier_complete_c050_f06_r025` twin.
- **Score.** Hungarian match of half a vs half b (`scipy.optimize.linear_sum_assignment`). Report the fraction matched at cos ≥ 0.9 and the median matched cosine, **plus the matched top-gene Jaccard**, so that neither family is scored only in its own metric. LORO: each full-set consensus LV's recovery rate at cos ≥ 0.9 across the 10 leave-one-out sets.
- **Stratify by single-gene.** A single-gene LV probably reproduces easily, because the same hub gene recurs in every run, so split-half could favor the cosine sets for the reason 2.2c set out to fix. Report split-half separately for single-gene and multi-gene consensus LVs (`top1_share > eval.single_gene`), in the same way as `recall_multi_c0.9`.
- **Size.** Match rates depend on set size, so compare at matched `n_lvs` as in 2.2c.

**Decisions (user, 2026-11-27).**
- **10 splits, batched builds.** 30 subsets (`half{0..9}{a,b}`, `loro_{model}`) plus a `geneperm0` pseudo-subset. Halves are seeded draws of 5-run combinations that contain the first model, so no split is drawn twice. Subset sets are built by one `cev_subset_sets` job per (r2, dist, linkage, subset), which loads the cache once and writes every cut of that dendrogram to `subsets/r{r2}/{dist}_{linkage}/{subset}/{set}/`. `cev_hier_set` stays `full`-only and unchanged.
- **Reproduce sets** are not rebuilt on subsets. Z_6reps gets a grid twin instead, `hier_complete_c050_f06_r025_median` (a second `grids.hier` entry). `cev_set_check` checks each reproduce set's twin (`hier_complete_c050_f04_r015_median` too) against the `cluster_metalv.py` output.
- **Gene-permutation null: 1 permutation** (`geneperm0`: all runs, gene order shuffled within every pool LV, through the same linkage and set rules; expect about 0 kept clusters). The run-label null (`eval.null`) does the calibration. It shuffles run labels over the full dendrogram's cut and counts clusters that span ≥ m runs.
- **Scores** (`cev_compare` → `sets/{set}/eval/{split_half,loro,robust}.csv`):
  - **Split-half.** Hungarian match on cosine. `sh_share_c0.9` = the share of LVs in both halves whose partner has cos ≥ `match_cos` (= matched pairs / mean size). Also the median paired cosine and top-gene Jaccard. Each of these is reported for all, single-gene and multi-gene LVs (the LV's own `top1_share`), as mean and SD over the 10 splits.
  - **LORO.** Each full-set LV's share of the 10 leave-one-out sets with a best cos ≥ `match_cos`.
- **min_frac collapses in 5-run halves.** `resolve_min_models` gives 2, 2, 3, 3 for min_frac 0.3, 0.4, 0.5, 0.6, so in split-half f03 = f04 and f05 = f06. LORO (9 runs) gives 3, 4, 5, 6, the same as full. So split-half ranks (linkage, cut) at 2 or 3 runs, and LORO is what separates min_frac.

### Step 2.3: biological metrics (ORA half, then GSEA half)

Approved plan, 2026-11-30.

**Engine.** `cev.ora` (vectorised hypergeometric, BH within LV over the terms an LV overlaps) replaces `run_ora.R` here, and `cev.gene_property_tests` / `gene_flag` replace `run_analysis.R --stage gene_level`. `cev_bio_check` holds both to the legacy outputs, and every scoring rule takes its `.ok` as an input:
- ORA vs the legacy `enrichment.csv.gz` of both reproduce sets and the 4 databases: same rows at p.adjust < 0.05, equal counts, p and p.adjust within 1e-9 relative, same eligible terms.
- `gene_flag` vs the legacy flags of the 10 runs: 0 differences.

**Decisions (user, 2026-11-30).**
- Databases: bp and azimuth are held out (headline); canonical and cellmarker are in-sample (CLAMP's prior was C2ALL + Reactome + CellMarker; GO BP overlaps Reactome in content, so it is not fully independent). `archs4_cell_lines` is not used.
- A term counts as a hit at p.adjust < 0.05 **and** overlap >= 3 genes. Without the floor, Azimuth's 5–10-gene terms hit 14–21% of gene-shuffled consensus LVs.
- The same ORA is repeated at the top 50 genes for the held-out databases, since top-185 is the gene set `topj` clusters on.
- CellMarker is read as readxl does: only ASCII whitespace is trimmed, so `Spermatogonial stem cell` and the spelling ending in a non-breaking space stay separate terms, as in `run_ora.R`. (The first `cev_bio_check` failed on this.)

**Metrics** (all / single-gene / multi-gene LVs): share annotated with its gene-shuffled null, median best -log10 p, share strong (p < 1e-10), terms per LV, distinct best terms, mutual-best LV–term pairs, % terms recovered (saturated, not headlined); **yield** (number of strong LVs, and share of `n_lvs`); consensus minus median-of-members best -log10 p; member coherence (pairwise Jaccard, held-out bp hits and in-sample CLAMP pathways, with a shuffled-member null); leakage. `bio/runs/baseline.csv` scores the 10 runs' own LVs the same way.

**GSEA half (done 2026-11-30, results in the Log; dropped and its code deleted on 2026-12-02, user).** `fgsea` in its own env with a pinned revision >= 1.37.1 (tied gene sets, p-values near ES = 1); `clamp-analyses` keeps 1.32.2, which clusterProfiler and the CRISPR step use. Benchmark: calibration on shuffled LVs, replicability over reciprocal-best-hit run pairs, planted terms (two patterns), hub sensitivity, cost; then the shortlist. Pilot (16 Z_4reps LVs, 1.32.2): with `gseaParam = 0` and zero loadings left in gene-name order every shuffled LV was 'annotated'; random tie order fixed that. Pilot numbers are hypotheses; the benchmark uses other LVs.

### Config: `workflow/config/consensus_eval.yaml` (sketch)

Only what is genuinely new goes here. The rules derive the rest:
- model order: `A4_METALV_MODELS`
- noise flags: `consensus_eval.compendia.archs4.legacy_flags` (legacy file; `con_noise_dir` isn't available locally)
- gene properties: `consensus_eval.compendia.archs4.gene_properties` (legacy file; used only for leakage)
- top genes: `crispercas.top_n`; ORA top % and databases: `archs4.ora.top_pct` and `A4_METALV_ORA`.

This keeps the plan from adding a third hand-synced copy of the seeds and paths.

```yaml
consensus_eval:
  root: output/03_model_biology/02_archs4/07_consensus_eval   # {root}/{compendium}/...
  notebooks: nbs/03_model_biology/02_archs4/06_consensus_eval
  compendia:
    archs4:
      rds: data/clamp_archs4/CLAMPfull_canonical_seed{seed}.rds
      md5: data/clamp_archs4/MD5SUM.txt
      legacy_flags: data/legacy_archs4/consensus_6reps/noise_flags.csv
      gene_properties: data/legacy_archs4/noise_inputs/gene_properties.csv
      reference_dir: data/legacy_archs4/canonical_{model}   # export check (staged con_ref model)
  reproduce:   # frozen legacy sets: absolute min_models, checked against the external Z
    cl_c050_m4_r015: {linkage: complete, min_cos: 0.5, min_models: 4, noise_r2: 0.15,
                      external: data/clamp_archs4/consensus/Z_4reps.csv,
                      members: data/legacy_archs4/consensus_4reps/mgm_mapping.csv}
    cl_c050_m6_r025: {linkage: complete, min_cos: 0.5, min_models: 6, noise_r2: 0.25,
                      external: data/clamp_archs4/consensus/Z_6reps.csv,
                      members: data/legacy_archs4/consensus_6reps/mgm_mapping.csv}
  grids:       # the .smk expands each grid into set names and the {set} wildcard constraint
    hier:     {linkage: [complete, average], min_cos: [0.4, 0.5, 0.6, 0.7],
               min_frac: [0.3, 0.4, 0.5, 0.6], noise_r2: [0.15], combine: [median]}
    ensemble: {ensemble: [km_full, km_pca256], k: [auto], min_frac: [0.4], noise_r2: [0.15],   # not in the yaml yet
               min_member_cos: [0.3], combine: [median, run_median, mean_l2, medoid, rank1]}
    topj:     {linkage: [complete, average], min_jac: [0.05, 0.1, 0.15, 0.2, 0.3],   # 2.2c, not in the yaml yet
               min_frac: [0.3, 0.4, 0.5, 0.6], noise_r2: [0.15], combine: [median]}
  ensembles:   # pure k-means; hierarchical cuts are merged in cev_eac from the CPU linkages
    km_full:   {pca: null, k: [250, 500, 750, 1000, 1250, 1500, 1750, 2000, 2500, 3000],
                seeds: 5, base_seed: 20261125, max_iter: 300, feature_fraction: 1.0}
    km_pca256: {pca: 256, k: [250, 500, 750, 1000, 1250, 1500, 1750, 2000, 2500, 3000],
                seeds: 5, base_seed: 20261125, max_iter: 300, feature_fraction: 1.0}
  hier_cuts: {linkage: [complete, average], min_cos: [0.3, 0.4, 0.5, 0.6, 0.7]}   # added to ensembles in eac
  consensus: {method: eac_average, k: [600, 800, 1000, ..., 3000], select: ari_median}
  eval: {pool_r2: 0.15, cos_thresholds: [0.5, 0.7, 0.9], match_cos: 0.9,
         reproducible: {cos: 0.5, min_frac: 0.4, jac_null_q: 0.999, null_pairs: 3, null_seed: 3},
         headline: [n_lvs, median_overlap_to_consensus, frac_redundant_c0.5, recall_c0.9],
         split_half: {n_splits: 10, seed: 1}, loro: true, null: {n_perm: 3, seed: 2}}
  resources: {export: {mem_mb: 32000, runtime: 120}, ensemble: {mem_mb: 16000, gpu: 1, runtime: 600},
              set: {mem_mb: 12000, runtime: 60}, eval: {mem_mb: 12000, runtime: 120}}
```

Set names come from the grid values, for example `hier_complete_c050_f04_r015_median`, so a name can't contradict its parameters. Use only the resource keys that every profile already defines (`mem_mb`, `runtime`, `gpu`). A hierarchical build peaks at about 5 GB (`crispercas_metalv_cluster` requests 16 GB), so 12 GB leaves room. Raise it only where a measurement shows the need. ORA rules use `ora_slots` and `ora_mem_mb`, like `archs4_coverage.smk:365`.

### Rules: `workflow/rules/consensus_eval.smk` (prefix `cev_`)

`{subset}` is `full`, `half{i}{a,b}` or `loro_{model}`, from `run_subsets()`. Split-half and LORO sets go through exactly the same rules as the full sets.

```
cev_export_run (R)            ancient(rds) -> runs/{model}/Z.csv, summary.csv, manifest.json
cev_zcache                    runs/*/Z.csv -> Z_all.npz            (cluster_metalv.py cache, A4_METALV_MODELS order)
cev_zcache_check              Z_all.npz keys vs ancient(legacy noise_flags.csv) -> checks/zcache.ok
cev_flags                     ancient(legacy noise_flags.csv) -> noise/flags_r{r2}.csv  (re-threshold technical_joint)
cev_reproduce_set             Z_all + flags -> reproduce/{set}/{metaZ.csv, cluster_summary.csv, ...}
                              (unchanged cluster_metalv.py cluster; the reference that cev_hier_set must match)
cev_linkage                   Z_all + flags -> linkage/r{r2}/{dist}_{linkage}/{subset}.npz  (dist cos|jac from 2.2c; one dendrogram, shared by all cuts)
cev_hier_set                  linkage + Z_all -> sets/{set}/{subset}/{Z.npy, lvs.csv, members.csv, meta.json}
cev_reproduction              reproduce/{set} vs ancient(external Z, legacy members) -> report/reproduction/{set}.csv
                              (fails unless max|ΔZ| < 1e-6, names equal and member sets equal)
cev_ensemble     [gpu-kmeans, gpu=1]  Z_all + flags -> ensembles/{ens}/{subset}/partitions.npz   (k-means only)
cev_eac                       partitions + hier cuts from cev_linkage
                              -> ensembles/{ens}/{subset}/{agreement_by_k.csv, consensus_partitions.npz, selected_k.txt}
cev_ensemble_set              -> sets/{set}/{subset}/...   (replication filter -> trim -> combine; CPU)
cev_evaluate                  sets/{set}/full -> sets/{set}/eval/{metrics.csv, per_cluster.csv, coverage.csv}
cev_compare                   sets/{set}/{half*,loro_*} -> sets/{set}/eval/{split_half.csv, loro.csv}   (one CPU rule)
cev_null                      -> null/{gene_perm,label_perm}_r{r2}.csv
cev_bio_terms                 ORA databases -> bio/terms.npz   (terms x genes, read once)
cev_bio_check                 cev.ora vs legacy run_ora.R tables, gene_flag vs legacy flags -> checks/bio.ok
cev_bio_runs                  ORA of every run LV -> bio/runs/{run_lvs.npz, baseline.csv}
cev_bio                       sets/{set}/full -> sets/{set}/eval/{bio_per_lv.csv, bio.csv}   (one per set)
cev_aggregate                 -> report/{metrics_all.csv, headline.csv, robustness.csv, biology.csv}
cev_report_00..04 (notebook:) -> report/*.complete
consensus_eval_archs4 (aggregate)  ->  Snakefile: rule consensus_evaluation
```

Rule conventions:

- Wrap every external, rsynced or legacy input in `ancient()`.
- List the new scripts as rule inputs.
- Only `cev_ensemble` runs in `gpu-kmeans`. Everything else, including EAC, runs in `clamp-analyses`, so every set is built with the same scipy.
- Keep `cev.py` free of top-level imports of cupy or cuml.
- The external Z files feed only `cev_reproduction`. They become sets of their own (evaluated separately) only if reproduction fails (step 1.4).
- ORA results per LV don't depend on the set (BH runs within each LV). Nested grid sets share most of their LVs, so ORA runs once on their union.

Split-half and LORO procedure:

- Split-half draws seeded halves of the runs; `min_models = ceil(min_frac × n_runs_in_subset)`.
- `cev_compare` matches the two halves' sets with the Hungarian algorithm.
- LORO reports each consensus LV's recovery rate at cos ≥ 0.9 across the leave-one-run-out sets.
- Ensembles and linkages are keyed by `{subset}`, not by set. Sets that share an ensemble differ only in combine or trim, so they reuse the same GPU work.

### Pitfalls

- **Memory and compute.**
  - For about 15k LVs, the uint8 co-association counts take about 225 MB and the condensed float64 distance about 0.9 GB. Avoid dense `1 − C` and `squareform` temporaries.
  - One cosine-distance-plus-linkage build takes about 12 s at n = 15k (8 s distance, 3 s linkage, measured alone), which is why linkages are cached per (r2, dist, linkage, subset). With 5 linkages running at once (2.2c run) cosine took about 67 s and top-gene Jaccard 30 s (average) / 44 s (complete), including `top_genes`; the jac linkage stays within the 16 GB linkage request.
  - k-means on 18k dimensions takes about 1 s per iteration at k = 3000 on CPU, so use cuML on the GPU; PCA-256 is about 70× cheaper.
  - AMI with thousands of clusters is slow, so use ARI as the main criterion.
  - Split-half / LORO (2.4): 155 subset linkages + 155 batched subset builds + 73 compares took about 18 min locally (4.8 GB peak). The subset sets take 86 GB (133 GB before the /simplify pass: in halves, f03/f04 and f05/f06 resolve to the same min_models, so the twin set now symlinks the first one's `Z.npy`), because halves keep clusters at 2–3 of 5 runs. Only the compare outputs are needed downstream, so the subset `Z.npy` files can be deleted (Snakemake would rebuild them if asked).
- **Rescaling.** `mean_l2`, `medoid` and `rank1` change the loading scale. ORA uses ranks only, but projection uses L2 from the reference, so rescale to the median member norm.
- **Size.** Set sizes differ (618 vs 1,058 vs the ensemble sets), and ORA % and coverage depend on size. Report size-matched results: top-N by n_models, plus random subsets (via `run_ora.R --lv-subset` / lookups into the shared ORA results).
- **GTEx notebooks.** Decide before Phase 7 whether GTEx gets sibling notebooks under `nbs/03_model_biology/01_gtex/` or executed-notebook names that include `{compendium}`.
- **GTEx seeds.** Don't append the extra seeds to `consensus.seeds`: ARCHS4 shares that list, and `con_models("archs4")` would point at missing models.

---

## Verification

- `python -m unittest discover -s scripts/consensus_eval/tests` (in `clamp-analyses`). The tests cover:
  - `coassoc` against PhenoPLIER's slow version.
  - `eac` recovering a planted partition.
  - `hier` + `median` reproducing `cluster_metalv.py cluster` exactly (and `cev_hier_set` for the two reproduce sets equal to `reproduce/{set}/metaZ.csv` and `cluster_summary.csv` members).
  - The weighting in `run_median`.
  - `rank1` being non-negative.
  - Purity, redundancy, coverage, reciprocity and `overlap_to_consensus` on hand-computed cases (Iq/silhouette were dropped in 2.2b).
  - The Jaccard distance against `scipy.spatial.distance.pdist(metric="jaccard")` on boolean toys (2.2c).
  - Hungarian matching.
  - `min_frac` → min_models resolution for full, half and LORO subsets.
- `snakemake --profile workflow/profiles/local --dry-run consensus_evaluation` lists only `cev_*` jobs.
- `cev_zcache_check` and `cev_reproduction` pass.
- Sanity checks:
  - A stricter `min_cos` raises cohesion and lowers coverage.
  - The gene-permutation null gives close to zero replicated clusters.
  - Phase 3: the 3.1 and 3.2 gates pass.
  - The metrics separate Z_4reps from Z_6reps in sensible directions; check this before scoring the ensemble sets.
- Notebooks 00–04 render, and their `.executed.ipynb` files get reviewed.
