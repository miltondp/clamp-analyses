# PLAN 2: primary CD4+ T-cell Perturb-seq as ground truth for CD4 T-cell modules

> **How to resume:** open this file and find the first unchecked step. Do only that step in a
> session. When it's done, tick its box, record the outcome under "Log", and stop. Every step
> starts with a dry-run or a review: never launch heavy jobs without confirming the job list first.
>
> **Where this lives:** worktree `/home/miltondp/projects/clamp/clamp-analyses-perturbseq-cd4t`,
> branch `perturbseq-cd4t` (from `origin/main`). It was written 2026-11-30 in the abandoned
> Perturb-seq worktree (`../clamp-analyses-perturbseq`, branch `perturbseq-benchmark`), which still
> holds the outputs and the rules not copied yet. Its `PLAN.md` has the history behind "Why" (the last Log
> entries: the external review and "Project stopped"); it is long, so read it only if a step needs it.
>
> **Git remote:** always `origin` = `git@github.com:miltondp/clamp-analyses.git` (the user's account).
> Never push to `upstream` (pivlab). Commit only when the user asks.

## Why
The first attempt scored PBMC donor-pseudobulk modules against K562 CRISPRi regulons. It failed
for design reasons, not implementation:
1. **Cell-type mismatch.** K562 is an erythroleukemia line and no PBMC cell type matches it. Only
   55% of the Z genes were scored, and the PBMC regulators couldn't be tested.
2. **Variation mismatch.** Donor-pseudobulk modules mostly capture cell-type composition, while a
   regulon is the response to losing one regulator inside one cell type.
3. **Ribosome dominance.** The hub LVs had 41–69 ribosomal protein genes in their top 75, and 994
   of 2,685 regulons contained ≥ 20 of them.
4. **A weak null.** Gene-label permutation only shows that Z isn't random. Every method hit the
   perm-p floor, and several metrics saturated.
5. **Small, unstable method differences,** from one fit each.

The matched-cell-line alternative from the Ota release doesn't fix this either; see Key facts.
**Zhu et al. 2026 (primary human CD4+ T cells, genome-scale CRISPRi Perturb-seq)** can. Its cell
type exists in the PBMC data, and a genome-wide library should include the T-cell regulators.

**Question:** when modules are learned from CD4 T cells across many donors, do they recover the
causal regulatory programs measured by perturbing those same cells, and do methods differ in how
well they do it? It isn't guaranteed to favour CLAMP. Decide whether a result goes into the paper
**on design grounds before scoring** (Step 2), not after.

## Design principles (each one fixes a failure above)
1. **Same cell type, varying in state.** Modules come from CD4 T-cell pseudobulk per donor (OneK1K;
   Perez as replication), not from PBMC mixtures; `CD4 Naive` cells match the screen's naive cells
   and remove naive/memory composition.
2. **Controls that test the match:**
   - (a) the same CD4 T modules scored against the **K562 GW** regulons (already built in the
     Perturb-seq worktree);
   - (b) the CD4 T screen scored against modules from **another cell type** (OneK1K B or NK
     pseudobulk; check cell counts).

   The CD4 T screen must beat both. Otherwise the benchmark measures generic co-expression, and
   we stop.
3. **A structure-preserving baseline.** Methods must beat modules that need no method:
   correlation-clustering modules from the same data, and random rotations of the top-k PC
   subspace (k matched). The gene-label permutation stays only as a sanity floor.
4. **Ribosome and essential genes handled explicitly.** Report every metric with the full universe
   and with ribosomal, mitoribosomal and translation genes removed. Split regulators into DepMap
   common-essential vs the rest. **Non-essential regulators, TFs above all, are the headline**,
   since essential-gene knockdowns test core machinery that GO BP already annotates.
5. **Comparable units.** Each LV counts once in the module half, whatever its number of tails (amended
   in Step 2: nonnegative methods have one tail, so "both tails for every method" can't be matched).
   Matched k where possible; methods with a very different LV count are reported but don't decide gates.
6. **Uncertainty.** Replicate refits for every method on 80% donor subsamples with a new seed (amended in
   Step 2: seed-only refits give the deterministic methods no spread), with paired tests between
   methods. Bootstrap over regulon clusters, since regulons are correlated.
7. **Pre-registration.** Fix the primary metric, the headline settings and the go/no-go criteria
   in "Decisions" before the first score is computed.
8. **Signed regulons.** CRISPRi of an activator predicts loss of its targets, so split each regulon
   by logFC sign.

## Decisions (pre-registered 2026-11-30, before any score)
**User choices (2026-11-30):** CD4 Naive headline, all CD4 T secondary. Rest headline; Stim8hr/Stim48hr
scored and always reported, no say in go/no-go. Replicates = 80% donor subsample + new seed. Placement =
supplement whatever the rank if valid; nothing in the paper if not.

### Training data
- OneK1K h5ad, all 981 donors. (The 776-donor cohort keeps ~63% of those donors' cells; explain why in
  Step 5, not a blocker.) Mean CPM per donor; donors with ≥ 100 cells of the type: 850 naive, 980 all CD4 T (with Treg).
- `preprocess.R` unchanged; k = elbow × 2 per training set. GSS, CoGAPS and MOFA-FLEX set their own LV count.
- Replicates r = 1..5: random 80% of donors, seed 123 + r, all 10 methods, both training sets. Gene list
  and k are fixed from the full-data fit. The full fit (seed 123) is the point estimate.
- Perez: only after a go, as a replication.

### Ground truth
- Zhu Rest DESeq2 effects. Keep targets with significant on-target KD and no neighbour, distal
  off-target or single-guide flag.
- **Order:** BH recomputed per target over all genes with DE statistics → q < 0.10 → drop own gene →
  split by sign → scoring universe → top 500 by |z| → keep if ≥ 10 genes → assign target class →
  collapse at Jaccard > 0.5 (headline regulons only). 10% matches the release; 5% and the released
  `adj_p_value` are sensitivity analyses. (Recomputed BH, 10% vs 5%: LCK 194 vs 59, TBX21 38 vs 19,
  GATA3 882 vs 629; released calls at 10%: 309, 40, 888.)
- Headline = non-essential targets: not in DepMap 24Q4 CRISPRInferredCommonEssentials, and not an
  RP/MRP gene or in the translation GO terms (GO:0006412, GO:0002181, GO:0032543; from GO BP 2025).
  Subgroup = Lambert TFs within it. No hand-picked TFs.
- **Recount check (Step 4, no score):** if < 300 headline targets survive, stop. (At the released 10%
  with CEGv2 removed: 1,251 targets, 2,097 signed sets, 154 TFs.)
- Scoring universe = training-set genes with DE statistics, via a symbol → Ensembl map; symbols with
  more than one Ensembl ID are dropped. The naive universe has 9,096 of 12,694 genes by symbol and **no RP/MRP
  genes**. Modules come from all preprocessed genes but are ranked within it. N = the scoring universe for every score.

### Modules and metrics
- Each LV gives up to two modules (top 1% positive loadings of Z and of −Z; nonnegative methods have
  one). **The module half counts each LV once:** its best OR over its tails and over regulons (0 if it
  has no module of ≥ 5 genes). The regulon half takes the best over all modules. Nothing is picked by
  skewness, which is near zero for symmetric methods (109 of 130 PCA and 27 of 32 GSS LVs have
  |skew| < 0.1; old PBMC Z restricted to genes with DE statistics).
- **Primary: F-aucodds** on the headline (Holm–Šidák q ≤ 0.05 within module, log10 OR max 3).
- Secondary: response-capture harmonic mean (mean over targets and over LVs of max |r| with the z
  profile, own gene removed, `remove_pcs` 0 and 1); TF subgroup; hub-excluded regulon half; the two
  tails as separate modules; 5% FDR; released calls; all targets including essential.
- **Bootstrap:** save the modules × regulons filtered OR matrix once, with q and N fixed on the full
  set. Clusters come from Zhu Rest z profiles (average linkage on 1 − r, cut at r = 0.3; both signs of a target
  stay together; below 30 clusters use single targets). 1,000 cluster draws as column multiplicities,
  paired across methods and arms. CI = observed ± 1.96 × bootstrap SD.
- Permutation null: sanity floor only.

### Baselines and controls
- Co-expression: ward.D2 clustering on 1 − r into k clusters; loadings = correlation with the cluster eigengene.
  PC rotations: 100 random rotations of the top-k PCs, whitened and scaled; the harder one is the bar.
- **2a K562 GW:** uncollapsed signed sets, same target and sign, ≥ 10 genes in both; same genes; same N;
  both truncated to the smaller size by ascending p, ties by |logFC|; clusters from Zhu. < 100 pairs: no-go.
- **2b cell type:** naive CD4, B and NK pseudobulk from the same donors, 100 random cells each (B excludes
  Plasmablast; 384 donors), on the genes all three share, k = the smallest of the three elbow × 2
  values (≤ 95, the `preprocess.R` cap) for all. 5 draws, averaged per method before testing. Methods: CLAMPbase, CLAMPfull,
  PLIER, PCA, ICA, NMF.

### Go/no-go (headline only; applied as written)
A method is **gate-eligible** if its LV count in the full fit is within 25% of preprocessing k. In the OneK1K PBMC
fits that excludes GSS (32) and MOFA-FLEX (662); CoGAPS (106 of 130) stays. Excluded
methods are still reported. E = number eligible.

| Gate | Pass if |
|---|---|
| G0 screen reliability (Step 4, **before any fit**) | A set is testable if by-guide estimates exist for both guides; ≥ 50% of headline sets must be testable. A set passes if a guide's own BH 10% set (≥ 10 genes) has AUROC ≥ 0.65 and Wilcoxon BH q < 0.05 in the other guide's signed z, in every direction that has ≥ 10 genes; none does = fail. ≥ 50% of testable sets must pass |
| G1 matched > K562 | Mean over eligible methods of ΔF-aucodds has CI above 0, and Δ > 0 in ≥ 70% of them |
| G2 matched > B and > NK (separately) | Same CI test on the 6 control methods, Δ > 0 in ≥ 5 of 6 and in ≥ 4 of 5 draws |
| G3 beats no-method baselines | ≥ E/2 eligible methods exceed the co-expression baseline and the rotations' 97.5th percentile |
| G4 not a housekeeping effect | Spearman of eligible-method ranks (average ties) ≥ 0.8 after removing genes in > 20% of headline regulons and the translation genes, re-filtering to ≥ 10. Translation genes alone are reported, not gated (the universe already has no RP/MRP genes) |
| G5 resolvable | ≥ 1/3 of the E(E−1)/2 pairs are separated (CI excludes 0, same sign in all 5 replicates), and ≥ 1/3 of the pairs left after dropping the two methods with the most separated pairs (ties: lower mean F-aucodds) |

- G0 fails or the recount is < 300: stop before any fit. G1–G4: any failure = not valid, nothing in the paper.
- G1–G4 pass but G5 fails: valid but can't rank; log "matched beats mismatched" only.
- All pass: supplementary figure plus a short Results paragraph with the full ranking, whatever CLAMP's rank.
- A later deviation is logged with the date, the reason, and whether scores had been seen.

## Key facts

### Zhu et al. (the new ground truth; checked in Step 1)
- "Genome-scale perturb-seq in primary human CD4+ T cells maps context-specific regulators of T
  cell programs and human immune traits". Zhu, Dann, Yan, …, Ota, …, Satpathy, Pritchard, Marson.
  Preprint: bioRxiv doi 10.64898/2025.12.23.696273 (2025-12-23). Published: Cell 2026, doi
  10.1016/j.cell.2026.08.002 (per a 2026-11-30 web search).
- Genome-scale CRISPRi in **naive CD4+ T cells from 4 donors**: 12,748 genes targeted (all
  expressed genes), 22 million cells, probe-based scRNA-seq (10x Flex).
- **Version check:** the Cell paper (PMC13614707) says 12,779 library genes; the preprint says 12,748.
- **Checked 2026-11-30 (Step 1). Sources:** the Cell paper (its Data availability section was pasted
  by the user; the rest of the text was read through a summarizer), the CZI dataset page, the
  release's `data_sharing_readme.md`, the S3 listing, and remote reads of the files (throwaway
  scripts; small files fetched and remote range reads only, no bulk download).
  - **Where:** `s3://genome-scale-tcell-perturb-seq/marson2025_data/`, public, no account
    (`aws s3 cp --no-sign-request`, or plain HTTPS). CZI lists the dataset licence as MIT. Raw data:
    GSE314342 / SRP643211. Code: `emdann/GWT_perturbseq_analysis_2025` (MIT).
  - **Files:** `GWCD4i.DE_stats.h5ad` 16.8 GB (the main input), `DE_stats.by_donors.h5mu` 16.9 GB,
    `by_guide.h5mu` 29.4 GB, `pseudobulk_merged.h5ad` 44.6 GB (18,129 genes, counts, for redoing DE),
    `suppl_tables/DE_stats.suppl_table.csv` 7 MB, and 12 per-cell files of 119–173 GB (not needed).
  - **DE_stats:** 33,983 perturbation × condition rows × 10,282 genes, dense, uncompressed. Layers:
    log_fc, lfcSE, zscore, p_value, adj_p_value, baseMean. Rest, Stim8hr and Stim48hr are separate
    rows. Method: DESeq2 (pertpy), `~ log10_n_cells + donor_id + target`, donor × guide pseudobulk,
    vs NTC, per condition.
  - **Cells per target and condition:** median 526 (Stim8hr), 543 (Rest), 548 (Stim48hr).
  - **"Rest" is not unstimulated.** The naive CD4+ cells were activated and transduced, then rested
    without CD3/CD28; that differs from OneK1K's unstimulated PBMCs. (The culture timeline and
    cytokines came only from a page summary; check them before citing.)
- **Screen strength, Rest** (11,287 targets). Flags dropped: neighbour-gene knockdown, distal
  off-target, single guide. "KD" = significant on-target knockdown:
  - 6,871 targets have significant KD; 5,541 of those pass the flags.
  - Of the 5,541: 1,424 have ≥ 10 downstream genes, 1,126 ≥ 20, 827 ≥ 50, 696 ≥ 75. Median 2.
  - TFs (Lambert 2018): 508 pass; 167 have ≥ 10, 97 ≥ 50.
  - Reproducibility for targets with ≥ 10 downstream genes: guide–guide median r 0.11 over all genes
    and 0.54 over the significant genes; donor–donor 0.11 and 0.72. The significant-gene values are
    optimistic, since genes were chosen on the same data.
  - Essential genes barely enter: 183 of 684 CEGv2 genes were tested in Rest, 90 with significant KD.
    (The "core_essentials_hart" list in the authors' repo isn't one: it holds genes like ADCYAP1R1
    and shares only 140 of its 283 with CEGv2. Don't use it.) The release has 90 RP/MRP targets, 21
    with ≥ 50 downstream genes.
- **The naive-state TFs the PBMC modules would be expected to track are weak or untestable in Rest**
  (downstream genes, * = KD not significant, ! = flagged): TCF7 2, LEF1 5*, ETS1 5*, RUNX1 0*!,
  RUNX3 8, BACH2 0*, FOXP1 1*!, SATB1 6*!, TOX 0*, STAT4 0; BCL11B and PRDM1 absent. Strong in Rest: MYB
  1324, FOXO1 1327, STAT5B 1134, KLF2 986, STAT3 924, GATA3 887, BATF 376, LCK 308; ZAP70 only 82
  (the stimulated conditions are much stronger for LCK, ZAP70, STAT6).
- **Gene overlap with the training universe** (fraction of universe genes that have DE statistics /
  that are on the probe panel). All variants computed, in order:

  | universe | matched by | genes | DE | panel |
  |---|---|---|---|---|
  | saved PBMC build (the planned proxy) | symbol | 13,488 | 67.9% | 79.7% |
  | PBMC, rebuilt from the h5ad | symbol | 13,793 | 68.9% | 81.0% |
  | CD4 T (incl. Treg), donors ≥ 100 cells | symbol | 13,009 | 71.3% | 81.2% |
  | PBMC, rebuilt | Ensembl | 13,793 | 69.1% | 81.2% |
  | **CD4 T (incl. Treg), donors ≥ 100 cells** | **Ensembl** | **13,010** | **71.5%** | **81.5%** |
  | CD4 Naive, donors ≥ 100 cells | Ensembl | 12,694 | 71.9% | 81.5% |

  - Protein-coding genes only (CD4 T): DE 83.6%, panel 95.2%. The misses are mostly lncRNAs, which a
    probe panel doesn't measure, and ribosomal genes: **none of the ribosomal protein genes have DE
    statistics** (2 of 86 on the panel), so the ribosome-dominance failure can't recur in the
    regulons, though it still can in the modules.
  - The rebuilt universes use every h5ad cell. The saved PBMC build uses 625,546 cells from a
    prepared matrix with an older annotation.
- **The released `adj_p_value` can't be reproduced by plain BH** over the stored genes. For A1BG and
  TCF7 the implied number of tests is ~12,370, above the 10,282 stored, and DESeq2's independent
  filtering drops 0 to 6,667 genes per row (ten Rest rows checked). Against plain BH over the stored
  p-values at FDR 10%: Jaccard 0.94–1.00 for 8 of the 10 perturbations, but **0.42 for LCK and 0.59
  for TBX21**, where filtering was heavy. The regulon calls therefore depend on this choice, which
  Decisions fixes. DE counts recomputed from the released
  adj_p match the summary table (10 of 10). Match genes by Ensembl ID, not symbol.
- **By-guide file layout** (`GWCD4i.DE_stats.by_guide.h5mu`, range reads 2026-11-30; re-checked by hand, except the last sub-bullet):
  - `/mod/guide_1` (33,488 rows) and `/mod/guide_2` (26,078), same 10,282 Ensembl genes in the same order as DE_stats.
    Layers are contiguous, uncompressed float64: row i starts at `offset + 82256 i`. Offsets: guide_1 zscore 13791760736,
    p_value 11037171808; guide_2 zscore 27279350862, p_value 25134278894. Valid only for ETag
    `2e6705636ebaa276c7bc7c5a148ad096-3508`, so send it as `If-Match` (checked: a mismatch gives 412).
  - Rest rows: 11,287 in DE_stats, 11,110 in guide_1, 8,323 in guide_2 (all of them in guide_1), so **8,323 have both**.
    They are interleaved (about 8,300 runs per layer: one GET each, 685 MB per layer per guide for all 8,323).
  - **The six obs columns checked are pooled copies of DE_stats** (n_cells_target, ontarget_significant, n_downstream,
    ontarget_effect_size, n_guides, single_guide_estimate: 0 differences in 33,374 and 26,040 matched rows). They say
    nothing about a guide. 114 guide_1 and 38 guide_2 rows have no labels and are absent from DE_stats.
  - **A target has estimates for both guides if its key is in `guide_2`.** `n_guides` isn't the test: 2,125 Rest targets have n_guides = 2 but not both by-guide estimates, and
    493 flagged `single_guide_estimate` have both.
  - From the layout agent, not re-checked: there is no guide ID column, and stored `guide_correlation_all` isn't the
    Pearson r of the by-guide z-scores (closer to that of log_fc).
- **Extra resources in the paper:** 111 regulator clusters with downstream genes (`suppl_tables`), and
  arrayed knockout RNA-seq in CD4 T cells (Freimer GSE171737; Weinstock), independent of the screen.
  The paper uses OneK1K for its aging signature; don't use that as ground truth.

### Why not the Ota matched cell-line screens (profiled 2026-11-30)
Script: `/tmp/claude-1000/-home-miltondp-projects-clamp-clamp-analyses-perturbseq/15a4e251-482f-40e8-bc5e-108f7a4f46f0/scratchpad/feas/screens.py`
(scratchpad; it may be gone). The Ota release
(`/home/miltondp/projects/pivlab/other/lv-qtl-exploration/data/ota2025/extracted/data/Perturbseq/geneLevel/`)
has K562 GW (logFC + P) and four logFC-only essential screens:

| | Jurkat | HepG2 | RPE1 | K562 essential |
|---|---|---|---|---|
| Perturbations | 2,393 | 2,393 (same library) | 2,393 | 2,057 |
| Genes measured | 8,875 | 9,619 | 8,740 | 8,550 |
| Median own-gene log2FC | −0.31 | −0.36 | −0.27 | −0.36 |
| Shared-response PC1 (PC1–2) variance | 11.6% (18.6%) | 19.1% (26.3%) | 31.0% (37.2%) | 13.4% (23.2%) |
| RP genes in PC1's top 100 | 66 | 2 | 3 | 57 |

- **No lineage regulators:**
  - HepG2 perturbs 1 of 25 liver TFs (ATF4 only; no HNF4A, FOXA1/2, HNF1A, CEBPA).
  - Jurkat perturbs 4 of 34 T-cell regulators (MYB, LMO2, STAT5A, STAT5B; no GATA3, TCF7, BCL11B,
    RUNX1/3, ETS1, NOTCH1, LCK, ZAP70).
  - The library is core machinery, which is also GO BP's best-annotated part, so circularity
    returns.
- Responses are partly line-specific. Same-knockdown median r: Jurkat vs HepG2 0.28, against a
  same-line ceiling of 0.60 (K562 essential vs K562 GW). With 2 shared PCs removed: 0.14 vs 0.42.
- The gold standard is noisy: even the same line gives r ≈ 0.6.
- The TRADE paper (PMC11244993) reports that a typical essential-gene knockdown changes > 500 genes,
  against about 45 for a typical gene.
- Verdict: these screens could show "matched beats mismatched", but can't compare methods. Not used.

### Training data
- **OneK1K, old PBMC cohort (not the training set; see Decisions):** 776 donors (≥ 400 cells each, median 804). CD4 T cells per donor: median 384, 10th
  percentile 214; 768 donors have ≥ 100. Other cell types: B cells median 70 (552 donors ≥ 50), NK
  median 99 (656 ≥ 50), CD8 T median 139. Computed from
  `references/pseudobulk/PBMC_1k1k/cohort.csv` (nCells) × `truthFrac_v0.csv`.
  - The truth map merges the l2 labels (`CD4 Naive`, `CD4 TCM`, `CD4 TEM`, `CD4 CTL`,
    `CD4 Proliferating`, `Treg`) into `CD4_T` (`workflow/config/pseudobulk.yaml`). A naive-only build needs
    the raw l2 label (`predicted.celltype.l2`).
- **Perez 2022:** 209 donors (lupus cohort plus controls; CD4 T counts unchecked).
- The PBMC build used the `prepared` matrix (no cell-level data), so a cell-type build must use the
  h5ad (`kind: h5ad`). It has 1,248,980 cells; the cohort keeps ~625k of them (why: Step 5).
- `build_cohort_manifest.py` and `build_pseudobulk.py` already filter cells by an obs column (`exclude:`) and donors
  by `min_cells:`, so no new cell-type filter is needed. Only per-donor cell sampling (control 2b) is new.
  `build_pseudobulk.py` averages per-cell CPM per donor, writes symbols only and averages duplicates; the
  h5ad `var` holds the Ensembl IDs (`_index`).
- **Never add a build to `pseudobulk.yaml`:** its `datasets:` become `DATASETS`, so they enter every pseudobulk aggregate,
  and the file is an input of several rules (mtime reruns). Both scripts take `--config`.
- Fit cost (the abandoned worktree's recorded OneK1K times: 776 donors, k = 130): CoGAPS 66–69 min,
  MOFA-FLEX 62–81, PLIER 24–39, flashier about 23, CLAMP 6–15, NMF about 2, the rest seconds; about 3.4 h
  serial per 10-method set (2 × 48 GB fits fit the local profile's 96 GB).

### Migrated code (from `perturbseq-benchmark` in Step 3; 44 tests in `scripts/perturbseq/tests/`)
- `scripts/perturbseq/build_regulons.py`: per-column BH, own-gene drop, size filter, Jaccard
  collapse, and a universe from a preprocessing gene list.
- `ora_null.py`: a vectorized clusterProfiler-equivalent ORA plus a permutation null; it matches
  `run_ora.R` to rtol 1e-6.
- `response_capture.py`: max |r| per perturbation, own gene excluded; `--remove-pcs` residualization.
- `module_scores.py`: aucodds/F-aucodds, validated against the Saelens 2018 code (12 decimals),
  with fast cached hypergeometric tables.
- `signed_z.py`, `scripts/inputs/perturbseq_inputs.py` and `workflow/config/perturbseq_inputs.json`
  (the download and sha256 manifest pattern).
- Snags already solved there:
  - `projections.smk` constrains `{model}` globally.
  - `run_ora.R` writes a truncated gzip when there are no hits; read `summary.csv`'s
    `result_rows` instead.
- K562 GW regulons for control 2a: `output/03_model_biology/00_pseudobulk/07_perturbseq/regulons/main/`
  in that worktree. **Rebuild them on the CD4 T universe**, since the universe comes from each
  training set's preprocessing gene list.
- The Saelens paper and code are in `lib/module-evaluation/` (untracked; copied).

## Steps (one per session)

- [x] **Step 0: worktree.** Result: see Log.
- [x] **Step 1: Zhu data-release check.** The go criterion was gene-level effects with p-values for Rest, and
  measured genes covering ≳ 70% of the OneK1K CD4 T universe. Result: go, with caveats (Log).
- [x] **Step 2: pre-registration.** Result: "Decisions".
- [x] **Step 3: migrate the code, then the screen inputs.** Result: Log. Target `perturbseq_cd4t_inputs`
  (`workflow/rules/perturbseq_cd4t.smk`), run with
  `--config perturbseq_source_root=/home/miltondp/projects/pivlab/other/lv-qtl-exploration/data/ota2025/extracted`.
- [ ] **Step 4: gene universes, regulons and screen gates (no fits).** Rules and thresholds are in Decisions.
  - Training builds first, because the scoring universe is their preprocessing gene list: CD4 Naive and all CD4 T, as
    entries of a separate YAML (`workflow/config/perturbseq_cd4t_builds.yaml`, passed with `--config`; `exclude` every
    other l2 label, `min_cells: 100`). Run `build_cohort_manifest.py`, `build_pseudobulk.py` and `preprocess.R`.
    Expected donors: 850 and 980. Don't reuse Step 1's gene lists: they come from the 776-donor cohort.
  - Copy `perturbseq_regulons` from `perturbseq-benchmark:workflow/rules/perturbseq.smk`, with the translation GO IDs
    from `perturbseq_cd4t.yaml` looked up in `rules.pathway_prior.output` (names end in "(GO:…)"; not `go_bp.Hs.symbols.gmt`, another GO build).
  - Join Zhu rows by index key, never by position. The own gene and the target class come from `target_contrast`, not
    from the key: 51 rows differ (`AKAP2_Rest` is ENSG00000157654). 4 targets have a symbol instead of an Ensembl ID.
  - Symbol → Ensembl map: write an `ensembl<TAB>symbol` TSV from the h5ad `var` without the symbols that have more than one
    Ensembl ID, and pass it to `build_regulons.py --id-map` (Zhu and K562 alike).
  - Change `build_regulons.py` (the Decisions order, sign split, truncation, target class), with unit tests. Extract the
    filtered DE_stats rows once (one rule); later rules read that file, not the 16.8 GB one.
  - Build the Zhu regulons, then in this order, cheapest first: the recount check; the K562 GW regulons on the same
    universe and the pair count for control 2a (the review's 620 is unverified); **G0**, range-reading only the
    by-guide Rest rows it needs (layout, availability test and ETag in Key facts). The first
    failure stops the plan, so a failed count never reaches G0's reads and nothing reaches a fit.
  - Reuse `obs_values`, `read_h5_string` and `h5_gene_names` (`scripts/pseudobulk/common.py`) for the h5ad strings.
    `pseudobulk_inputs.RemoteZipFile` is the model for the range reads, but it reads 4 MiB ahead, so not as is.
  - Review regulon sizes, TF coverage (GATA3, TCF7, LEF1, BCL11B, RUNX1/3, ETS1, …) and ribosome
    content with the user.
- [ ] **Step 5: fits** (only if the recount, the pair count and G0 all passed).
  - Find out why the 776-donor cohort keeps ~63% of those donors' cells (not a blocker).
  - Control 2b builds: the same YAML with a per-donor cell-sampling key (100 cells, seed) added to `build_pseudobulk.py`;
    it is the only new builder code.
  - One new script derives a preprocessing folder from a full fit's `cpm_filt.csv` (donor list or gene list + k): row
    stats and z-scores are recomputed, genes and k are not re-chosen. Replicates and 2b both use it, so
    `signed_z.check_genes` stays strict. Check how `preprocessCLAMP` treats an already-filtered matrix first.
  - A `runs` table in the config (build, donors, genes, k, seed, methods) covers the full fits, replicates and 2b draws;
    the fit rules are reused with `use rule … with:` and `ps_override()` (copy it from the same
    file). Add `threads:` and `benchmark:` to the new rules.
  - Dry-run first. Estimates: 12 sets ≈ 41 h serial (~21 h two at a time), plus about 4–5 h for the 2b fits.
    Launch the naive full fits and the 2b fits first, then the rest; every pre-registered fit still runs.
- [ ] **Step 6: scoring code** (independent of the fits, so it may be written while Step 5 runs).
  - Copy `perturbseq_signed_z` and its helpers (`ps_genes_file`, `ps_regulon_file`, `PS_WC`), then the module and response
    rules, from the same file. Not its `seed<s>`/`k<k>` variants nor the `run_ora.R` and `ora_null` rules. Drop what only
    those used: `--b`, `--out-neg` and `--out-manifest` of `signed_z.py`, and the `zscore` module definition. Help texts
    that say `perturbseq.yaml` mean `perturbseq_cd4t.yaml`.
  - `Ora` in `ora_null.py`: a `background="annotated"|"all"` argument (default `annotated`, so its `run_ora.R` validation
    still holds). Every score here uses `all`, which fixes N at its source instead of in each caller.
  - `module_scores.py`: per-LV module half and saved OR matrix. No weighted scorer: reduce the saved ORs to LVs × regulons
    once and call the existing `scores()` with the drawn clusters' columns repeated (the paired cluster draw
    is as in `scripts/archs4/drug_diseases/prepare_method_comparison.py`).
  - `response_capture.py`: the harmonic mean is `harmonic()` of the row and column means of max |`Response.r()`|.
  - Add: the co-expression and PC-rotation baselines. They write `Z.csv`/`B.csv` like a fit, so the same rules score them.
    Each change gets unit tests.
- [ ] **Step 7: score** everything in Decisions (main design, replicates, baselines, controls 2a/2b, secondary
  and sensitivity settings) into one summary table.
- [ ] **Step 8: go/no-go review.**
  - Apply the gates in Decisions as written.
  - Optionally rerun the two reviewer agents (functional genomics; methods/statistics) on the
    results, and **check any quantitative claim they make before relying on it** (that's how the
    ribosome problem was found).
  - Log the decision.
- [ ] **Step 9 (only if go): Perez replication and report**, with the placement in Decisions.

## Log
- 2026-11-28: first version written (Ota cell lines matched to tissues). Nothing run.
- 2026-11-30: rewritten around Zhu et al. CD4+ T-cell Perturb-seq, after profiling the Ota essential
  screens (Key facts) showed they lack lineage regulators. Nothing run.
- 2026-11-30: **Step 0 done.**
  - `git fetch origin`. `fig2-seed-variability` has only its plan so far (no variant machinery), so
    this branch, `perturbseq-cd4t`, comes from `origin/main` (5c8ead6). Worktree
    `../clamp-analyses-perturbseq-cd4t`; `origin` is `miltondp/clamp-analyses`.
  - Copied in, untracked: `CLAUDE.md` (from the main checkout) and `lib/module-evaluation/` (from
    the Perturb-seq worktree).
  - This plan was committed as `PLAN.md` and pushed to `origin/perturbseq-cd4t`.
  - Next: Step 1 (the Zhu data-release check).
- 2026-11-30: **Step 1 done. Decision (user): go, with caveats.** The facts are in Key facts.
  - Criteria as written: gene-level effects and p-values exist for Rest (pass); DE statistics cover
    71.5% of the CD4 T universe, panel 81.5% (a narrow pass against ≳ 70%). The planned proxy, the
    saved PBMC universe matched by symbol, gave 67.9%, a fail. The switch to the CD4 T h5ad build was
    made **after** that number was seen, because the criterion names the CD4 T universe. That the
    saved PBMC build uses an older annotation was found only afterwards, while checking why the
    rebuild didn't match it; matching by Ensembl ID was also chosen then.
  - Caveats Step 2 must settle before any score is computed:
    - the screen condition, given that Rest is activated-then-rested (and Stim is a worse match);
    - the TF headline, given that naive-state TFs have almost no downstream genes in Rest; pick the
      regulator set by effect-size rules fixed in advance, not by which TFs look good;
    - the regulon size floor and FDR rule (BH recomputed vs the released calls), flags dropped;
    - the module universe: score only on genes with DE statistics, and protein-coding only?;
    - whether screen reproducibility leaves room for method differences. Guide–guide r is 0.11 over all
      genes (Rest, ≥ 10 downstream genes), but most genes are null there, so that understates
      regulon-level agreement, while the 0.54 over significant genes overstates it. Estimate a proper
      ceiling from `by_guide`/`by_donors` before relying on either.
  - Nothing was downloaded in bulk; the 16.8 GB DE file waits for Step 3.
  - Next: Step 2 (pre-registration, with the user).
- 2026-11-30: **Step 2 done: pre-registration written ("Decisions").** No module has been scored against
  the Zhu screen.
  - **The user chose** the training set (naive headline, all CD4 T secondary), the condition (Rest headline,
    Stim secondary), the replicates (80% donor subsample + seed; changes principle 6) and the placement
    (supplement whatever the rank), then approved the whole section.
  - **I chose** the rest, approved as written: the gate thresholds (G0–G5), the regulon order, BH
    recomputed at 10%, the module definition, the baselines and the controls. The thresholds are
    judgement calls, not derived from data.
  - **Looked at before fixing them** (no module scored):
    - screen: the summary table's counts, guide/donor correlations and the ten cached DE rows;
    - training data: OneK1K cells per donor and cell type;
    - loadings: the skewness and LV counts of the old PBMC Z matrices.
  - **An independent reviewer agent** read the draft and the code. Checked by hand and adopted: the per-LV
    module half (skewness is near zero for PCA and GSS), fixed N and the saved OR matrix,
    gate eligibility by LV count (GSS 32 and MOFA-FLEX 662 LVs against k = 130), the regulon order, the
    G4 rewrite (no RP/MRP gene is in the scoring universe, so plain ribosome removal is nearly a no-op),
    and 10% rather than 5% FDR (LCK 194 vs 59 genes).
    Not checked by hand: its K562 pair count, the `by_guide` field names and the k cap effect in 2b.
    While inspecting the abandoned K562 outputs it printed two rows of the old CLAMPfull scores; they
    don't involve Zhu. It wanted missing by-guide estimates (338 of 1,251 targets) to count as G0
    failures; I used a testable-fraction rule instead, since missing coverage isn't failed replication.
  - Next: Step 3 (screen inputs: manifest, fetch script, gene lists; dry-run first).
- 2026-11-30: **Step 3 done.** No regulon, score or gate was computed.
  - Code migrated (16 files, identical to the branch; `celltype_score.R` has no planned use and could be dropped);
    44 Perturb-seq and 41 repo tests pass.
  - New: `workflow/config/perturbseq_cd4t.yaml`, `perturbseq_cd4t_inputs.json`, `workflow/rules/perturbseq_cd4t.smk`, and two
    lines in the Snakefile. No other rule references them. Dry-runs
    before and after gave the same job counts (7 targets) or the same error (5 that already failed, including `all`:
    HeartMap is a manual download, so the dry-run can't cover `all` itself).
  - Inputs: Zhu `DE_stats.h5ad` (16.8 GB, size and S3 multipart ETag match, sha256 recorded; the approved CRC64 check was replaced
    by the ETag, which needs only the standard library) and its summary table (same 33,983 keys, and the five columns
    checked, KD and flags among them, agree row by row), DepMap 24Q4 common essentials (1,523 genes, CC BY 4.0), **Lambert TFs v1.01
    (added because no step listed it; 1,639 TFs, identical to Step 1's copy)** and the GO BP 2025 GMT.
  - S3 object versions aren't public (403), so the Zhu files are pinned by sha256 and size. humantfs publishes no checksum, so
    Lambert is pinned by the sha256 computed here. `reference_inputs.py --check` passes on all four files.
  - `reference_inputs.py` can't resume, so the big file was fetched with `curl -C -` and verified by hand. The rule's
    output is write-protected and has no retries, so a forced rerun fails instead of deleting it.
  - The OneK1K h5ad (into `../clamp-analyses-perturbseq`) and the Ota files (into `lv-qtl-exploration`) are symlinks outside this
    worktree, and break if those folders go.
  - **Seen before G0 (no threshold changed):** guide availability over all Rest targets (8,323 of 11,287, and 5,200 of
    those with pooled on-target significance, the latter not re-checked), never over the headline sets. The layout agent
    also compared, unasked, guide–guide and pooled–guide z-score correlations on 25 distinct Rest targets, and
    z = log_fc/lfcSE on 4 guide_1 rows; that is near what G0 tests. No AUROC, replication rate or headline testable
    fraction was computed.
  - Deferred (user): the regulon rule to Step 4, `ps_override()` to Step 5, the module and response rules to Step 6,
    where they can be dry-run.
  - Next: Step 4 (builds, regulons, screen gates).
- 2026-11-30: **Pilot approved (user), logged before any module was scored against Zhu.** Why: the answer to "is this
  data useful" came only at Step 8. It comes before Step 4; Steps 4–9 wait for its verdict.
  - What: naive CD4 build (850 donors expected), G0, then 8 models fitted once (CLAMPbase, CLAMPfull, PLIER, PCA, ICA, NMF, flashier,
    GSS; seed 123) and scored on **all** Rest headline regulons with the Decisions rules, next to the existing PBMC fits and
    their seed refits. Throwaway script `output/pilot_cd4t/pilot.py`; no rules. Controls: co-expression baseline, 100 PC
    rotations, K562 pairs, permutation floor, Stim8hr ceiling (k PCs of its z profiles; context only). No B/NK control, no replicates.
  - Verdict, independent of CLAMP's rank: (1) G0 as written, fail = stop; (2) ≥ half of eligible models above the
    co-expression baseline and the rotations' 97.5th percentile; (3) mean Zhu − K562 over eligible models has CI above 0
    (< 100 pairs = no-go); (4) ≥ 1/3 of pairs separated by the cluster bootstrap (CI excludes 0; no replicates here), also after
    dropping the two models with the most separated pairs. All yes = build the full version. 1–3 yes, 4 no = valid but
    can't rank. 1–3 clearly no (CI below 0, or no eligible model above baselines) = stop. Anything else = unclear.
  - If it succeeds: CoGAPS and MOFA-FLEX on the same build next; they don't change the verdict.
  - A half split of the targets was considered and dropped (user): the rules are fixed and both halves would score the same fits.
    **Consequence:** this is the first look at the Rest headline scores; any later rule change is post hoc and is
    reported next to the original.
  - Counts seen while planning, no module scored (Step 1's naive gene list): 5,541 targets pass KD and flags; 1,782 signed
    headline sets from 1,088 targets (1,778 from 1,086 after collapse); 618 z-profile clusters, the largest 150 and 91; 504 K562 pairs (310 targets).
  - Readings of Decisions fixed before any score: (a) G0 runs on the collapsed headline sets in the naive scoring universe; for each set
    and each ordered guide pair a→b, guide a's BH 10% genes (over all DE genes, own gene dropped, right sign, in the universe) are tested
    in b's signed z against the rest of the universe; Wilcoxon p is BH-adjusted over all such tests. (b) RP/MRP genes are matched by exact
    name patterns, since a prefix match also catches kinases such as RPS6KA1. (The planning counts used the prefix.) (c) K562 regulons use
    the same q < 10%. (d) Bootstrap clusters come from the naive universe's collapsed targets, with the own gene zeroed.
    (e) The co-expression and rotation baselines are computed on all preprocessed genes, then ranked within the universe.
- 2026-11-30: **Pilot, Stage A: G0 FAILS. Stopped as pre-registered: no fits, no module scored against Zhu.**
  - Naive CD4 build: 850 donors (as pre-registered), k = 102, 12,700 genes. Headline: 1,779 sets from 1,088 targets
    after collapse (1,090 targets before), 614 clusters, universe 9,117; the < 300 recount gate passes. (The K562 pair count was not computed
    on this build.)
  - **G0:** 1,315 of 1,779 sets testable (73.9%; gate ≥ 50%, pass). Of the testable, **360 pass (27.4%; gate ≥ 50%, fail)**: 632 fail because
    neither guide has ≥ 10 genes of its own at 10% FDR, 323 have a direction tested that fails (AUROC < 0.65 or Wilcoxon q ≥ 0.05).
  - **Checks that it isn't a bug** (post hoc, not the gate): each guide's z correlates 0.75 with the pooled z of its own target and 0.02 with
    another target's; the targeted gene has median z −7 in both guides; mismatched pairs give AUROC 0.51 (11.5% ≥ 0.65).
  - **Why, as far as this shows:** a guide alone has median 6 DE genes in the universe against 67 in the pooled estimate, so most sets have nothing
    to test. Sets that do get tested split by strength: of the testable sets with at least one direction tested (683), 53% pass, and 84% of those with 200–500 genes
    (18% of 10–20). Guide–guide r over all genes is 0.15 (median). This can't tell "the regulons are wrong" from "half the data is too thin".
  - **Post hoc, descriptive only:** the 360 passing sets come from 242 targets (37 TFs) in 132 clusters (largest 33, 27, 9) and have median size 238; 0 genes are in > 20% of them.
    By set size (all headline sets): 49 of 918 with < 50 genes pass, 107 of 514 with 50–199, 204 of 347 with 200–500. Only strong responses replicate. 242 is below the
    300-target recount floor, so a design on these would need a new, logged pre-registration.
  - Steps 4–9 wait for the user's decision. Uncommitted: PLAN.md only; the pilot script and G0 cache are in `output/pilot_cd4t/` (gitignored).
- 2026-11-30: **Correction after the G0 failure (user asked whether the data or the paper is wrong). Neither is; G0 was badly calibrated.**
  Scripts `output/pilot_cd4t/g0_calib.py`, `g0_guides.py`; still no module scored. Everything here is post hoc.
  - Right data: sha256 and ETags match; pooled z vs (z1+z2)/√2 has median r 0.963; my DE counts vs the authors' n_downstream, r 0.979;
    my per-target guide r vs their stored one, r 0.849 (medians 0.149 on z, 0.11 theirs). They themselves report r ≈ 0.11 over all genes.
  - Real biology: different target genes with known shared function have correlated pooled responses: Mediator (6 genes) 0.41, SAGA (7) 0.47, AHR/ARNT/AIP 0.46,
    FOXO1/KLF2 0.34, against a random-pair 95th percentile of 0.26. Not all: LCK–ZAP70 0.16, STAG2–NIPBL 0.21, NFKB1/NFKB2/CHUK −0.05 (2–3 genes each).
  - **G0 was near-unpassable:** if both guides had exactly the same true effects (pooled z where pooled q < 10%), the simulated pass rate is 57% (49% winner-shrunk)
    against the 50% gate; with broad weak effects, 9%. I fixed the gate without this check. The 632 "nothing to test" failures are mostly
    lack of power.
  - **But the gap is real:** observed 27% vs 49–57%. Where a direction was testable, 53% of sets pass against about 99% simulated. A weak
    second guide explains only part: with both guides' target gene at z < −3, 63% of directions pass. So some regulons mix guide-specific or off-target responses.
  - What stands: the guide-agreement failure is recorded as it happened. What was wrong: reading it as "the key is too noisy", and stopping on it
    without knowing the gate could be passed. **No decision yet:** whether the pilot goes on, with G0 as a descriptor, is the user's call.
- 2026-11-30: **Pilot amendment (user approved), logged before any module was scored.** Post hoc: it follows the G0 failure and must be labelled so in any report.
  1. G0 becomes a descriptor: reported as failed and as miscalibrated, not a stop. The verdict rests on questions 2–4 of the pilot
     (beats no-method modules; beats K562; separates methods), with the thresholds unchanged.
  2. Two regulon sets are scored: all collapsed headline sets (main) and the sets that pass G0 (secondary: `replicated`, 360 in the naive universe).
     The verdict uses the main set; the secondary set is reported next to it.
  3. The Stim8hr ceiling is used to interpret: a low ceiling means the key can't rank methods; a high ceiling with methods near the no-method bars means the methods
     or the cell mismatch are the limit. It isn't a gate.
  The verdict code (`pilot.py verdict`) is written before the first score.
- 2026-11-30: **Pilot result: STOP (pre-written rules; `output/pilot_cd4t/verdict_naive.json`, `summary.csv`).** First scores seen; G0 is a descriptor here.
  Naive CD4, 850 donors, k = 102, 1,779 regulons, 614 clusters, 8 models fitted once (CLAMP 10 min; flashier and PLIER about 25 min).
  - **Q2 fails: 0 of 7 eligible models beat the no-method modules.** F-aucodds (95% CI): co-expression **0.160** (0.146–0.175); CLAMPbase 0.092, ICA 0.085, CLAMPfull 0.084, PLIER 0.081,
    flashier 0.076, PCA 0.056, NMF 0.056; GSS 0.037 (not eligible, 26 LVs). Scaled PC rotations: mean 0.084, 97.5th 0.094, so no model beats even those. Ceiling (Stim8hr PCs) 0.325, permutation floor 0.002.
  - **Q3 fails clearly: the K562 key fits better than the CD4 key.** 506 pairs; mean Zhu − K562 = −0.029 (CI −0.036 to −0.021); negative for 7 of 7.
  - Q4 passes (15/21 pairs separated; 5/10 after dropping NMF and PCA), but that only says the models differ, not that they're right.
  - Secondary set (360 replicated): same pattern (co-expression 0.259; models at most 0.121).
  - PBMC fits (wrong cells, context): co-expression 0.221, models at most 0.164; every model scores **higher** than on naive CD4
    (k = 130 vs 102 and slightly different universes, so this isn't a controlled comparison; the plan's same-genes, same-regulons PBMC vs naive comparison was not run).
  - Post hoc, not part of the verdict: without the two largest z-profile clusters, co-expression 0.153 vs at most 0.080 for CLAMPfull, ICA, PLIER and PCA (the
    others weren't checked). It hits regulons with every LV (100%) against 25–37% of the LVs of PLIER, CLAMPfull and ICA.
  - Reading (interpretation): modules from resting blood match the K562 screen better than the T-cell one, and the matched cell type brings no advantage, so this design mostly measures generic co-expression.
  - Not tested: B/NK control, replicates, CoGAPS and MOFA-FLEX (the Stage C condition isn't met), all CD4 T, Stim, Perez.
