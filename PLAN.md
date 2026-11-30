# PLAN 2: primary CD4+ T-cell Perturb-seq as ground truth for CD4 T-cell modules

> **How to resume:** open this file and find the first unchecked step. Do only that step in a
> session. When it's done, tick its box, record the outcome under "Log", and stop. Every step
> starts with a dry-run or a review: never launch heavy jobs without confirming the job list first.
>
> **Where this lives:** worktree `/home/miltondp/projects/clamp/clamp-analyses-perturbseq-cd4t`,
> branch `perturbseq-cd4t` (from `origin/main`). It was written 2026-11-30 in the abandoned
> Perturb-seq worktree (`../clamp-analyses-perturbseq`, branch `perturbseq-benchmark`), which still
> holds the code and outputs to reuse. Read that worktree's `PLAN.md` first, especially the last
> Log entries (the external review and "Project stopped"): this plan exists because of them.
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
   Perez as replication), not from PBMC mixtures. Consider restricting to the `CD4 Naive` l2 label,
   to match the screen's naive cells and to remove naive/memory composition (decide in Step 2).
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
5. **Comparable units.** The same number of tails per method (both tails for every method, or top
   |loading|), matched k where possible, and per-LV normalization when k differs.
6. **Uncertainty.** Seed refits for every method (the variant machinery from the Fig. 2a worktree,
   `../clamp-analyses-fig2-seeds`), with paired tests between methods. Bootstrap over regulon
   clusters, since regulons are correlated.
7. **Pre-registration.** Fix the primary metric, the headline settings and the go/no-go criteria
   in "Decisions" before the first score is computed.
8. **Signed regulons.** CRISPRi of an activator predicts loss of its targets, so split each regulon
   by logFC sign.

## Key facts

### Zhu et al. (the new ground truth; details to verify in Step 1)
- "Genome-scale perturb-seq in primary human CD4+ T cells maps context-specific regulators of T
  cell programs and human immune traits". Zhu, Dann, Yan, …, Ota, …, Satpathy, Pritchard, Marson.
  Preprint: bioRxiv doi 10.64898/2025.12.23.696273 (2025-12-23). Published: Cell 2026, doi
  10.1016/j.cell.2026.08.002 (per a 2026-11-30 web search).
- Genome-scale CRISPRi in **naive CD4+ T cells from 4 donors**: 12,748 genes targeted (all
  expressed genes), 22 million cells, probe-based scRNA-seq (10x Flex).
- "Context-specific" probably means more than one condition (e.g. resting vs stimulated); check.
  OneK1K PBMCs are unstimulated, so the resting/unstimulated condition is the primary match.
- **Unknown, Step 1 must answer:**
  - where the data are deposited and under what licence;
  - whether gene-level logFC **and p-values** per perturbation and condition are released, or only
    per-cell counts (which would be very large);
  - cells per perturbation;
  - which genes the probe panel measures, and how many overlap the OneK1K Z genes;
  - knockdown efficacy;
  - whether the paper defines its own gene programs, which could serve as an extra reference.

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
- Verdict: these screens could show "matched beats mismatched", but can't compare methods. They're
  used only as the fallback pilot (see below).

### Training data
- **OneK1K:** 776 donors (≥ 400 cells each, median 804). CD4 T cells per donor: median 384, 10th
  percentile 214; 768 donors have ≥ 100. Other cell types: B cells median 70 (552 donors ≥ 50), NK
  median 99 (656 ≥ 50), CD8 T median 139. Computed from
  `references/pseudobulk/PBMC_1k1k/cohort.csv` (nCells) × `truthFrac_v0.csv`.
  - The truth map merges the l2 labels (`CD4 Naive`, `CD4 TCM`, `CD4 TEM`, `CD4 CTL`,
    `CD4 Proliferating`) into `CD4_T` (`workflow/config/pseudobulk.yaml`). A naive-only build needs
    the raw l2 label (`predicted.celltype.l2`).
- **Perez 2022:** 209 donors (lupus cohort plus controls; CD4 T counts unchecked).
- `scripts/pseudobulk/build_pseudobulk.py` averages per-cell CPM per donor. It needs a cell-type
  filter (a config key per build) for a per-cell-type pseudobulk. Then reuse `preprocess.R` (k =
  elbow × 2) and the 10 fit rules.
- Fit cost: about as for OneK1K (one set of 10 methods ≈ 5 h of serial wall time, dominated by
  CoGAPS, MOFA-FLEX and PLIER; see `references/runtime/pseudobulk/runtime_long.csv`).

### Reusable code on branch `perturbseq-benchmark` (31 commits ahead of `origin/main`)
All of it was tested there (45 tests in `scripts/perturbseq/tests/`):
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
- The Saelens paper and code are in `lib/module-evaluation/` (untracked; copy it).

## Steps (one per session)

- [x] **Step 0: worktree.**
  - `git fetch origin`. Branch from `origin/main`
    (`git worktree add ../clamp-analyses-perturbseq-cd4t -b perturbseq-cd4t origin/main`). If the
    Fig. 2a branch (`fig2-seed-variability`) has merged or has the variant machinery by then,
    branch from it instead.
  - Copy `CLAUDE.md` from the main checkout and `lib/module-evaluation/` from the Perturb-seq
    worktree. Move this file in as `PLAN.md`.
  - Check that `origin` is `miltondp/clamp-analyses`. Add a memory for the new worktree.
- [ ] **Step 1: Zhu data-release check (go/no-go for the whole plan; no analysis).**
  - Read the Cell paper and preprint (Methods, Data availability) and find the deposits (GEO,
    Zenodo, CELLxGENE, figshare, a lab site).
  - Record everything under "Unknown" above, plus file sizes and formats.
  - Decide with the user:
    - **Go** if gene-level effects with p-values (or per-cell data we can realistically run
      limma-trend on) exist for the resting condition, and the measured genes overlap the OneK1K
      CD4 T universe well (≳ 70%).
    - Otherwise switch to the fallback pilot.
- [ ] **Step 2: pre-registration (with the user; no code).** Write a "Decisions" section with:
  - the training set (all CD4 T vs CD4 Naive only; OneK1K primary, Perez replication);
  - the screen condition(s);
  - the primary metric (proposed: F-aucodds on signed, non-essential regulons; the response-capture
    harmonic mean as secondary);
  - the module definition (both tails for every method);
  - the baselines and controls 2a/2b;
  - the go/no-go criteria, e.g. all of:
    - the CD4 T screen beats K562 GW on the same modules, and beats B/NK modules;
    - methods beat the co-expression baseline;
    - the ranking survives ribosome removal;
    - method gaps exceed the seed SD;
  - where a positive or a negative result would go in the paper.
- [ ] **Step 3: screen inputs.**
  - A new manifest (`workflow/config/perturbseq_cd4t_inputs.json`, with sha256) and a fetch script
    following `perturbseq_inputs.py`.
  - A DepMap common-essential gene list as a manifest entry (check its licence).
  - Rule plus dry-run.
- [ ] **Step 4: regulons.**
  - `build_regulons.py` on the Zhu effects: BH per perturbation if raw p-values are given, own gene
    dropped, signed sets, the essential/non-essential split.
  - If only per-cell data exist: limma-trend per perturbation with Ota-style covariates, checked
    against any released logFC.
  - Review regulon sizes, TF coverage (GATA3, TCF7, LEF1, BCL11B, RUNX1/3, ETS1, …) and ribosome
    content with the user.
- [ ] **Step 5: training data and fits.**
  - Add a cell-type filter to `build_pseudobulk.py` and build the CD4 T pseudobulk (and the B/NK
    control) for OneK1K, plus Perez if Step 2 chose it.
  - `preprocess.R`, then 10 methods × seeds via the variant machinery. Dry-run first; estimate cost
    from `runtime_long.csv`.
- [ ] **Step 6: scoring code.**
  - Migrate the scripts above.
  - Add: signed and non-essential regulon sets; the ribosome-removed universe; the co-expression
    baseline and PC-rotation baseline; both tails for every method; a bootstrap over regulon
    clusters. Each gets unit tests.
- [ ] **Step 7: score** the main design and controls 2a/2b for every method, seed and
  pre-registered setting, into one summary table.
- [ ] **Step 8: go/no-go review.**
  - Apply the Step 2 criteria as written.
  - Optionally rerun the two reviewer agents (functional genomics; methods/statistics) on the
    results, and **check any quantitative claim they make before relying on it** (that's how the
    ribosome problem was found).
  - Log the decision.
- [ ] **Step 9 (only if go): report.** Notebook, panel and manuscript text.

## Fallback pilot (only if Step 1 is no-go)
One or two sessions; response capture only, since it needs logFC and no p-values:
- Score Ota's HepG2 screen against GTEx v8 liver modules (226 RNA-seq samples; local
  sample attributes at `/mnt/gtex_v8/phenotypic/`) and against OneK1K CD4 T modules.
- Use a few methods (CLAMPfull, PLIER, ICA, PCA) with seeds, plus the co-expression baseline.
- HepG2's shared-response PC1 isn't ribosomal (2 RP genes in its top 100), unlike Jurkat's.
- Stop unless matched clearly beats mismatched **and** the methods differ beyond seed noise. Even
  then, it compares methods only on core-machinery programs; say so.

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
