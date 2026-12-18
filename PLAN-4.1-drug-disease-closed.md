# 4.1 drug-disease prediction at the top hits (CLOSED 2026-12-17)

Closed, and kept only as the record behind the paper's decision. Why it lives outside `PLAN.md`:
COLLAB_LOG 2026-12-17.

**Outcome:** no module arm beats single genes at the top of each disease's drug list, and the
gene-label-shuffled controls match the real models on both measures, including the published
labelled-pair AUROC. Row 4 of the step's own decision table: the application falls back to
module-trait genetic associations plus one worked disease
(`clamp-manuscript/.claude/paper-plan.md`, heading 5).

Code and outputs: scratch branch `step-4-1-drug-top-hits`
(`data/sc_programs/scratch/code/dd_topk*.py`, `run_dd_topk.sh`; outputs in
`data/sc_programs/scratch/dd/`, report `dd/report.txt`).

## The step as planned and run

- [x] 4.1 **Drug-disease prediction at the top hits** (redesigned 2026-12-17; replaces the earlier Stages A and B).
  - *Where it sits:* the paper's last heading, the biological application. It can change what that heading says, so it runs before the remaining single-cell writing.
  - *Milton's hypothesis:* about 1,700 modules compress the data too much, so modules lose to single genes at the top of the drug list; a 5,000-module model should fix it.
  - *Why the published metric does not answer it:* Fig. 4 scores AUROC on the 685 labelled pairs, of which 78% are indications, so precision there starts at 0.78. A repurposing user reads the top of each disease's list.
  - *What was measured first (2026-12-17, no labels used; `code/compress` checks, not kept):* share of the input's variance surviving projection, at each model's own L2, beside the same model with its gene labels shuffled (mean of 2 shuffles).

    | | LINCS drugs, real / shuffled | S-PrediXcan whole blood, real / shuffled |
    |---|---|---|
    | MGM 1058 (consensus, the paper's) | 0.19 / 0.07 | 0.05 / 0.06 |
    | K 1728 single model (S123) | 0.35 / 0.11 | 0.08 / 0.10 |
    | K 5000 (Marc's, `data/tmp/clamp-archs4-5k_lvs/`) | 0.44 / 0.26 | 0.21 / 0.25 |

    Liver matches blood. *Reading:* the compression is real and worst on the disease side; K 5000 keeps more, but on the disease side a shuffled model keeps as much or more, so at that K the gain is dimensionality, not programs. Keeping more variance need not mean predicting better: the consensus keeps least and had the highest published AUROC.
  - *Arms (23):* `gene`; `K1728_S<seed>` for the 10 ARCHS4 CLAMPfull seeds (`clamp-analyses/output/03_model_biology/02_archs4/07_consensus_eval/archs4/runs/S*/`, each L2 from its manifest); `K5000` (L2 318.614908299, from `CLAMPfull_canonical.rds`); `MGM1058` (`clamp-analyses/data/legacy_archs4/consensus_4reps/`); and the controls `K5000_shuf1..5` and `K1728_shuf1..5`, the same loadings with gene labels shuffled (same K, same sparsity, no programs).
  - *Scoring, as the pipeline does it* (`scripts/archs4/drug_diseases/`): project LINCS and the 49 S-PrediXcan tissues through `B = (Z'Z + L2 I)^-1 Z' Y` with the data aligned to the model's genes and missing genes zero-filled; score each drug-disease pair by the negative dot product; rank within tissue x threshold, mean over thresholds, max over the 49 tissues. Traits map to diseases with the pipeline's own `map_traits_to_doid` (560 traits -> 364 diseases).
  - *Metric, fixed before looking:* per disease, rank the gold standard's drugs that have a LINCS signature (349) and score the known indications at the top: average precision per disease, averaged over the 52 diseases with an indication (main), plus precision at 10 and 20 and per-disease AUROC. The random-ranking null for mean AP is 0.045, not the prevalence 0.029: mean AP is biased upward when a disease has few indications (one positive among N drugs gives E[AP] = H_N / N), so step 2 simulates the null at each disease's own count. Reported beside it: AUROC on the 685 labelled pairs, the published metric.
  - *Two settings per arm:* `nocut` (every module or gene; the direct test of the hypothesis) and `cuts` (the pipeline's top 5-50 modules / top 50-500 genes). The cuts are not equal across model sizes: the top 50 hold 22% of a disease profile's signal at K 1728 but 11% at K 5000.
  - *Decision rule (fixed 2026-12-17, before any score was read):* "A beats B" = A's mean average precision in `nocut` is higher in at least 95% of 10,000 resamples of diseases, **and** the same direction holds in `cuts`. A small true difference may stay undecided with 52 diseases; undecided counts as "does not beat".

    | Result | What we do |
    |---|---|
    | K 5000 beats `gene` and all 5 of its shuffled controls, and exceeds every K 1728 seed | Hypothesis supported. Ask Marc for at least 2 more K 5000 seeds, then work through 1-2 diseases (Stage C) |
    | The K 1728 seeds already beat `gene` (at least 8 of 10) and their shuffled controls | K 5000 is not needed; use the ten seeds |
    | K 5000 beats K 1728 but not its shuffled controls | The gain is model size, not programs; no claim about CLAMP's programs |
    | No module arm beats `gene` | Drug-disease is not the headline; fall back to module-trait genetic associations (already computed: 1,304 of 2,824 traits at 100% ARCHS4) plus one worked disease |
  - *Steps:* 1. one scratch script, `code/dd_topk.py` (done). 2. controls, `code/dd_topk_checks.py`: planted indications give AP 1, drug names shuffled give the chance level (stated here as 0.030: superseded, see *Controls*), `zero_nontop` keeps the largest |values|, the trait-to-disease map matches `map_traits_to_doid`, and the rank-then-aggregate step matches a pipeline h5 file. 3. run and report, `code/run_dd_topk.sh` and `code/dd_topk_report.py`.
  - *Cost (measured):* 23 arms x 49 tissues in about 8 min at 14 of 32 cores, about 8 GB RAM; building the 23 projection matrices takes 1 min of that. Nothing is refit.
  - *Controls (2026-12-17, step 2; `code/dd_topk_checks.py`):* all pass. `zero_nontop`, the trait -> disease map (364 diseases) and the rank-then-aggregate step (against a pipeline `dotprod_neg` h5) match; planted indications give mean AP 1.000; shuffling drug names gives 0.0462 (sd 0.0080) against a simulated random-ranking null of 0.0445. The check as first written asserted the prevalence (0.0336) and so failed: the expected value was wrong, not the metric (Log, COLLAB_LOG).
  - ***Result (2026-12-17): no module arm beats single genes; row 4 of the decision table*** (`dd/report.txt`). The arms reproduce Fig. 4 exactly (labelled-pair AUROC: gene 0.578 vs the manuscript's 0.581, MGM1058 0.637 vs 0.637). At the top of each disease's list, every arm sits at mean AP 0.099-0.117 against the 0.045 null, and none beats `gene` (0.1124) under the rule: 0 of 10 K 1728 seeds, MGM1058 (resamples 0.650) and K5000 all fail, and K5000 (0.1013) is *worse* than `gene` (gene ahead in 99.4% of resamples) and worse than MGM1058 (99.8%). **Milton's hypothesis is rejected: more modules do not help at the top of the list.** The gene-label-shuffled controls are indistinguishable from the real models on both measures - AP no cut: K1728 shuffled median 0.1119 vs the real seeds' 0.1052, K5000 shuffled 0.1041 vs K5000 0.1013; labelled AUROC: 5 of 5 K1728 shuffled (median 0.599, max 0.641) and 5 of 5 K5000 shuffled (median 0.613) are above `gene`'s 0.578, as are 10 of 10 real seeds (median 0.620). *Reading (post hoc; the shuffled arms were pre-registered as a control for AP, not for the published AUROC):* the published module-over-gene AUROC gap is reproduced by models with no programs at all, so on this metric it reflects projection through a model of that dimension, not CLAMP's programs. The first test if the application is revived: whether zero-filling the genes LINCS lacks is what the projection buys (4.1 *Notes*).
  - *Earlier:* the Stage A idea of reusing the local legacy predictions was dropped: they come from a different K 1728 model, not seed 123, so every arm is recomputed instead.
  - *Notes:* `CLAMPfull_canonical.rds` (23 GB, copied by Milton beside `Z.csv`) was read once for its L2 (318.6) and to confirm its `Z` matches `Z.csv` (max abs difference 5e-13); the test itself needs only `Z.csv`. All models share one gene axis: 16,038 of 18,423 symbols map 1:1 to Ensembl, and 6,590 of LINCS's 7,120 genes are in it. Two pipeline choices were kept as they are, to keep the comparison with Fig. 4 honest: zero-filling genes LINCS lacks (which costs only the module arms: K 1728 keeps 0.35 with zeros, 0.45 without) and picking top entries by absolute value, which `drug_disease_utils.py:113-118` applies to a score whose story is opposite direction. If the modules lose narrowly, the zero-filling is the first thing to revisit, as a new test.
  - *Stage C (only if a module arm wins):* a few diseases' top new predictions, the modules behind them and their gene-set labels, checked against a source outside the gold standard (e.g. clinical trials). The separate Phase 4 worktree is created only then.

## Log entries

- 2026-12-17: **4.1 redesigned and launched.** Milton copied Marc's K 5000 model to `data/tmp/clamp-archs4-5k_lvs/`. Before using it, projection retention was measured against gene-shuffled controls (4.1 table): the compression is real, but at K 5000 the disease-side gain is dimensionality, not programs, so the shuffled control became the step's kill criterion. New scratch branch `step-4-1-drug-top-hits`, scripts `code/dd_topk.py`, `code/dd_topk_checks.py`, `code/dd_topk_report.py`, `code/run_dd_topk.sh`. Smoke test on 2 tissues and 3 arms reproduced the pipeline's universe (685 labelled pairs, 52 diseases, 531 indications) and put AP above the 0.030 chance level. Full run started 09:09 (about 8 min); the session was stopped while it ran, so its checks (step 2) and report (step 3) are the next thing to do.
- 2026-12-17: **4.1 controls and verdict.** One control failed as written: shuffling drug names gave mean AP 0.0462 against the asserted prevalence 0.0336. Diagnosed by simulation (expected mean AP under a random ranking is 0.0445, 1.5x the prevalence overall and 5x for the 8 diseases with 1-2 indications), so the check's expected value was wrong, not the metric; `dd_topk_checks.py` now simulates the null, and PLAN's "chance AP 0.030 / 337 drugs" is corrected to 0.045 / 349 (Milton approved the patch). All five controls then pass. Report: **row 4 of the decision table**, no module arm beats single genes (4.1 *Result*); K 5000 is worse than genes and than the consensus; the shuffled controls match the real models on AP and on the published AUROC. Next: Milton decides heading 5 and open decision 2 in `paper-plan.md`.
- 2026-12-17: /simplify applied (the null in closed form beside the metric; the plan, the gate pointers and this record trimmed); scratch `step-4-1-drug-top-hits` merged into scratch `main` (`b77b6ff`). /code-review skipped: the step is closed and feeds no figure.
