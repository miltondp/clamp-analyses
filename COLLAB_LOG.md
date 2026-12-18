# Collaboration log

The dated record of what we learn about working together. Every lesson up to 2026-12-17 is folded into CLAUDE.md "How we work", which is what Claude follows; this file is no longer loaded each session. New lessons go into CLAUDE.md first, then get an entry here (CLAUDE.md, "Collaboration log"). Lessons up to 2026-12-07 (from branch `consensus-lvs`'s `COLLAB_LOG.md`) are merged into PLAN.md, "How we work"; the full earlier log stays on that branch.

Entry format:

```markdown
## YYYY-MM-DD: <topic>
- Context: what Claude did (1 line)
- Feedback: what Milton said (quote or paraphrase), or "self"
- Lesson: the rule Claude will follow
```

## 2026-12-07: blocked downloads
- Context: an agent could not open the eLife figures page (bot challenge); Claude found the file through the eLife API instead.
- Feedback: "if you really need to get something that is blocked from the internet, you can ask me and I can do it for you"
- Lesson: when a needed file is blocked and no public API or mirror works within a try or two, ask Milton to download it (give the exact page and file name) instead of working around it at length.

## 2026-12-07: reproducing a paper: cite it, explain single-cell terms
- Context: reports on the cNMF gate used paper terms (UMI, spectra, DE location, FDR curve) without pointing to where the paper defines them.
- Feedback: while we reproduce a paper's code, reference its figures and sections, with short quotes, so Milton can follow and give better feedback; he is new to single-cell data (e.g. UMI, spectra, Fig. 2d's x-axis, how Fig. 2e's FDR is computed).
- Lesson: in reproduction steps, tie each setting and check to the paper (figure panel, section, a short quote). Explain each single-cell or method term in one line the first time it appears in a report, and say where our code or the package departs from the paper's wording.

## 2026-12-07: a pass rule that a 100% target cannot meet (Claude's own lesson)
- Context: the 1.1 gate rule was "our count inside the 95% binomial interval around the paper's"; at the paper's 20/20 that interval is 20–20, so our 19/20 "failed" although it is indistinguishable from 20/20 (Fisher p = 1.0). Milton accepted the gate.
- Lesson: before fixing a pass rule, check its edge cases (targets at 0% or 100%, small n). For comparisons with a published count, use a two-sample test (ours vs theirs) or a margin agreed in advance, not an interval around their point estimate.

## 2026-12-07: /commit, /simplify, /code-review cover nested repos
- Feedback: "when I say `/commit` or `/simplify` or `/code-review` i mean the root repo plus nested repos".
- Lesson: run these over the worktree repo and every nested git repo (here `data/sc_programs/scratch/`), without being asked separately.

## 2026-12-07: merge scratch branches only when the step is done (confirmed)
- Context: after /commit, Claude left scratch branch `step-1-1-gate` unmerged because 1.1e is still open.
- Feedback: "i like that about not merging code in the nested code repo until we completely finished a step".
- Lesson: keep following PLAN.md's step workflow: commit on the step branch as asked, merge into scratch `main` only when the whole step is ticked, and say so when reporting commits.
- Superseded 2026-12-12: the merge comes last in the end-of-step order (PLAN.md "Step workflow (code)").

## 2026-12-07: commit before /simplify fixes
- Context: Claude launched the /simplify reviewers on uncommitted step code, ready to apply fixes on top.
- Feedback: "i like to commit before the improvements".
- Lesson: when Milton runs /simplify (or /code-review with fixes) on uncommitted work, commit it first (organized, as /commit) or ask, so the improvements land as their own commits in both repos.
- Superseded 2026-12-12: /commit is the first part of the end-of-step order, which Milton starts (PLAN.md "Step workflow (code)").

## 2026-12-07: /simplify covers the docs too
- Context: Claude scoped /simplify to the scratch code diff, skipping PLAN.md because it was "docs only".
- Feedback: "/simplify should also include improvements on the documentation, like PLAN.md".
- Lesson: /simplify also reviews the changed docs (PLAN.md, COLLAB_LOG.md, scratch README.md) for stale text, repetition and entries that a later result has superseded, and fixes them with the code. Say up front how each review angle maps to docs (e.g. reuse → a fact with another home; efficiency → length) (imported 2026-12-12).

## 2026-12-07: use the repo's existing code
- Context: `sim.py` computed the pseudobulk itself (same formula as Marc's `build_pseudobulk.py`), and Claude described it as "the manuscript's pseudobulk".
- Feedback: this branch will be merged into `main` and Marc will review it; he will ask "why aren't we using his code?". Own code is fine when needed, "but if the code already exists in this repo, we should use it". Also: "by using existing code in this repo, we indirectly review Marc's code, which is good".
- Lesson: before writing a step, search the repo for code that already does it and call it (or prove ours matches it); write our own only when nothing fits, say why, and never describe our reimplementation as the repo's code. Running the repo's code on simulated data with known truth is also a review of that code: report discrepancies or bugs found that way.

## 2026-12-08: chain the whole unattended run (Claude's own lesson)
- Context: the overnight fits finished at 23:19, but scoring and the summary waited for Claude to be re-invoked by a background waiter (`while pgrep -f "code/run13.sh"`), which matched its own command line and never exited; in the morning Milton found no results.
- Feedback: "are you sure this is running? I don't see python or R processes running".
- Lesson: for an unattended run, put every stage (fits, scoring, summary) in one background job so results exist when Milton wakes up; never leave a stage depending on Claude being re-invoked. Wait on a PID (`wait`, `tail --pid`), never on `pgrep -f` of a string the waiter itself contains. Say in the hand-off what will have run and by when.


## 2026-12-08: thresholds and conventions that don't fit the question
- Context: the 1.3b figures and table were built around cNMF's "recovered" cutoff (r 0.8) and the manuscript's K rule, and the cNMF and oracle references sat beside the methods.
- Feedback: r 0.8 is an arbitrary threshold; here we rank methods and compare them with the null. The manuscript K is a more or less arbitrary way to pick K; the K range is enough. Asked for Spearman as well as Pearson, since what matters is the ranking of genes.
- Lesson: before reusing a published cutoff or a pipeline default in a new analysis, check that it fits this question (here: ranking methods against each other and against the null). Prefer threshold-free summaries (whole distributions, the null as the reference) and say which choices are conventions rather than results.

## 2026-12-09: don't build on results we can't trust
- Context: Claude's 2.0 plan took the interferon rule, the "technical programs dominate" caveat and the "found only at K 60" argument from the earlier OneK1K work, which skipped batch correction and the cNMF tutorial's preprocessing.
- Feedback: agreed on checking technical patterns, "but don't rely on previous results that we cannot trust"; be more exploratory with real data and see what counts as signal vs noise.
- Lesson: before reusing a threshold, rule or finding from earlier work, check how that work was done; if it departed from the published method (e.g. no batch correction), don't let it shape the new step's rules. On real data, define criteria from the data at hand and agree cutoffs after seeing its distributions.

## 2026-12-09: read the dataset's paper before preprocessing real data
- Context: on Perez2022 Claude picked the batch variable and judged the cell-count gap from the CELLxGENE metadata alone.
- Feedback: Milton suggested reading the Perez paper to see how the authors preprocessed the data (and downloaded it to `bib/Perez2022/`).
- Lesson: before QC, batch or cell choices on a real dataset, read its paper's preprocessing (QC filters, demultiplexing, batch structure, annotation) and tie each choice to it; ask Milton for the PDF if it isn't local.

## 2026-12-09: scale cost estimates from a comparable run (Claude's own lesson)
- Context: Claude estimated the Perez cNMF at 30–45 min by scaling the OneK1K run (20 replicates) without accounting for the 200 replicates and the larger K; measured, it is about 4 h. Milton chose to let it run.
- Feedback: self
- Lesson: scale an estimate from a run with the same settings (replicates, K, cells), or time a few replicates at the largest K before stating the cost; when the measured rate departs from the estimate, report it at once with options.

## 2026-12-09: ask where Milton is working before long jobs
- Context: Claude started the Perez cNMF (16 workers) and the pipeline fits on Milton's workstation without asking; he was using it and it felt slow.
- Feedback: before a long job, ask whether he is working on this computer or remotely; if on this computer, use fewer jobs/workers (no change to the running jobs).
- Lesson: before any job over about 10 min, ask "are you on this computer or remote?" with the cost estimate; if he is on it, cap workers (e.g. about half the cores) and say so.

## 2026-12-09: every commit goes through /commit
- Context: Milton asked to commit the 2.0 work.
- Feedback: every commit goes through the /commit skill (one-line messages, no trailers), including small plan or log commits.
- Lesson: never run `git commit` by hand; when Milton asks for a commit (of any size), invoke /commit, which covers the root repo and the nested scratch repo.

## 2026-12-10: check a fixed rule against the data in hand (Claude's own lesson)
- Context: F1's rule ("CLAMPbase and CLAMPfull within 0.10 of the best") already failed on the seed-123 numbers it was written next to (CLAMPbase 0.59 vs CoGAPS 0.71), and F2's "virus" missed GO terms that say "Viral". Both were reported as failed, with a post hoc line for F2.
- Feedback: self
- Lesson: before fixing a decision rule, apply it to the results already available and to the real vocabulary (term names, column values) it will match; a rule that the known data already fails, or a string that can't match the actual terms, gets fixed before the run, not after.

## 2026-12-11: a negative control must catch a transform that breaks things (Claude's own lesson)
- Context: F5 divided CoGAPS loadings per gene by CPM SD; the negative control (CLAMPbase divided the same way) was written as "must not rise", so it caught a transform that inflates r but not one that destroys it. CLAMPbase collapsed too, and the planned verdicts became uninterpretable.
- Feedback: self
- Lesson: before running a transformation test, require the control to stay unchanged within a margin (both directions), and run it first on one real fit, not only on a toy where the transform is exact by construction.

## 2026-12-11: read the script before building on a claim about it (Claude's own lesson)
- Context: F4's reading said `cogaps.R` factorizes linear CPM (it reads `cpm_filt.csv`), and F5 and F6 were built on that; the script applies `log1p` on the next lines. Two experiments and a slide rested on an unchecked premise.
- Feedback: self
- Lesson: before a hypothesis rests on what a script does to its input, read the lines that transform it and quote them in the plan; an input file name is not the model's input.

## 2026-12-11: one value per table cell, and labels that match the code
- Context: the Perez2022 slide showed "0.71 / 0.75" (two pseudobulk builds) next to a 3-seed column, and its note said donor r used "the best LV" when the code picked the best donor LV independently of the gene match.
- Feedback: "it's confusing to have these '... / ...' and then the three seeds, unless you convince me is good to have it"; Milton read donor r as the gene-matched LV's B row.
- Lesson: one value or one range per table cell, with its meaning in the caption; a second variant goes to the notes. Before describing a metric on a slide, check the code's definition (which LV, which matrix) and state it in Z / B terms.

## 2026-12-12: test a reproduction rule on the published outputs first (Claude's own lesson)
- Context: 2.1's criteria (1) and (3) came from the tutorials' text and failed on the tutorials' own figures too (PLAN 2.1 *Result*); a repeat of 2026-12-10.
- Feedback: self
- Lesson: as 2026-12-10, plus: when a gate compares with published outputs, run every criterion on those outputs before fixing it; where the text and the outputs disagree, use the outputs and flag it.

Entries tagged (imported) come from biclustering-twas-manuscript's `COLLAB_LOG.md` (Milton's feedback there, 2026-12-09 to 12-12), adapted to this repo.

## 2026-12-12 (imported): use parallel agents for multi-source exploration
- Context: Claude ran parallel read-only agents over several sources for a plan.
- Feedback: "feel free to kick off different agents to explore things ... you should probably always do it".
- Lesson: when a task means reading across several sources (repos, worktrees, papers, outputs), launch parallel read-only agents with narrow briefs and say so up front; keep simple lookups inline.

## 2026-12-12 (imported): planning tasks produce the plan only
- Context: Claude's plan mixed writing PLAN.md with running the first analyses.
- Feedback: "I only want to write the plan now, not run anything (unless it's small checks to assess feasibility)".
- Lesson: in a planning task, run nothing beyond small read-only feasibility checks; everything else goes into PLAN.md as steps.

## 2026-12-12 (imported): /code-review on plans and prose
- Context: Milton wanted /code-review to cover PLAN.md, not only code.
- Feedback: record the mapping here, not in the frozen CLAUDE.md rules.
- Lesson: on plans and docs, "correctness bugs" are (a) facts that disagree with their source (numbers, paths, scratch hashes, settings, against `output/`, scratch outputs, scripts, Deviations), (b) logic gaps (a check that can't support its claim, a missing control or null, an unmarked post hoc choice), (c) contradictions across PLAN.md, the scratch README and this log, (d) overclaims, (e) broken pointers. State the mapping up front; review the step's committed work too.

## 2026-12-12 (imported): bring in code from other branches piece by piece
- Context: Claude planned a full merge of a 21-commit PR when the step used two modules.
- Feedback: "make sure you only merge things that are necessary for the current step ... this reduces complexity of the code and my review of it".
- Lesson: take from other branches or worktrees (`consensus-lvs`, the Perturb-seq worktrees, `main`) only the files and functions the current step uses (whole files via `git checkout <branch> -- <path>`, single functions copied with the source commit named).

## 2026-12-12 (imported): end-of-step order; Milton starts each part
- Context: Claude merged the scratch branch before the reviews, ran /simplify and /code-review unasked, applied review fixes without a pause, and proposed the next step in the same session.
- Feedback: "I usually like to `/commit`, then `/simplify` (and `/commit`), and then, if the step is critical, run a `/code-review`", merging the scratch branch "after the `/code-review` step"; "I'd like to decide that in the future"; "if simplify or code-review raises important issues, then you should stop the chain and ask me"; Milton pushes and starts the next step in a new session.
- Lesson: follow PLAN.md "Step workflow (code)", the single home of this order. Propose each part and wait for Milton to start it; apply only cleanups and clear fixes, and stop on a finding that changes a result, rule or decision; at the end, leave "Where to resume" ready for a fresh session and don't start the next step or push.

## 2026-12-12 (imported): reviewers read scripts, not notebook JSON
- Context: for /simplify, Claude excluded `.ipynb` files from reviewer diffs.
- Feedback: "the reviewers should always read only the .py files ... the .ipynb might be helpful if we are reviewing specific results".
- Lesson: in /simplify and /code-review, exclude `*.ipynb` and rendered slides from reviewer diffs; point to scripts and `.qmd` sources; when a review needs results, extract only text outputs or figure files.

## 2026-12-12 (imported): give the big picture before a step's plan
- Context: Claude's step plan used unglossed labels and an inherited threshold with no reason given.
- Feedback: "I'm not sure what we are exactly doing here ... I guess I need to have a big picture of the plan."
- Lesson: apply PLAN.md "How we work" rule 5 to step plans too: open with 2–3 lines on where the step sits and what it feeds, gloss labels, and give the reason behind each inherited choice (or flag a weak one).

## 2026-12-12: check a workflow rule's context before importing it
- Context: Claude's import plan carried biclustering-twas's per-step promotion into a Phase 4 worktree template.
- Feedback: there the pipeline is ours and the paper is nearly done; here Marc maintains the pipeline and ideas may fail, so promote only established results (Phase 3, a PR for Marc).
- Lesson: before carrying a workflow rule from another repo, check that repo's situation (who maintains the pipeline, how settled the work is).

## 2026-12-12: never use every core
- Context: the 2.4 plan sized the remote overnight run at 32 cores (cNMF 16 workers plus the two cells builds on about 16).
- Feedback: "using all cores available in the machine is never a good idea: we should use `all - 1` or `all - 2` otherwise we risk freezing the computer".
- Lesson: size every local job, or set of parallel jobs, to at most cores − 2 (here 30 of 32), even with Milton remote; with him on the workstation, about half the cores (2026-12-09 entry).

## 2026-12-12: size memory from the pilot's peak per worker (Claude's own lesson)
- Context: the 2.4 cNMF pilot (4 workers) was read for time only; at 16 workers each held about 3.5 GB once running, and free memory fell to 21 GB beside the fits, so the chain was stopped after 6 min and restarted at 12.
- Feedback: self
- Lesson: from a pilot, take each worker's steady-state memory (watch it while running; RSS double-counts shared pages, so check `free` too), multiply by the planned workers, add the other jobs' budgets, and keep at least about 30 GB free before an unattended run.

## 2026-12-12: watch overnight runs, don't just launch them
- Context: Claude launched the 2.4 overnight chain (cNMF + two builds, overnight) and reported; a failure at night would have gone unnoticed until morning.
- Feedback: "what happens if the jobs stop for an error in the middle of the night? ... shouldn't you be monitoring or checking the jobs? ... if there is an error, you could diagnose in the middle of the night and probably make some adjustments".
- Lesson: with every unattended run, start a watcher (waiting on PIDs and log lines, never `pgrep -f` of its own text) that re-invokes Claude on a failed stage, a traceback, low memory, a dead chain or completion. Overnight, fix only infrastructure or glue-code failures (memory, paths, flags) and rerun the failed stage with the same scientific settings; anything that would change a result waits for Milton. Log every action in the run log and PLAN.md. On completion, run the read-only checks and leave the report ready.

## 2026-12-15: one name per concept
- Context: the 2.4b report said "cell-type programs" for what PLAN.md calls identity programs.
- Feedback: "we should always use the same vocabulary for the same concepts".
- Lesson: use PLAN.md's terms (identity program, activity program, candidate, survivor, shuffled-cells control) in reports and docs; never a synonym for one of them. When a new concept needs a name, define it once and keep it.

## 2026-12-15: describe a gene set from an enrichment test, not from memory
- Context: the 2.4b report called a program's top genes "classic cell-division genes" from memory, though `label_programs.py`'s ORA results were at hand.
- Feedback: "if you want to understand a gene set, you run a gene set enrichment analysis, not from your memory".
- Lesson: describe a program or LV only by enrichment results (term, overlap, adjusted p, from `label_programs.py` or the fit's own `summary.csv`), with term names read from the gene set file; name genes only as "top genes", without a functional label.

## 2026-12-15: check that programs are the same before grouping them (Claude's own lesson)
- Context: the 2.4b report called four survivors "one cell-cycle program" and said "only CLAMP recovers it"; /code-review found two programs (G2M, E2F; donor usage r 0.16) and that only CLAMPfull passes on its own margin.
- Feedback: self (from /code-review)
- Lesson: before calling programs at different K "the same", check their gene spectra r and donor-usage r; before writing "only X", check every method's numbers against the stated cutoff.

## 2026-12-16: never drop a method from a comparison to save time
- Context: for 10 lung seeds, Claude proposed refitting 9 methods and entering MOFA-FLEX at its 3-seed maximum, a stand-in of our own, to save about 4 h.
- Feedback: "I'd run all the methods as we are doing for the other datasets (do not skip any of them since we can introduce bias)".
- Lesson: in a rule that compares methods (best vs best, ranks), run every method at every setting; reduce cost through scheduling (staggering, fewer settings), never through a stand-in for a method's result.

## 2026-12-16: a detached job writes its own PID (Claude's own lesson)
- Context: 2.4d was launched with `setsid nohup bash ... & echo $! > chain.pid`; `setsid` forked, so the saved PID was already dead and a watcher on it would have reported a dead chain. Caught before the watcher started.
- Feedback: self
- Lesson: a chain script writes its own PID (`echo $$ > chain.pid`) as its first action; after launch, check that the PID is alive before starting the watcher.

## 2026-12-16: check every case before naming a cause (Claude's own lesson)
- Context: the 2.4d report said only seed 789 failed because of CLAMPfull and pointed to the control for the other G2M failures; /code-review showed that only seed 707 is the control's doing.
- Feedback: self (from /code-review)
- Lesson: before saying why cases fail, test each one (put each part at its median and see whether the case would pass), and don't extend one case's cause to the rest.

## 2026-12-16: compare methods without a favorite, and no cutoffs brought back
- Context: Claude's 1.4 plan built its idea, kill condition and one rule around CLAMPbase, left out CoGAPS (first on Perez2022) and AUROC (which penalizes CLAMP), labelled results "recovered" with 2.4b's 0.30 margin, and kept a flat second activity program that bulk cannot see.
- Feedback: "although we are proposing CLAMP and would love to see it outperform the rest, we really want to know which method is best? I don't want biased results"; what is the point of a flat second program when the question is whether methods capture two or three; he thought "recovered" was no longer used on the sims.
- Lesson: frame every comparison as "which method is best, and where does the ranking change", with the same metrics and summaries for all methods; name any choice that favors CLAMP (an excluded method, a switched-off metric, a post hoc gene set) and undo it or show both. Don't bring back a cutoff Milton dropped (2026-12-08). Before adding a setting, check that its result could answer the question asked.

## 2026-12-17: the headline must match every agreed measure (Claude's own lesson)
- Context: the 1.4 Stage A report called Flashier "the best method overall" from medians and failure counts; /code-review showed CLAMPbase first by median rank on the top 2,000 genes (1 vs 2), a measure fixed in the plan and left out of the report.
- Feedback: self (from /code-review)
- Lesson: before naming a best method, read every measure and gene set agreed in the plan; if they disagree, say so in the first sentence, whichever method it helps.

## 2026-12-17: tie every task to the manuscript's message
- Context: open steps (1.4 Stage B, 1.5, 2.2, 2.3) were queued on their own merits, without asking which sentence of the paper each would change; the replan found several that change none.
- Feedback: plan from the paper's message and headings, not from the analysis backlog; keep one page that holds the claim, the headings and the dates, and check every new task against it.
- Lesson: answer the task gate in `writing-rules.md` (its only home) before planning anything, and open the plan with the heading or reviewer objection it serves in `paper-plan.md`.

## 2026-12-17: one calculation per comparison table (Claude's own lesson)
- Context: the first projection-retention table mixed two different calculations in one set of rows, so the columns were not comparable.
- Feedback: self
- Lesson: every row and column of a comparison table comes from one calculation, run the same way for all arms; if a cell needs a different calculation, it goes to the notes with its own label (see also 2026-12-11, one value per cell).

## 2026-12-17: keep work Claude cannot do out of the living plan
- Context: the drug-repurposing step (4.1) sat in `PLAN.md`; Claude's safeguards stop it from working on drug-repurposing analyses, so sessions that only needed the plan stalled on it.
- Feedback: "can we move the this drug stuff in a completely different file (out of PLAN.md), because you (Claude) cannot work on this ... because of safeguards".
- Lesson: when a topic is one Claude cannot work on, keep its record in a separate file with a one-line pointer from the living plan, and don't restate its content in "Where to resume" or the Log. Flag the limit as soon as it appears instead of working around it.

## 2026-12-17: derive a control's expected value, don't assume it (Claude's own lesson)
- Context: the 4.1 shuffled-drug control asserted that mean average precision would sit at the prevalence; it came out at 0.046 against 0.034 and "failed", because mean AP is biased upward when a disease has few positives (one positive among N gives E[AP] = H_N / N, not 1 / N). The metric was fine; the expected value was guessed.
- Feedback: self
- Lesson: a control's expected value is derived or simulated from the metric's own definition before the run, never assumed from a rate; and it lives next to the metric (here `dd_topk.random_ranking_null`), so every report shows the metric against its own null instead of a number typed into a header.

## 2026-12-17: look for a result before calling it missing (Claude's own lesson)
- Context: `paper-plan.md` made heading 5 wait for "Marc's fixed-K runs"; a first version had been in `figures/supp5` since 2026-10-27, and all 60 runs were listed in `workflow/config/phenoplier_models.tsv`. The figure shows no gain from 25% of ARCHS4 up, which undoes the heading.
- Feedback: self
- Lesson: before a plan says a result is missing or pending, check the committed `figures/`, the executed notebooks and the run manifests; before a heading rests on a result, look at its controlled version (here fixed K), not only the headline number.

## 2026-12-17: using prior knowledge is the point of CLAMPfull, not a flaw
- Context: Claude's 2.5 rule let only CLAMPbase decide the title, because CLAMPfull was trained with interferon gene sets.
- Feedback: "I don't think the problem about CLAMPfull using the prior knowledge is a real problem (that's the whole goal of the approach); I don't think it hurts checking CLAMPbase, though".
- Lesson: when the question is whether CLAMP finds a program, CLAMPfull's result counts as it is, and CLAMPbase is reported beside it. The prior is a confound only when the score itself uses gene sets (pathway counts, as in the scaling figure) or when the claim is that the data alone hold the program.

## 2026-12-17: don't propose re-showing what another result already supports
- Context: after 2.5 Claude recommended testing whether single-cell program recovery grows with the share of ARCHS4 at fixed K, as a ground truth for heading 4.
- Feedback: "I don't think it matter if we show that more data helps or not here: we already showed that with the pathway enrichment results, we don't have to show it again here".
- Lesson: apply the task gate's question 3 ("Is the evidence we already have enough?") to follow-up proposals too, not only to new tasks; propose a second line of evidence only for a named reviewer objection.

## 2026-12-17: plan the whole task, then use nights for the heavy parts
- Context: Claude offered to only prepare the brain data tonight and run cNMF the next night.
- Feedback: "fully developing the plan makes sure we don't plan just a part of it and then make a mistake because we didn't think about the entire task"; "every night we pick the computationally heavy steps"; "tonight I want to do something computationally heavy, not just copy data".
- Lesson: plan a new analysis end to end (inputs, code, every step with its check, rule, cost) before running any of it, then split it into day steps and night steps. Keep a "Night jobs" list of pointers to heavy planned steps in PLAN.md, and propose one for every night while the deadline runs.
