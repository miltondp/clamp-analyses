# Collaboration log (trial period)

What we learn about working together. The rules for when to add an entry are in CLAUDE.md, "Collaboration log". Lessons up to 2026-12-07 (from branch `consensus-lvs`'s `COLLAB_LOG.md`) are merged into PLAN.md, "How we work"; the full earlier log stays on that branch.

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

## 2026-12-07: commit before /simplify fixes
- Context: Claude launched the /simplify reviewers on uncommitted step code, ready to apply fixes on top.
- Feedback: "i like to commit before the improvements".
- Lesson: when Milton runs /simplify (or /code-review with fixes) on uncommitted work, commit it first (organized, as /commit) or ask, so the improvements land as their own commits in both repos.

## 2026-12-07: /simplify covers the docs too
- Context: Claude scoped /simplify to the scratch code diff, skipping PLAN.md because it was "docs only".
- Feedback: "/simplify should also include improvements on the documentation, like PLAN.md".
- Lesson: /simplify also reviews the changed docs (PLAN.md, COLLAB_LOG.md, scratch README.md) for stale text, repetition and entries that a later result has superseded, and fixes them with the code.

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

## 2026-12-12: use parallel agents for multi-source exploration
- Context: Imported from biclustering-twas-manuscript (2026-12-09). For a plan, Claude launched parallel read-only agents over several sources while it read the notes itself.
- Feedback: "feel free to kick off different agents to explore things if you need that's better (if you think this is good, you should probably always do it)".
- Lesson: when a task means reading across several sources (repos, worktrees, papers, outputs), launch parallel read-only agents with narrow briefs and say so up front; keep simple lookups inline.

## 2026-12-12: planning tasks produce the plan only
- Context: Imported from biclustering-twas-manuscript (2026-12-09). Claude's plan mixed writing PLAN.md with running the first analyses.
- Feedback: "I only want to write the plan now, not run anything (unless it's small checks to assess feasibility)".
- Lesson: in a planning task, run nothing beyond small read-only feasibility checks; everything else goes into PLAN.md as steps.

## 2026-12-12: /code-review on plans and prose
- Context: Imported from biclustering-twas-manuscript (2026-12-09). Milton wanted /code-review to review PLAN.md, not only code.
- Feedback: record the mapping in the log rather than edit the frozen CLAUDE.md rules.
- Lesson: /code-review on plans and docs maps "correctness bugs" to (a) facts that disagree with their source (numbers, paths, scratch commit hashes, settings, checked against `output/`, scratch outputs, scripts and Deviations), (b) logic gaps (a planned check that can't support its claim, a missing control or null, circularity, a post hoc choice not marked), (c) contradictions across PLAN.md sections, the scratch README and this log, (d) overclaims, (e) broken pointers (file paths, section names, D-labels). State the mapping up front, and review the step's committed work, not only the working tree.

## 2026-12-12: bring in code from other branches piece by piece
- Context: Imported from biclustering-twas-manuscript (2026-12-09). Claude planned a full merge of a 21-commit PR when the step used only two modules.
- Feedback: "make sure you only merge things that are necessary for the current step ... this reduces complexity of the code and my review of it".
- Lesson: take from other branches or worktrees (`consensus-lvs`, the Perturb-seq worktrees, `main`) only the files and functions the current step uses (whole files via `git checkout <branch> -- <path>`, single functions copied with the source commit named).

## 2026-12-12: end-of-step order, merge scratch last
- Context: Imported from biclustering-twas-manuscript (2026-12-10). Claude merged the scratch step branch into scratch `main` before /simplify and /code-review.
- Feedback: "when we are done with a step, I usually like to `/commit`, then `/simplify` (and `/commit`), and then, if the step is critical, run a `/code-review`"; merge the scratch branch "after the `/code-review` step".
- Lesson: follow that order (PLAN.md "Step workflow (code)") and merge the step branch into scratch `main` last.

## 2026-12-12: Milton decides when to run /simplify and /code-review
- Context: Imported from biclustering-twas-manuscript (2026-12-12). At the end of a step, Claude ran /simplify and /code-review on its own, reading the end-of-step order as standing permission.
- Feedback: "it's fine to do it now, but I'd like to decide that in the future".
- Lesson: at the end of a step, propose /commit, /simplify and /code-review (say whether the step is critical) and wait for Milton to start each; the order says what comes next, not that Claude starts it.

## 2026-12-12: stop the end-of-step chain on important findings
- Context: Imported from biclustering-twas-manuscript (2026-12-11). Claude ran /commit, /simplify, /commit, /code-review as one sequence, applying /simplify fixes without a pause.
- Feedback: "if simplify or code-review raises important issues, then you should stop the chain and ask me".
- Lesson: after /simplify and after /code-review, apply only cleanups and clear fixes; if a finding changes results, rules or a decision (a number in the plan, a Deviation, a pass/fail), stop, report it with a recommendation, and wait before committing, merging or going on.

## 2026-12-12: one session per step
- Context: Imported from biclustering-twas-manuscript (2026-12-10). After a step's review fixes, Claude proposed starting the next step in the same session.
- Feedback: after finishing a step and being happy with it, Milton pushes manually, restarts the session, and starts the next step in a new session.
- Lesson: at the end of a step, leave PLAN.md "Where to resume" complete enough for a fresh session; don't start the next step or push; say the step is ready to push.

## 2026-12-12: reviewers read scripts, not notebook JSON
- Context: Imported from biclustering-twas-manuscript (2026-12-10). For /simplify, Claude excluded `.ipynb` files from reviewer diffs.
- Feedback: "the reviewers should always read only the .py files ... the .ipynb might be helpful if we are reviewing specific results, like outputs, figures, etc, but usually not necessary".
- Lesson: in /simplify and /code-review, exclude `*.ipynb` (including `*.executed.ipynb`) and rendered slides from reviewer diffs; point to scripts and `.qmd` sources; when a review needs results, extract only text outputs or figure files.

## 2026-12-12: give the big picture before a step's plan
- Context: Imported from biclustering-twas-manuscript (2026-12-11). Claude's step plan used plan-internal labels and an inherited threshold without saying where the step sits or why the threshold was kept.
- Feedback: "I'm not sure what we are exactly doing here; feels like we are testing something? I guess I need to have a big picture of the plan."
- Lesson: open each step's plan with 2–3 lines on where it sits (claim → phase → step) and which result it feeds; gloss plan labels (D-labels, F-labels, CLAUDE.md sections) on first use; give the reason behind each inherited choice, or flag it when the reason is weak.

## 2026-12-12: /simplify on docs, mapping stated up front
- Context: Imported from biclustering-twas-manuscript (that repo's CLAUDE.md, "Plans and skills"); extends 2026-12-07 "/simplify covers the docs too".
- Feedback: /simplify also covers prose and docs, with each code angle mapped to the document.
- Lesson: when /simplify covers PLAN.md, this log or the scratch README, say up front how each review angle maps to docs (reuse → repeated facts with one home; simplification → stale or superseded text; efficiency → length).

## 2026-12-12: check a workflow rule's context before importing it
- Context: Claude's import plan carried biclustering-twas's per-step promotion (scratch code into the pipeline at the end of each step) into a Phase 4 worktree template.
- Feedback: there the pipeline is ours and the paper is almost ready; here the Snakemake repo is maintained by Marc and we are testing ideas that may not work, so scratch code is promoted only once an idea is established (e.g. simulations show CLAMP is good enough), into the pipeline as this repo handles established analyses, as a PR for Marc.
- Lesson: before carrying a workflow rule from another repo, check that repo's situation (who maintains the pipeline, how settled the work is). Here, steps end in scratch; promotion is Phase 3 only.
