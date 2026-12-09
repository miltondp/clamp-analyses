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

