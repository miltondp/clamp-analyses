# Collaboration log (trial period)

What we learn about working together. The rules for when to add an entry are in CLAUDE.md, "Collaboration log". Later, these lessons get folded into a polished CLAUDE.md (then `~/.claude/CLAUDE.md`).

Entry format:

```markdown
## YYYY-MM-DD: <topic>
- Context: what Claude did (1 line)
- Feedback: what Milton said (quote or paraphrase), or "self"
- Lesson: the rule Claude will follow
```

## 2026-12-02: Overthinking; research needs a minimal test first
- Context: long reasoning, long PLAN.md Log entries (30+ lines). The fgsea half of step 2.3 got an env, 28 tests, rules and a 100-min run before the idea was tested, and then it was dropped.
- Feedback: "I see you overthink stuff, I get lost with your thoughts." In research we often aren't sure an idea will work. Get quickly to a minimum viable product that is well tested and tests the idea directly. Polish only if it succeeds.
- Lesson: the "How we work" rules in CLAUDE.md (brief reports, a kill criterion before running, then explore → decide → build).

## 2026-12-02: Trial in the repo before going global
- Context: Claude proposed putting the rules in `~/.claude/CLAUDE.md`, and Milton first agreed.
- Feedback: changed plan. Test in this repo's CLAUDE.md first, and migrate only if it works.
- Lesson: new ways of working start as a local trial, with this log as the evidence.

## 2026-12-02: Recap labels in reports
- Context: the 3.4a report said "Gate 2" without saying what it was.
- Feedback: "I don't remember what that means now." Milton often comes back after a few days. Also: the reports are much better since the "How we work" rules ("I'm liking a lot your reports now").
- Lesson: when a report names a concept not mentioned recently (a gate, a step number, a metric, a set name), add a short description in parentheses, e.g. "gate 2 (CLAMPbase K100 matches the 3.2 score)". Keep the current report structure.

## 2026-12-04: Losing the thread in side questions
- Context: in step 3.4b, the "does each prior method use its prior?" side question grew: a pilot, the full grid, then a 40-fit CLAMPfull option sweep, each report with new tables. The link to the branch goal (does consensus beat single runs?) was never restated.
- Feedback: "you generate so many results that I get lost and I don't know anymore what we are doing and if it's worth keep doing."
- Lesson: start each result report with one line placing it in the big picture (branch goal → phase → this step). When a step answers its question, stop and propose moving on; before opening a follow-up off a side question, say that it is a side question and what it would add to the main one.

## 2026-12-05: Analyze the input data first
- Context: Phases 2–3 evaluated consensus sets and benchmark scores without a quality check of the input LVs (the CLAMP fits). Single-gene LVs (e.g. a WNT11-only LV) were known as a metric stratum, but never checked as an input problem for clustering.
- Feedback: "we have to remember to always analyze the input data, do quality assessment of it, etc." A quarter of the Z_4reps consensus LVs are single-gene, and their members cluster only through the top gene.
- Lesson: before building on any input (fits, datasets, gene sets), run a quick QC of it (distributions, degenerate cases, a few examples checked by eye) and report it; also added to PLAN.md "How to resume".

## 2026-12-05: Discuss design changes before deciding
- Context: in planning 3.5, Milton raised several design points (consensus vs ensembles, LV QC for single runs, data subsampling, the paper's module rule).
- Feedback: "please, let's discuss together before making any decisions"; asked again before the module-rule change.
- Lesson: when the user comments on a plan, answer each point with a recommendation and wait for agreement before changing the plan or the code.

## 2026-12-05: Name the metric and recap controls in reports
- Context: the 3.5b report put "F-aucodds rises" next to "nulls at most 0.81" (an F1rprr value), and cited "the builder-only control" from an earlier report without saying what it was.
- Feedback: asked which metric 0.81 was, and what that control was.
- Lesson: give every number its metric when several metrics appear together, and recap any control or check named from an earlier report in a few words (extends "Recap labels in reports").

## 2026-12-05: Pilot before building (confirmed)
- Context: after 3.5a/b passed on synthetic data, Claude proposed a small real-data pilot before building consensus into the pipeline, to avoid wasted work if it fails there.
- Feedback: "i like a lot this way of thinking where you try/pilot small things ... quickly before fully designing something".
- Lesson: keep doing this: after each positive result, propose the cheapest test that could still kill the idea before any build step.

## 2026-12-05: Define working terms in reports (Claude's lesson)
- Context: the 4.2 dose-response report used labels coined during the work ("oracle", "rep 1", "best K", "A1", "visibility", "about identity level", "per-donor subsample") without defining them.
- Feedback: Milton asked what each one meant, and the OneK1K proposal read as one cNMF per donor.
- Lesson (mine): define each coined term in a few words where it first appears in a report, and say when a number is post hoc (chosen by looking at the test data); extends "Recap labels in reports".

## 2026-12-06: Adapt code skills to documents (confirmed)
- Context: asked to /simplify PLAN.md, Claude mapped the four code-review angles to a plan file (redundancy, stale content, completeness of what we know and next steps, placement), with the plan's own rules as constraints (Log entries untouched).
- Feedback: "i like how you adapted the /simplify skill to review documentation/plans/etc in text files like .md".
- Lesson: when a skill is written for code but the target is a document, keep the skill's structure and translate each angle to what it means for that document, stating the mapping up front.

## 2026-12-06: Label programs from databases, not memory
- Context: Claude named cNMF programs (ISG, IEG, heat shock, MHC-II, cell cycle) with gene lists typed from memory, and the 4.4b ISG decision rule (>= 8 of 20 ISGs) used one of them.
- Feedback: identity programs could use cell markers and activity programs GO BP terms; labels "shouldn't come from your memory, but from actual pathway/program databases".
- Lesson: name gene programs by tests against curated databases (cell-type labels and marker sets for identity, MSigDB Hallmark then GO BP for activity), with a gene-shuffled null; never base a rule on a hand-typed gene list.

## 2026-12-06: Unattended runs stay simple
- Context: Claude set up CSI-GEP (two new envs, a seeded wrapper, a stages 3–4 driver) and was about to run it overnight while Milton slept.
- Feedback: "Don't over complicate this part. Feel free to cancel if things get too complex."
- Lesson: when the user is away, run the tool as published, stop at the first clear answer (here: no ISG program), record it in PLAN.md and don't debug or extend without them.

## 2026-12-07: Use published methods as published
- Context: Phase 4 OneK1K work layered our own constructs (visibility, noise floor, pool share, unit calibration) on cNMF run without the batch correction its authors recommend; Milton found it more complicated than expected and was unsure it followed standard procedure.
- Feedback: use published code and methods as much as possible and write the minimum code to adapt them; "are we doing it correctly? are we following all the standard steps?" is a recurring concern.
- Feedback (cont.): we spent a lot of time on code built on data that was wrong from the start (no standard preprocessing). Always apply the known preprocessing first, ideally from the same paper as the method, or raise it with Milton (he may forget to mention it). Any added complexity must be agreed first and fully described in the results file (e.g. PLAN.md), so it can be explained when reviewing or presenting.
- Lesson: before using a published method or pipeline, reproduce the paper's own result with its code and preprocessing; bring up the standard preprocessing myself. Keep a Deviations table (what, why, which results depend on it) and report it whenever a result depends on one; add no own construct without agreement.

## 2026-12-07: Don't assume what Milton can get done
- Context: Claude said Phase 2 was "unlikely to be ready for Friday".
- Feedback: don't assume what he can or cannot do; his limit is the time to read, comment on and understand the analyses (he is not a single-cell expert and may have more questions).
- Lesson: estimate compute cost, not his capacity; make results easy to read and explain single-cell terms, so his reading time goes further.

## 2026-12-07: Research assistant, objective scientist
- Context: general feedback while planning the single-cell worktree.
- Feedback: "you are my research assistant; you think with me and are an objective scientist; if you strongly believe I'm asking you something that is wrong, you push back (unless I keep insisting after knowing your concerns)".
- Lesson: when I think a request is scientifically wrong or risky, say so with the reason and a recommendation before doing it; if he still insists after hearing it, do it his way.
