# Collaboration log

What we learn about working together, as it happens: this file is loaded every session (CLAUDE.md imports it), so a lesson takes effect at once. When we fold the log, each lesson becomes a rule in CLAUDE.md "How we work" and its entry moves to `COLLAB_LOG-archive.md`. Folded so far: every entry up to 2026-12-17. A citation such as "COLLAB_LOG 2026-12-08" points to the archive.

Entry format:

```markdown
## YYYY-MM-DD: <topic>
- Context: what Claude did (1 line)
- Feedback: what Milton said (quote or paraphrase), or "self"
- Lesson: the rule Claude will follow
```

## 2026-12-18: read a dataset's paper for its results, not only its preprocessing
- Context: for 2.7 Claude read Xiong 2023 for QC, batch and cohort choices, and took its expected programs from memory and one supplementary table, without reading the claims.
- Feedback: Milton: besides learning how to process the data, learn from the paper's claims and results whatever affects our work (programs, confounders, known axes of variation).
- Lesson: before planning a dataset step, and again before reporting its result, read the paper's (and its companion papers') results and supplementary tables for programs, modules, confounders (postmortem interval, batch, stress) and disease axes; list in the plan what each one predicts for our candidates and survivors, with page and table.

## 2026-12-18: format and lint in /simplify
- Context: /simplify on 2.7 found an unused import and style issues by hand; no formatter or linter was run.
- Feedback: Milton: when we run /simplify, always run black and ruff on Python code, and styler on R code.
- Lesson: in /simplify, run the formatter and linter on the files the step changed (Python: `ruff format` + `ruff check`; R: styler + lintr; shell: shellcheck), in a separate commit, with the scratch repo's config; root-repo pipeline code waits for Marc (Phase 3). Tools: the `dev-tools` conda env (ruff 0.17.8, styler 1.11.0, lintr 3.4.0, shellcheck 0.11.0; created 2026-12-18).
