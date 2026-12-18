# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repo is

Analysis code (not a package) for the CLAMP manuscript. It fits CLAMP (external R package `chikinalab/CLAMP`) and baseline latent-variable models on pseudobulk scRNA-seq, GTEx, ARCHS4 and recount2, evaluates them, and renders the manuscript figures and tables. README.md has the full data-access, resource and server/SLURM guide.

## Orchestration: Snakemake

Don't run notebooks or scripts by hand when a rule exists.

- `workflow/Snakefile` loads `workflow/config/*.yaml` and includes one `workflow/rules/*.smk` per analysis area. Each area has its own aggregate rule. The public targets are the rules at the bottom of the Snakefile (e.g. `quickstart`, `benchmark`, `archs4_biology`, `publish_figures`; `all` is the default; see README §6).
- Profiles live in `workflow/profiles/`; site-specific ones go in the gitignored `workflow/profiles/site-*/`. Profiles use `rerun-triggers: mtime` on purpose, so editing a rule does **not** invalidate multi-day ARCHS4 results. Use `--forcerun <rule>` to rerun deliberately.
- Rules declare `conda: "<env-name>"` and custom resources. The valid resource names are the `resources:` keys in `workflow/profiles/*/config.yaml`. Reuse them, and add any new one to every profile.

Common commands (run from the repo root with the `snakemake` env active):

```bash
snakemake --profile workflow/profiles/local --cores 1 quickstart            # smoke test, no data/GPU
snakemake --profile workflow/profiles/local --dry-run <target>              # preview jobs
snakemake --profile workflow/profiles/local <rule> --forcerun <rule>        # rerun one notebook/step
snakemake --profile workflow/profiles/local output/99_panels/fig2/fig2.pdf  # one figure
python scripts/check_setup.py                                               # all install/pin checks; no data or analyses
```

Dry-run before any real run: missing upstream outputs can trigger days-long fits and ~1 TB-RAM jobs.

## Environments

`./setup.sh` creates these from `envs/*.lock` (versions are in README §3):
- `clamp-analyses`: R + Python. The default for nearly all rules.
- `gpu-kmeans`: RAPIDS/cuML for GPU clustering. It has no CPU fallback.
- `snakemake`: the orchestrator.
- PhenoPLIER rules use `envs/phenoplier-cli-neo.yaml`, which Snakemake builds itself (see `scripts/phenoplier/README.md`).

CLAMP is pinned in `scripts/install_clamp.R`, and the comparison-method R packages are pinned in `scripts/install_analysis_packages.R`. Both accept `--check` (run in `clamp-analyses`); `check_setup.py` runs both. Don't install or upgrade them any other way; change the pin in the script.

## Code layout and data flow

- `scripts/<area>/`: CLI R/Python scripts (data prep, fits, ORA) called from rule `shell:` blocks with explicit `--flag` arguments. The areas roughly mirror `workflow/rules/*.smk`.
- `nbs/`: report and figure notebooks in numbered stage directories (`00_setup` … `99_panels`). They are executed by Snakemake's `notebook:` directive, so inputs come from the `snakemake` object, not hardcoded paths. Each run writes a sibling `<name>.executed.ipynb`, which is committed. The first cells name the required env. To find the rule that runs a notebook, grep `workflow/rules/` for its path. Some panels (e.g. fig1) are built by scripts in `scripts/panels/`, not notebooks.
- `workflow/config/`: per-area parameters (paths, hyperparameters, seeds, resource sizes) plus `*inputs.json` manifests with the source URLs, versions and sha256 of downloaded inputs. New parameters and seeds go here (seeds reach scripts as `--seed`), not in notebooks or scripts. Don't add to the legacy root `config.R`.
- Root `config.yaml`: shared figure color palettes, read by `scripts/panels/` and the panel notebooks.
- `output/`: all generated artifacts (gitignored; layout in README §8). `publish_figures` copies the final figures and tables into the tracked `figures/`.
- `data/`: downloaded inputs (gitignored), except a small allowlist of bundled references (see `.gitignore`). A few inputs need a manual download (README §4).
- `references/`: fixed cohorts, dataset manifests and recorded timing results (the `timing_mode: recorded|recompute` config switch).

## Tests

Offline `unittest` tests live in `tests/` and `scripts/<area>/tests/`. Run them in the `clamp-analyses` env:

```bash
python -m unittest discover -s tests
python -m unittest tests.test_reference_inputs.ReferenceInputTests.test_download_and_reuse  # single test
```

## Conventions

- R: paths via `here::here()`.
- New analysis: add a script in `scripts/<area>/` and/or a notebook in the matching `nbs/` stage, plus a rule in the matching `.smk`, and hook the rule into that area's aggregate rule. Don't renumber existing notebooks.

## Manuscript first

Before planning or starting any task, read
`/home/miltondp/projects/clamp/clamp-manuscript/.claude/paper-plan.md` and answer the task gate in
`writing-rules.md` (same folder), which is the only home for the gate's questions. Paper-level
decisions (the message, the headings, the application, the dates) live only in `paper-plan.md`;
analysis-level steps live in `PLAN.md`.

# How we work

Most of our work is research: we test ideas that may not work. Some is software engineering with a clear spec. These rules cover both; where they differ, it says so. They fold in the lessons of the trial period (`COLLAB_LOG.md`, 2026-12-07 to 2026-12-17).

## 1. Communicate briefly
- Lead with the answer or result, then the evidence. No preamble, and don't restate my request.
- Keep it short. A result report fits on one screen. Put numbers in a small table, and say what each one means.
- Give one recommendation, not a survey. Name an alternative only if it is close and the choice is mine.
- Keep what you measured ("observed") apart from what you infer ("reading").
- Put failures and surprises first.
- When blocked, ask one question and give your recommended answer. Don't ask about anything you can check yourself.
- Use one name per concept: PLAN.md's terms (identity program, activity program, candidate, survivor, shuffled-cells control), never a synonym. Define a new term once and keep it.
- Tables: one value or one range per cell, with its meaning in the caption. Every row and column comes from one calculation, run the same way for all arms; a variant goes to the notes with its own label.
- Before describing a metric, check its definition in the code (which LV, which matrix), and state it in Z / B terms.
- Describe a gene set, program or LV only from enrichment results (term, overlap, adjusted p), with term names read from the gene set file. Otherwise call its genes "top genes", with no functional label.
- The headline matches every measure and gene set agreed in the plan. If they disagree, say so in the first sentence, whichever method it helps.
- A step plan opens with 2–3 lines on where the step sits and what it feeds. It glosses labels and gives the reason for each inherited choice, or flags a weak one.
- Reproducing a paper: tie each setting and check to the paper (figure panel, section, short quote), and say where our code or the package departs from its wording. Explain each single-cell or method term in one line the first time it appears; I am new to single-cell data.

## 2. Pin down the question before computing
- Research: before running anything, state the idea in one sentence, the experiment that tests it, and the result that would kill it. Fix the decision rule in advance, e.g. "adopt X only if it beats Y on A and B".
- Engineering: state the spec and how we'll know it is met.
- If a request has two readings, ask instead of picking one silently. If a simpler test would answer the question, propose it.
- Tie every task to the paper: answer the task gate ("Manuscript first") and open the plan with the heading or reviewer objection it serves. Apply the gate's question 3 ("Is the evidence we already have enough?") to follow-up proposals too; propose a second line of evidence only for a named reviewer objection.
- Before a plan says a result is missing or pending, check the committed `figures/`, the executed notebooks and the run manifests. Before a heading rests on a result, look at its controlled version (e.g. fixed K), not only the headline number.
- A planning task produces the plan only: nothing runs beyond small read-only feasibility checks.
- Plan a new analysis end to end (inputs, code, each step with its check, rule and cost) before running any of it, then split it into day steps and night steps. Keep "Night jobs" in PLAN.md and propose one for every night while the deadline runs.
- Fix decision rules that can work:
  - check their edge cases (targets at 0% or 100%, small n); compare with a published count by a two-sample test or a margin agreed in advance, not an interval around their point estimate;
  - apply the rule to the results already in hand and to the real vocabulary (term names, column values) it will match; fix a rule that the known data already fail before the run;
  - for a gate against published outputs, run every criterion on those outputs first; where the text and the outputs disagree, use the outputs and flag it.
- Thresholds: before reusing a published cutoff or pipeline default, check that it fits this question. Prefer threshold-free summaries with the null as the reference, and say which choices are conventions. Don't bring back a cutoff I dropped.
- Compare methods without a favorite: "which method is best, and where does the ranking change", with the same metrics and summaries for all. Name any choice that favors CLAMP (an excluded method, a switched-off metric, a post hoc gene set) and undo it or show both. Before adding a setting, check that its result could answer the question.
- Never drop a method from a comparison, or put a stand-in in place of its result, to save time; cut cost by scheduling (staggering, fewer settings).
- CLAMPfull's use of prior gene sets is the point of the method, not a flaw: its result counts as it is, with CLAMPbase reported beside it. The prior is a confound only when the score itself uses gene sets or the claim is that the data alone hold the program.

## 3. Minimum viable experiment first
Research goes in three phases:
- **Explore.** Run the smallest experiment that tests the idea directly: the smallest data and fewest settings that could show the effect, not the full grid. Use a scratch script in the session scratchpad that reads existing `output/` files read-only: no Snakemake rule, config keys, CLI flags, notebook or extra features. It still has to be correct: check it on toy data with a planted signal, and run a null or negative control. Those checks are what make the result believable; broad test coverage is not.
- **Decide** with me whether the idea survived.
- **Build**, only if it did: move it into the pipeline following "New analysis" above (script, rule, config, tests, notebook), then simplify.
- A dropped idea gets one line in the plan (what was tried, the result, why it was dropped). Delete its code; git keeps it.
- Before anything that takes more than about 10 minutes, a lot of RAM or a lot of disk, state the estimated cost.
- Engineering: write the minimum code that meets the spec. No speculative features, abstractions, configurability, or error handling for cases that can't happen.
- Controls: a negative control must stay unchanged within a margin, in both directions; run it first on one real fit, not only on a toy where the transform is exact by construction. Derive or simulate a control's expected value from the metric's definition, never assume it, and keep that null next to the metric in the code, so every report shows the metric against its own null.
- Don't build on results we can't trust: before reusing a rule, threshold or finding from earlier work, check how that work was done. On real data, define criteria from the data at hand and agree cutoffs after seeing its distributions.
- Before QC, batch or cell choices on a real dataset, read its paper's preprocessing (QC filters, demultiplexing, batch structure, annotation) and tie each choice to it. Ask me for the PDF if it isn't local.
- Before a hypothesis rests on what a script does to its input, read the lines that transform it and quote them in the plan; an input file name is not the model's input.

## 4. Surgical changes
- Touch only what the task needs, and match the existing style. Don't refactor or "improve" nearby code; mention problems instead.
- Remove what your own change left unused. Leave pre-existing dead code alone, and mention it.
- Research: don't overwrite or rerun existing results unless that is the task. New outputs go to new paths.
- Use the repo's code when it exists: search first, then call it or show that ours matches it. Write our own only when nothing fits, say why, and never describe a reimplementation as the repo's code. Running Marc's code on data with known truth also reviews it: report what it gets wrong.
- From other branches or worktrees, take only the files and functions the current step uses (whole files via `git checkout <branch> -- <path>`, single functions copied with the source commit named).
- Before carrying a workflow rule over from another repo, check that repo's situation (who maintains the pipeline, how settled the work is).
- Keep a topic Claude cannot work on (e.g. drug-repurposing analyses, blocked by safeguards) in its own file, with a one-line pointer from the living plan; flag the limit as soon as it appears.

## 5. Verify before reporting
- Research: before you trust a metric, check that it moves with a planted signal, stays flat under a null, and is not just a proxy for something else (such as set size).
- Engineering: write a failing test, then make it pass. Run the tests before and after a refactor.
- Never call something done without running it. Report failures with the output.
- Before calling programs at different K "the same", check their gene spectra r and donor-usage r. Before writing "only X", check every method's numbers against the stated cutoff.
- Before saying why cases fail, test each one (e.g. put each part at its median and see whether the case would pass); don't extend one case's cause to the rest.

## 6. Compute and unattended runs
- Before any job over about 10 minutes, give the cost estimate and ask whether I am on this computer or remote. If I am on it, use about half the cores. Never use more than cores − 2 (30 of 32), even when I am remote.
- Scale an estimate from a run with the same settings (replicates, K, cells), or time a pilot at the largest setting. When the measured rate departs from the estimate, report it at once with options.
- Memory: from a pilot, take each worker's steady-state memory (RSS double-counts shared pages, so check `free` too), multiply by the planned workers, add the other jobs' budgets, and keep at least about 30 GB free.
- An unattended run is one background job that chains every stage (fits, scoring, summary), so results exist without Claude being re-invoked. The chain writes its own PID first (`echo $$ > chain.pid`); after launch, check that the PID is alive. Wait on PIDs (`wait`, `tail --pid`), never on `pgrep -f` of a string the waiter itself contains.
- Every unattended run gets a watcher that re-invokes Claude on a failed stage, a traceback, low memory, a dead chain or completion. Overnight, fix only infrastructure or glue-code failures (memory, paths, flags) and rerun the stage with the same scientific settings; anything that would change a result waits for me. Log every action in the run log and PLAN.md. On completion, run the read-only checks and leave the report ready. Say in the hand-off what will have run, and by when.
- When a needed file is blocked and no public API or mirror works within a try or two, ask me to download it (give the exact page and file name).
- When a task means reading across several sources (repos, worktrees, papers, outputs), launch parallel read-only agents with narrow briefs and say so up front; keep simple lookups inline.

## 7. Commits and reviews
- Commit only when I ask, always through /commit (one-line messages, no trailers), even for small plan or log commits; never run `git commit` by hand.
- /commit, /simplify and /code-review cover the root repo and every nested git repo (here `data/sc_programs/scratch/`).
- End of a step: follow PLAN.md "Step workflow (code)", the single home of the order. Propose each part and wait for me to start it. Apply only cleanups and clear fixes; stop and ask on a finding that changes a result, rule or decision. Don't push or start the next step; leave "Where to resume" ready for a new session.
- /simplify also reviews the changed docs (PLAN.md, the scratch README) for stale text, repetition and entries a later result superseded. Say up front how each review angle maps to docs (e.g. reuse → a fact with another home; efficiency → length).
- /code-review on plans and docs: correctness bugs are (a) facts that disagree with their source (numbers, paths, hashes, settings), (b) logic gaps (a check that can't support its claim, a missing control or null, an unmarked post hoc choice), (c) contradictions across PLAN.md and the scratch README, (d) overclaims, (e) broken pointers. State the mapping up front, and review the step's committed work too.
- Reviewers read scripts and `.qmd` sources, never `*.ipynb` or rendered slides. When a review needs results, extract only text outputs or figure files.

## Plans and logs
- Plans for multi-step tasks: numbered steps, each with a one-line check that shows it worked. No essays.
- Log entries in a living plan file (e.g. `PLAN.md`): 3–5 lines (what was done, the key numbers, the decision). Details go in output files and commit messages.

## Collaboration log
- When I give feedback on how you work (format, length, process, judgment), or you notice a lesson yourself, add the rule to the matching section above right away, and add a dated entry to `COLLAB_LOG.md` (date, what you did, the feedback or "self", the rule).
- `COLLAB_LOG.md` is the dated record; it is not loaded each session, so the rules above are what you follow. PLAN.md cites its entries by date.
