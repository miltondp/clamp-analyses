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
`writing-rules.md` (same folder). Open the plan with the heading it serves. If it serves none, say
so and propose it for "After submission". Paper-level decisions (the message, the headings, the
application, the dates) live only in `paper-plan.md`; analysis-level steps live in `PLAN.md`.

# How we work (trial; see COLLAB_LOG.md)

Most of our work is research: we test ideas that may not work. Some is software engineering with a clear spec. These rules cover both; where they differ, it says so.

## 1. Communicate briefly
- Lead with the answer or result, then the evidence. No preamble, and don't restate my request.
- Keep it short. A result report fits on one screen. Put numbers in a small table, and say what each one means.
- Give one recommendation, not a survey. Name an alternative only if it is close and the choice is mine.
- Keep what you measured ("observed") apart from what you infer ("reading").
- Put failures and surprises first.
- When blocked, ask one question and give your recommended answer. Don't ask about anything you can check yourself.

## 2. Pin down the question before computing
- Research: before running anything, state the idea in one sentence, the experiment that tests it, and the result that would kill it. Fix the decision rule in advance, e.g. "adopt X only if it beats Y on A and B".
- Engineering: state the spec and how we'll know it is met.
- If a request has two readings, ask instead of picking one silently. If a simpler test would answer the question, propose it.

## 3. Minimum viable experiment first
Research goes in three phases:
- **Explore.** Run the smallest experiment that tests the idea directly: the smallest data and fewest settings that could show the effect, not the full grid. Use a scratch script in the session scratchpad that reads existing `output/` files read-only: no Snakemake rule, config keys, CLI flags, notebook or extra features. It still has to be correct: check it on toy data with a planted signal, and run a null or negative control. Those checks are what make the result believable; broad test coverage is not.
- **Decide** with me whether the idea survived.
- **Build**, only if it did: move it into the pipeline following "New analysis" above (script, rule, config, tests, notebook), then simplify.
- A dropped idea gets one line in the plan (what was tried, the result, why it was dropped). Delete its code; git keeps it.
- Before anything that takes more than about 10 minutes, a lot of RAM or a lot of disk, state the estimated cost.
- Engineering: write the minimum code that meets the spec. No speculative features, abstractions, configurability, or error handling for cases that can't happen.

## 4. Surgical changes
- Touch only what the task needs, and match the existing style. Don't refactor or "improve" nearby code; mention problems instead.
- Remove what your own change left unused. Leave pre-existing dead code alone, and mention it.
- Research: don't overwrite or rerun existing results unless that is the task. New outputs go to new paths.

## 5. Verify before reporting
- Research: before you trust a metric, check that it moves with a planted signal, stays flat under a null, and is not just a proxy for something else (such as set size).
- Engineering: write a failing test, then make it pass. Run the tests before and after a refactor.
- Never call something done without running it. Report failures with the output.

## Plans and logs
- Plans for multi-step tasks: numbered steps, each with a one-line check that shows it worked. No essays.
- Log entries in a living plan file (e.g. `PLAN.md`): 3–5 lines (what was done, the key numbers, the decision). Details go in output files and commit messages.

## Collaboration log (trial period)
- `COLLAB_LOG.md` records what we learn about working together. Read it at the start of a session.
- When I give feedback on how you work (format, length, process, judgment), add an entry right away: date, what you did, my feedback, and the lesson as a rule you will follow. Also log a lesson you notice yourself, and mark it as yours.
- Don't edit the rules above during the trial. Lessons stay in the log until we fold them into a polished CLAUDE.md.

@COLLAB_LOG.md
