# Contributing to TB-PRISM

Thanks for considering a contribution. This project is maintained on a
best-effort basis (no support SLA) — for anything beyond a small fix, it's
worth opening an issue to discuss the approach before investing time in a
PR.

## Reporting a bug

Open a [GitHub Issue](https://github.com/Mor-Rubinsteinn/TB-PRISM/issues)
with:

- What you ran (which step/function, or `run_pipeline()`) and what you
  expected to happen.
- The full error output, including the relevant lines from
  `TB-PRISM_<user>.log` in your project directory if the failure happened
  mid-pipeline.
- Your R version (`R.version.string`), OS (only Linux is supported — see
  [README](README.md#requirements)), and which external tool versions
  you're running (MTBseq/Kraken2/Trimmomatic/Snakemake are all
  version-sensitive).
- Whether the issue is reproducible from a clean project directory, or only
  after specific prior runs/state.

## Proposing a change

1. Fork the repo and branch from `main`.
2. Make your change. See "Code conventions" below.
3. Run the test suite locally and make sure `R CMD check` is clean (see
   "Running checks locally").
4. Open a PR against `main`. CI (`R CMD check`, via GitHub Actions) runs
   automatically and must pass.

For anything that changes pipeline behavior (not just a docs/test fix),
please describe in the PR what you actually ran to verify it — this
codebase interacts with several external bioinformatics tools
(MTBseq/Kraken2/Trimmomatic/Snakemake/bwa/samtools/bcftools/freebayes/
SnpEff) whose real behavior often differs from what their docs suggest, so
"it should work" verified only by reading the code has a poor track record
here; a real run against real or synthetic data is worth much more than
additional review.

## Running checks locally

```r
devtools::test("tbprism")       # test suite
devtools::check("tbprism")      # full R CMD check
```

A handful of tests exercise real external binaries (e.g. Trimmomatic in
`test-io_run_trimmomatic.R`) and skip themselves via
`skip_if_not(nzchar(Sys.which(...)))` when the tool isn't installed —
don't be surprised if your local run shows fewer tests executed than CI's
count depends on what you have installed; that's expected, not a bug in
the test.

## Code conventions

- Internal (non-exported) functions are documented with roxygen2 and
  `@noRd` (full parameter docs, but no generated `.Rd` file / no public
  `?function` entry) — follow the same pattern for new internal helpers.
  Exported, user-facing functions (the `step_*()` functions, `run_pipeline()`,
  `load_config()`) get a full roxygen block without `@noRd`.
- Comments should explain *why*, not *what* — this codebase leans heavily
  on comments that record a non-obvious constraint, a bug a piece of code
  is guarding against, or a reason a simpler approach doesn't work. Avoid
  comments that just restate the code.
- After adding/changing a roxygen block, regenerate docs with
  `devtools::document("tbprism")` and commit the resulting `.Rd` changes
  alongside your code change.
- New source files go under `R/<topic>/` at the repo root (not directly
  into `tbprism/R/`) and get symlinked file-by-file into `tbprism/R/` —
  see existing files in `tbprism/R/` for the pattern. Symlinks must be
  **relative**, not absolute (an absolute symlink only works on the
  machine that created it — this broke the package build entirely until
  it was fixed once already).

## Setting up your environment

See the [README](README.md#requirements) and
[README](README.md#configuration) for installing R dependencies, the
external command-line tools, and configuring `dependencies/dirs.yml` /
environment variables for your machine. Most contribution friction is
environment setup (getting MTBseq/Kraken2/Snakemake installed and
version-pinned correctly), not the R code itself — CI does not have these
tools installed, so it only validates the package build/install and the
subset of tests that don't need them.
