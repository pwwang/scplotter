# Revision evidence benchmarks (scplotter v0.11.0, `a89a6cc`; chat evaluation v0.10.1, `21bf349`)

Scripts and results used for the *Cell Reports Methods* revision (Reviewer #1 comments 2-3 and
Reviewer #2 comment 2). Scaling and task-complexity benchmarks ran with `scplotter` 0.11.0
(`a89a6cc`), while the live `SCPlotterChat` evaluation (`run_chat_eval.R`) was executed on
`scplotter` 0.10.1 (`21bf349`). All runs used R 4.5.3 (x86_64-conda-linux-gnu, 32 CPU cores) with
`plotthis` 0.14.3, `Seurat` 6.0.0, `SeuratObject` 5.4.0, `hdf5r` 1.3.12,
`scRepertoire` 2.7.3, `Giotto` 4.2.3, `GiottoClass` 0.5.1, `tidyprompt` 0.5.0.

## Scripts

| Script | Purpose | Command |
|---|---|---|
| `run_scaling_benchmark.R` | Builds synthetic sparse Seurat/.h5ad/CCC/clonal fixtures under `<outdir>/fixtures`; measures wall-clock + peak RSS in isolated `Rscript --vanilla` subprocesses wrapped in `/usr/bin/time -v` (3 reps, 2 at 100k cells) for 10 Seurat/.h5ad plot tasks at 1k/10k/50k/100k cells, CCC sweeps (437/4k/20k rows), clonal sweeps (1k/10k/50k cells; 8/16 groups), and an 18-task simple/moderate/complex API suite. | `Rscript --vanilla benchmarks/revision/run_scaling_benchmark.R <outdir>` |
| `recheck_1k.R` | Warm-cache re-check of the 1000-cell tasks (the first benchmark block paid cold page-cache costs after fixture construction). | `Rscript --vanilla benchmarks/revision/recheck_1k.R <outdir>` |
| `run_chat_eval.R` | Live `SCPlotterChat` evaluation (run on `scplotter` 0.10.1): Reviewer #1's exact compound prompt, an explicit-label version, a 4-turn refinement chain, and graded simple/moderate/complex prompts (11/12 turns succeeded). Requires `OPENROUTER_API_KEY` in the environment or in a local `.env` (never commit the key). | `Rscript --vanilla benchmarks/revision/run_chat_eval.R <outdir>` |

`results/cold_load_21bf349.json` records the post-`ac1a413` cold namespace load (median 0.817 s
over 7 runs, startup 0.192 s, delta 0.625 s) against the committed pre-optimization baseline in
`benchmarks/baseline.json` (delta 4.171 s).

## Notes

- Fixtures are generated deterministically (seeds `20261228 + n_cells`) and are not committed.
- Timing excludes `library(scplotter)` and object loading (those run before the timed section);
  plot construction and drawing are timed separately.
- `results/scaling_1k_recheck.json` supersedes the 1,000-cell rows of
  `results/scaling_complexity_results.json` (medians replace 1.45 s with 1.25 s for
  `CellDimPlot` vector at 1k cells).
- Scaling and task-complexity results in `results/scaling_complexity_results.json` and
  `results/scaling_1k_recheck.json` are from `scplotter` 0.11.0. The live `SCPlotterChat`
  evaluation results (`results/chat_eval_results.json`) and the CosMx notebook validation
  (Table S2, panel E) were run on `scplotter` 0.10.1.
