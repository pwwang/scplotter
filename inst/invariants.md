# Implicit invariants — `scplotter`

Scope: This audit covers the package's central data-handling machinery: the clone selector language (`R/clone_selectors.R`), feature-statistics row/color preprocessing (`R/featurestatplot.R`), enrichment heatmap marking (`R/enrichmentplot.R`), cell-statistics fraction aggregation (`R/cellstatplot.R`), and clonal abundance preparation (`R/clonalutils.R`). These routines sit below all public plotting entry points and silently assume structural properties (row alignment, aggregation semantics, total logical masks, unique-group output) that are not stated as contracts in the man pages, yet wrong values propagate into plots, caches, and selector composition.

Status legend: **proven** = step-by-step argument from cited lines (plus tests where noted); **argued-only** = argued from cited lines and/or a bounded search, not a proof; **counterexample found** = minimized failing case saved as an `expect_failure` test in `tests/testthat/test-invariants.R`; **unverified** = not established.

| ID | Invariant | Location | Status | Opt-relevant | Evidence |
|---|---|---|---|---|---|
| INV-1 | `and()`/`or()` on logical vectors implement elementwise three-valued logic and accept vectors containing `NA` | `R/clone_selectors.R:852-937` | counterexample found | Yes — type dispatch branch and NA masking determine selector composition | Counterexample: `and(c(TRUE, NA), c(FALSE, NA))` returns `c(TRUE, NA)` instead of `c(FALSE, NA)`, and mixed `NA`/non-`NA` logicals error, because `type_of` classifies any `anyNA` vector as `"id"` (`R/clone_selectors.R:853-861`, `900-908`); Test `INV-1 and()/or() follow Kleene logic for logical vectors with NA`. |
| INV-2 | `pos_only` keeps exactly cells satisfying `> 0` over the features and never invents rows, including when values are `NA` | `R/featurestatplot.R:40-46` | counterexample found | Yes — row filtering precedes shrinking/pivoting and fixes the cell set | Counterexample: `data.frame(Sample=c("A","A","A"), f1=c(1,NA,0))` with `pos_only="any"` yields two rows (one phantom all-`NA` row), because `NA` in `rowSums(... > 0)` indexes as an `NA` row (lines 42-45); Test `INV-2 pos_only does not turn NA feature values into rows`. |
| INV-3 | `output = "logical"` selectors return a total `TRUE`/`FALSE` vector (no `NA`) even when `within` excludes some rows from the selection pool | `R/clone_selectors.R:49-56, 92-98, 173-179` | counterexample found | Yes — logical masks feed `and`/`or` and downstream row filtering | Counterexample: `top(1, data=df, id="CTaa", in_form="long", within=group=="X", output="logical")` returns `c(TRUE, TRUE, NA)` for clone `B` outside `within`, since `.return_what` returns `.indicator` directly (lines 55-56) and the `left_join` at line 92 leaves unmatched rows as `NA`; Test `INV-3 logical clone selector output is total under within`. |
| INV-4 | Long-form selectors aggregate abundance as `sum(count)` when both `count` and `fraction` columns are present instead of counting rows | `R/clone_selectors.R:72-81, 129-138` | proven | Yes — reuses canonical count column rather than recomputing row counts | Argument: lines 73-76 and 130-133 test for both `count` and `fraction` and `summarise(.n = sum(count))`; else `summarise(.n = n())`. Ranking/selection then uses `.n` (lines 83-90 for `.top_long`, 152-163 for `.sel_long`). Passing test `INV-4 long-form selectors sum count when count/fraction columns exist`. |
| INV-5 | Per-row selector outputs (`id`/`logical`) are positionally aligned with the input rows and preserve input ordering, for both long and wide forms | `R/clone_selectors.R:49-62, 104-118, 185-211` | counterexample found | Yes — row-aligned vectors are what `dplyr::mutate` and cached selection results rely on | Counterexample: `.top_wide` arranges `data` by `order` (lines 109-111) before setting `.indicator` (line 113) and never joins back to the original row order, so `top(1, group_by="grp", data=wide_df, id="CloneID", in_form="wide", order="desc(X)", output="id")` returns `c("B","C",NA,NA)` instead of `c(NA,"B","C",NA)`; Test `INV-5 clone selectors preserve input rows and ordering`. |
| INV-6 | In `EnrichmentPlot` heatmaps with `sig_metric != fill_metric`, a cell's cutoff mark is decided by the mean of its rows' transformed significance metric (`NA` if all rows `NA`), keyed by row/column names | `R/enrichmentplot.R:645-676` | proven | Yes — duplicate-cell aggregation defines the mark matrix and label lookup | Argument: `.sig_metric` is transformed (`-log10` for p-metrics) at lines 587-591 and threshold at line 483; lines 649-666 group by united `.col`/`.row` keys, `summarise` takes `mean(..., na.rm=TRUE)` unless all `NA`, and pivots to a named matrix; lines 667-676 look up `sig_mat[rname, cname]` by name and test `> sig_cutoff`. Passing test `INV-6 EnrichmentPlot heatmap marks aggregate significance by nanmean`. |
| INV-7 | `CellStatPlot` computes `.frac` from the aggregated `.n` values so fractions sum to 1 per denominator (split/facet/group or ident) and are identical under `swap` | `R/cellstatplot.R:580-708` | proven | Yes — fraction denominators drive every composition plot and are cacheable per subset | Argument: `.n` is evaluated from `agg` and `.frac = .n / sum(.n)` inside groupings that include `split_by`/`facet_by`/`group_by` or `ident` (lines 582-593, 620-692); `swap` is only consulted after the data are built, in the plotting dispatch (e.g. lines 696-708). Passing test `INV-7 CellStatPlot fractions normalize aggregated values and ignore swap`. |
| INV-8 | `clonal_size_data` returns a canonical long table: one row per `CloneID` x grouping combination, only positive counts, fractions summing to 1 within each group after merging samples, with requested factor level order | `R/clonalutils.R:108-194` | proven | Yes — downstream clonal plots summarise and join this table assuming its key uniqueness | Argument: list samples are merged by `.group` before counting (lines 132-143); pair tables compute `count` and `fraction = count / sum(count)` per group (lines 158-181); `distinct(CloneID, .group, .keep_all=TRUE)` (line 182), `separate` restores grouping columns (line 183), `filter(count > 0)` (line 184), and lines 187-191 restore `order` levels. Passing test `INV-8 clonal_size_data yields unique groups summing to one`. |

## Details
### INV-1
- Invariant: `and()`/`or()` on logical vectors implement elementwise three-valued logic and accept vectors containing `NA`
- Location: `R/clone_selectors.R:852-937`
- Status: **counterexample found**
- Optimization relevance: Yes — type dispatch branch and NA masking determine selector composition
- Evidence: Counterexample: `and(c(TRUE, NA), c(FALSE, NA))` returns `c(TRUE, NA)` instead of `c(FALSE, NA)`, and mixed `NA`/non-`NA` logicals error, because `type_of` classifies any `anyNA` vector as `"id"` (`R/clone_selectors.R:853-861`, `900-908`); Test `INV-1 and()/or() follow Kleene logic for logical vectors with NA`. Because `type_of` only inspects `is.character(o) || anyNA(o)` before `is.logical(o)`, a logical vector containing `NA` is routed to the id branch (lines 870-894 / 917-936), whose `is.na(x) | is.na(y)` mask treats `FALSE` as capped by `NA` in `and` (and `TRUE` capped by `NA` in `or`), yielding wrong values; a logical with `NA` combined with a plain logical is rejected as a type mismatch.

### INV-2
- Invariant: `pos_only` keeps exactly cells satisfying `> 0` over the features and never invents rows, including when values are `NA`
- Location: `R/featurestatplot.R:40-46`
- Status: **counterexample found**
- Optimization relevance: Yes — row filtering precedes shrinking/pivoting and fixes the cell set
- Evidence: Counterexample: `data.frame(Sample=c("A","A","A"), f1=c(1,NA,0))` with `pos_only="any"` yields two rows (one phantom all-`NA` row), because `NA` in `rowSums(... > 0)` indexes as an `NA` row (lines 42-45); Test `INV-2 pos_only does not turn NA feature values into rows`. `rowSums(data[, unlisted_features] > 0)` produces `NA` for any row containing an `NA` feature, base logical indexing with an `NA` index includes a row of `NA`s, and `.feature_stat_plot` does not filter finite values before subsetting (unlike the `center_zero` block at lines 87-93).

### INV-3
- Invariant: `output = "logical"` selectors return a total `TRUE`/`FALSE` vector (no `NA`) even when `within` excludes some rows from the selection pool
- Location: `R/clone_selectors.R:49-56, 92-98, 173-179`
- Status: **counterexample found**
- Optimization relevance: Yes — logical masks feed `and`/`or` and downstream row filtering
- Evidence: Counterexample: `top(1, data=df, id="CTaa", in_form="long", within=group=="X", output="logical")` returns `c(TRUE, TRUE, NA)` for clone `B` outside `within`, since `.return_what` returns `.indicator` directly (lines 55-56) and the `left_join` at line 92 leaves unmatched rows as `NA`; Test `INV-3 logical clone selector output is total under within`. The same pattern appears in `.sel_long` at lines 173-179; only `output = "data"` (line 59) implicitly drops `NA` through `filter()`.

### INV-4
- Invariant: Long-form selectors aggregate abundance as `sum(count)` when both `count` and `fraction` columns are present instead of counting rows
- Location: `R/clone_selectors.R:72-81, 129-138`
- Status: **proven**
- Optimization relevance: Yes — reuses canonical count column rather than recomputing row counts
- Evidence: Argument: lines 73-76 and 130-133 test for both `count` and `fraction` and `summarise(.n = sum(count))`; else `summarise(.n = n())`. Ranking/selection then uses `.n` (lines 83-90 for `.top_long`, 152-163 for `.sel_long`). Passing test `INV-4 long-form selectors sum count when count/fraction columns exist`.

### INV-5
- Invariant: Per-row selector outputs (`id`/`logical`) are positionally aligned with the input rows and preserve input ordering, for both long and wide forms
- Location: `R/clone_selectors.R:49-62, 104-118, 185-211`
- Status: **counterexample found**
- Optimization relevance: Yes — row-aligned vectors are what `dplyr::mutate` and cached selection results rely on
- Evidence: Counterexample: `.top_wide` arranges `data` by `order` (lines 109-111) before setting `.indicator` (line 113) and never joins back to the original row order, so `top(1, group_by="grp", data=wide_df, id="CloneID", in_form="wide", order="desc(X)", output="id")` returns `c("B","C",NA,NA)` instead of `c(NA,"B","C",NA)`; Test `INV-5 clone selectors preserve input rows and ordering`. In contrast, `.top_long` joins back to `data` by keys at line 92 and `.sel_wide` joins `out2` back to `out` at lines 198-204 (tested in the same test for non-`top_wide` paths), so the violation is specific to ordered wide `top()`.

### INV-6
- Invariant: In `EnrichmentPlot` heatmaps with `sig_metric != fill_metric`, a cell's cutoff mark is decided by the mean of its rows' transformed significance metric (`NA` if all rows `NA`), keyed by row/column names
- Location: `R/enrichmentplot.R:645-676`
- Status: **proven**
- Optimization relevance: Yes — duplicate-cell aggregation defines the mark matrix and label lookup
- Evidence: Argument: `.sig_metric` is transformed (`-log10` for p-metrics) at lines 587-591 and threshold at line 483; lines 649-666 group by united `.col`/`.row` keys, `summarise` takes `mean(..., na.rm=TRUE)` unless all `NA`, and pivots to a named matrix; lines 667-676 look up `sig_mat[rname, cname]` by name and test `> sig_cutoff`. Passing test `INV-6 EnrichmentPlot heatmap marks aggregate significance by nanmean`.

### INV-7
- Invariant: `CellStatPlot` computes `.frac` from the aggregated `.n` values so fractions sum to 1 per denominator (split/facet/group or ident) and are identical under `swap`
- Location: `R/cellstatplot.R:580-708`
- Status: **proven**
- Optimization relevance: Yes — fraction denominators drive every composition plot and are cacheable per subset
- Evidence: Argument: `.n` is evaluated from `agg` and `.frac = .n / sum(.n)` inside groupings that include `split_by`/`facet_by`/`group_by` or `ident` (lines 582-593, 620-692); `swap` is only consulted after the data are built, in the plotting dispatch (e.g. lines 696-708). Passing test `INV-7 CellStatPlot fractions normalize aggregated values and ignore swap`.

### INV-8
- Invariant: `clonal_size_data` returns a canonical long table: one row per `CloneID` x grouping combination, only positive counts, fractions summing to 1 within each group after merging samples, with requested factor level order
- Location: `R/clonalutils.R:108-194`
- Status: **proven**
- Optimization relevance: Yes — downstream clonal plots summarise and join this table assuming its key uniqueness
- Evidence: Argument: list samples are merged by `.group` before counting (lines 132-143); pair tables compute `count` and `fraction = count / sum(count)` per group (lines 158-181); `distinct(CloneID, .group, .keep_all=TRUE)` (line 182), `separate` restores grouping columns (line 183), `filter(count > 0)` (line 184), and lines 187-191 restore `order` levels. Passing test `INV-8 clonal_size_data yields unique groups summing to one`.
