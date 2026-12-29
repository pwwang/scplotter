# Visualize gene set enrichment and over-representation analysis results

Gene set enrichment analysis identifies biological pathways, gene
ontologies, or functional categories that are statistically
over-represented among a list of genes of interest (e.g., differentially
expressed genes from a single-cell RNA-seq experiment). Rather than
interpreting individual genes in isolation, enrichment analysis places
gene-level results into a broader biological context, revealing which
processes, functions, or diseases are perturbed.

`EnrichmentPlot` generates publication-quality visualizations for
enrichment results across eight distinct plot types, each suited to a
different analytical perspective:

- **bar** — Horizontal bar chart of the top enriched terms, ordered by
  significance. Best for a quick overview or when showing a small number
  of terms.

- **dot** — Dot plot where x-axis shows a continuous metric (default:
  `GeneRatio`), dot size reflects gene count, and dot color reflects
  significance. Ideal for comparing terms along two dimensions
  simultaneously.

- **lollipop** — Lollipop chart combining dot and bar aesthetics.
  Similar to the dot plot but with stems emphasizing the ranking.

- **comparison** — Side-by-side dot plot comparing enrichment across
  groups (e.g., cell types, conditions). Requires `group_by`.

- **network** — Network visualization where nodes are enriched terms and
  edges represent overlapping gene sets. Reveals functional modules and
  redundant terms.

- **enrichmap** — Enrichment map similar to the network plot but
  optimized for large term sets (default `top_term = 100`). Nodes are
  terms and edges represent gene overlap.

- **wordcloud** — Word cloud where term size reflects significance. Can
  display either enrichment terms (`word_type = "term"`) or individual
  gene symbols (`word_type = "feature"`).

- **heatmap** — Heatmap of enrichment significance across groups
  (`group_by` is mapped to columns). Useful for comparing enrichment
  patterns across multiple conditions or cell types.

The function auto-detects the input data format (clusterProfiler or
enrichR) and delegates visualization to the appropriate plotthis
plotting function.

## Usage

``` r
EnrichmentPlot(
  data,
  top_term = NULL,
  plot_type = c("bar", "dot", "lollipop", "network", "enrichmap", "wordcloud",
    "comparison", "heatmap"),
  x_by = NULL,
  size_by = NULL,
  fill_cutoff_name = NULL,
  fill_name = NULL,
  values_fill = 0,
  character_width = 50,
  expand = NULL,
  word_type = c("term", "feature"),
  split_by = NULL,
  split_by_sep = "_",
  facet_by = NULL,
  facet_scales = NULL,
  group_by = NULL,
  group_by_sep = "_",
  metric = "p.adjust",
  cutoff = NULL,
  sig_metric = NULL,
  order_by = NULL,
  select = NULL,
  palette = "Spectral",
  xlab = NULL,
  ylab = NULL,
  ...
)
```

## Arguments

- data:

  A data frame with enrichment results. Must be the output of a
  clusterProfiler function (`enrichGO`, `enrichKEGG`, `enrichPathway`,
  `enrichWP`, etc.) or an enrichR result processed through
  [`plotthis::prepare_enrichr_result()`](https://pwwang.github.io/plotthis/reference/prepare_enrichr_result.html).
  The function auto-detects the format based on column names.

- top_term:

  Integer. Number of rows to keep per combination of `split_by`,
  `group_by`, and `facet_by` levels, after ordering by `order_by`.
  Default: `6` for all plot types except `"enrichmap"` which defaults to
  `100`. Ignored with a warning when `select` is supplied. See the *Term
  ordering and selection* section.

- plot_type:

  Character. The type of plot to generate. One of: `"bar"`, `"dot"`,
  `"lollipop"`, `"network"`, `"enrichmap"`, `"wordcloud"`,
  `"comparison"`, or `"heatmap"`. See the Description section for
  guidance on choosing a plot type. Default: `"bar"`.

- x_by:

  Character. Column name(s) to use for the x-axis. Works only for
  `"dot"` and `"lollipop"` plot types. Default: `NULL` (defaults to
  `"GeneRatio"` internally).

- size_by:

  Character. Column name(s) to map to point size. Works only for
  `"comparison"`, `"dot"`, and `"lollipop"` plot types. Default: `NULL`
  (defaults to `"GeneRatio"` for comparison, `"Count"` for dot and
  lollipop).

- fill_cutoff_name:

  Character. Legend label for terms that exceed the `cutoff` (shown in
  gray). Applies to `"comparison"`, `"dot"`, and `"lollipop"` plot
  types. Default: `NULL` (defaults to `"Non-significant"` when `cutoff`
  is set).

- fill_name:

  Character. Legend title for the fill color scale (the coloring
  metric). Applies to `"comparison"`, `"dot"`, and `"lollipop"` plot
  types. Default: `NULL` (auto-generated from `metric`, e.g.
  `"-log10(p.adjust)"` or `"zScore"`).

- values_fill:

  Numeric. The fill value for missing entries in the heatmap matrix.
  Used only for `"heatmap"` plot type. Default: `0`.

- character_width:

  Integer. Maximum character width for term descriptions before
  line-wrapping. Applies to all plot types; for `"heatmap"` the wrapping
  is deferred to the Heatmap function. Default: `50`.

- expand:

  Numeric vector of length 1, 2, or 4. Axis expansion factors passed to
  [`plotthis::BarPlot()`](https://pwwang.github.io/plotthis/reference/barplot.html).
  Used only for `"bar"` plot type. Default: `NULL` (defaults to
  `c(0.1, 0.6, 0, 0.6)`).

- word_type:

  Character. What to display in the wordcloud. One of `"term"`
  (enrichment term descriptions) or `"feature"` (gene symbols from the
  enriched gene list). Used only for `"wordcloud"` plot type. Default:
  `"term"`.

- split_by:

  Character vector. Column name(s) in `data` to split the data and
  generate separate plots for each unique value. Multiple columns are
  concatenated with `split_by_sep`. Default: `NULL`.

- split_by_sep:

  Character. Separator used when concatenating multiple `split_by`
  columns. Default: `"_"`.

- facet_by:

  Character vector. Column name(s) in `data` to use for faceting
  (generating sub-panels within each plot). Default: `NULL`.

- facet_scales:

  Character. Facet scale behavior — `"fixed"` (same scales), `"free"`,
  `"free_x"`, or `"free_y"`. Default: `NULL` (defaults to `"free_y"` for
  bar, dot, lollipop, and comparison plots).

- group_by:

  Character vector. Column name(s) in `data` to group terms. Behavior
  depends on `plot_type`:

  - `"comparison"` — Groups are shown as x-axis categories in a dot plot
    comparing enrichment across groups. Required for this type.

  - `"heatmap"` — Groups are used as the columns of the heatmap (mapped
    to `columns_by` in
    [`plotthis::Heatmap()`](https://pwwang.github.io/plotthis/reference/Heatmap.html)).

  - All other types — `group_by` is not supported and will raise an
    error. Use `facet_by` or `split_by` instead.

  Multiple columns are concatenated with `group_by_sep`. Default:
  `NULL`.

- group_by_sep:

  Character. Separator used when concatenating multiple `group_by`
  columns. Used only for `"comparison"` plot type. Default: `"_"`.

- metric:

  Character. The column name in `data` to use for coloring terms.
  `"p.adjust"` (default), `"pvalue"`, and `"qvalue"` are transformed
  with \\-log\_{10}\\ so that more significant terms have higher values;
  other columns are used as-is. Use `sig_metric` to mark by a different
  significance column. The deprecated two-column form
  `"color:significance"` (e.g. `"zScore:p.adjust"`) still works but
  warns; use `metric = "zScore", sig_metric = "p.adjust"` instead. A
  single column without `sig_metric` is shorthand for
  `"column:p.adjust"` (the significance column is resolved as described
  for `sig_metric`). See the *Metric transformation* section.

- cutoff:

  Numeric. A significance threshold applied to the significance metric
  (`sig_metric`). It **marks** cells and never changes which rows are
  displayed; filtering is the job of `select`, `top_term`, and
  `.term_rank`. Default: `NULL` (no marking). The mark depends on
  `plot_type`:

  - `"bar"` — Adds a vertical dashed line at the transformed cutoff
    (e.g., \\-log\_{10}(0.05)\\). No line is drawn when the significance
    metric differs from the coloring metric, since it would sit on a
    different scale.

  - `"dot"`, `"lollipop"`, `"comparison"` — Terms that fail the cutoff
    are colored gray with the legend label from `fill_cutoff_name`,
    while fill color still follows the coloring metric.

  - `"heatmap"` — Adds asterisk (`*`) labels to cells whose significance
    metric passes the cutoff, plus a legend entry labelled
    `"<significance metric> < <cutoff>"` (legend title from
    `label_name`, default `"Significance"`).

  - `"network"`, `"enrichmap"`, `"wordcloud"` — Not supported: these
    plots draw no cell to mark, so a non-`NULL` `cutoff` raises an
    error.

  The displayed rows are identical to the same call with
  `cutoff = NULL`: a term that fails the cutoff everywhere is still
  plotted, just without a mark. Use `select` (e.g.,
  `select = ".term_rank <= 10"`), `top_term`, or `order_by` to choose
  which terms are shown.

- sig_metric:

  Character. The significance column used by `cutoff`. This is the
  supported alternative to the deprecated `"color:significance"` form of
  `metric`, and it wins when both are given. When `NULL`, a `":column"`
  suffix on `metric` is used (with a deprecation warning); otherwise the
  function picks the first of `p.adjust`, `Adjusted.P.value`, `qvalue`,
  `pvalue` and `P.value` that the data has (falling back to the coloring
  metric). It also provides the default `order_by`. This makes a single
  metric behave like `"column:p.adjust"` for both clusterProfiler and
  enrichR input. Default: `NULL`.

- order_by:

  Character. Comma-separated
  [`dplyr::arrange()`](https://dplyr.tidyverse.org/reference/arrange.html)
  expressions used to rank rows before selection. A bare p-value column
  (`pvalue`, `p.adjust`, `qvalue`), enrichR's
  `P.value`/`Adjusted.P.value`, or `Rank` is ordered ascending, any
  other bare column descending; explicit expressions such as
  `"desc(zScore)"` are used as-is. The fill metric (descending) and
  `Description` (ascending) are appended as tie-breakers when not
  already named. Default: `NULL`, which uses the detected significance
  column (`sig_metric`).

- select:

  Character. A row-level predicate evaluated with
  [`dplyr::filter()`](https://dplyr.tidyverse.org/reference/filter.html)
  after ordering, per `split_by`/`group_by`/`facet_by` group. It may
  reference any column plus
  [`row_number()`](https://dplyr.tidyverse.org/reference/row_number.html),
  [`n()`](https://dplyr.tidyverse.org/reference/context.html),
  `.row_number`, `.n_rows`, and `.term_rank`. For example,
  `"row_number() <= 2"` keeps two rows per group, `".row_number <= 2"`
  keeps two rows overall, and `".term_rank <= 10"` keeps the 10 best
  terms with all of their rows. Conditions are applied to the same rows,
  so a second condition does not renumber after the first. When
  supplied, it replaces `top_term`. Default: `NULL`.

- palette:

  Character. Color palette name for the fill scale. See
  [`plotthis::show_palettes()`](https://pwwang.github.io/plotthis/reference/show_palettes.html)
  for available palettes. Default: `"Spectral"`.

- xlab:

  Character. Custom x-axis label. Default: `NULL` (auto-generated based
  on plot type and `x_by`/`metric`).

- ylab:

  Character. Custom y-axis label. Default: `NULL` (auto-generated based
  on plot type).

- ...:

  Additional arguments passed to the underlying plotthis plotting
  function, determined by `plot_type`:

  `"bar"`

  :   [`plotthis::BarPlot()`](https://pwwang.github.io/plotthis/reference/barplot.html)

  `"dot"`

  :   [`plotthis::DotPlot()`](https://pwwang.github.io/plotthis/reference/dotplot.html)

  `"lollipop"`

  :   [`plotthis::LollipopPlot()`](https://pwwang.github.io/plotthis/reference/dotplot.html)

  `"network"`

  :   [`plotthis::EnrichNetwork()`](https://pwwang.github.io/plotthis/reference/enrichmap1.html)

  `"enrichmap"`

  :   [`plotthis::EnrichMap()`](https://pwwang.github.io/plotthis/reference/enrichmap1.html)

  `"wordcloud"`

  :   [`plotthis::WordCloudPlot()`](https://pwwang.github.io/plotthis/reference/WordCloudPlot.html)

  `"comparison"`

  :   [`plotthis::DotPlot()`](https://pwwang.github.io/plotthis/reference/dotplot.html)

  `"heatmap"`

  :   [`plotthis::Heatmap()`](https://pwwang.github.io/plotthis/reference/Heatmap.html)

## Value

A ggplot object (or a `patchwork` object when `split_by` generates
multiple plots and `combine = TRUE`), or a list of ggplot objects if
`combine = FALSE`. The specific return type depends on the underlying
plotthis function dispatched by `plot_type`.

## Note

- The function auto-detects clusterProfiler vs enrichR input format. For
  enrichR input, it must contain `P.value` and `Adjusted.P.value`
  columns. If your enrichR results came from a different pipeline,
  pre-process them with
  [`plotthis::prepare_enrichr_result()`](https://pwwang.github.io/plotthis/reference/prepare_enrichr_result.html).

- The `cutoff` parameter only **marks** cells; it never changes which
  rows are displayed. To choose which rows or terms are displayed, use
  `select`, `top_term`, or `.term_rank`.

- The package-supplied columns `.row_number`, `.n_rows`, and
  `.term_rank` are added to `data` for `select`. Any columns with those
  names already in `data` are overwritten.

- `GeneRatio` strings (e.g., `"38/225"`) and `BgRatio` strings are
  automatically converted to numeric values by dividing the numerator by
  the denominator.

- When using `group_by` with `plot_type = "comparison"`, `size_by`
  defaults to `"GeneRatio"` and each group's terms are shown
  side-by-side. For `plot_type = "heatmap"`, `group_by` becomes the
  heatmap columns.

- `group_by` is not supported for `"bar"`, `"dot"`, `"lollipop"`,
  `"network"`, `"enrichmap"`, and `"wordcloud"` — use `facet_by` or
  `split_by` to separate groups for those types.

- For `plot_type = "wordcloud"` with `word_type = "feature"`, individual
  gene symbols are extracted from the `geneID` column. Gene-level
  significance scores are aggregated by summing \\-log\_{10}(p)\\
  values.

## Input data formats

The function auto-detects the input format by checking for
characteristic column names:

- **clusterProfiler** (`enrichGO`, `enrichKEGG`, `enrichPathway`, etc.)
  — recognized by the presence of `pvalue`, `p.adjust`, and `qvalue`
  columns.

- **enrichR** (web-based enrichment tool) — recognized by the presence
  of `P.value` and `Adjusted.P.value` columns. enrichR results are
  automatically converted to clusterProfiler-compatible format via
  plotthis's `prepare_enrichr_result()`.

If neither format is detected, the function stops with an error.

## Metric transformation

When a metric column is a p-value column (`pvalue`, `p.adjust`, or
`qvalue`), the function applies a \\-log\_{10}\\ transformation so that
more significant terms have higher values on the plot. The transformed
metric is stored internally as `.metric`. Other columns are used as-is.

`metric` is the supported way to give the coloring column, with
`sig_metric` naming the significance column. For example,
`metric = "zScore", sig_metric = "p.adjust"` colors cells by raw
`zScore` and marks the ones with `p.adjust < cutoff`; both columns are
transformed independently. A single metric without `sig_metric` behaves
like `"column:p.adjust"` (see `sig_metric`). The older
`metric = "color_column:significance_column"` form (e.g.
`"zScore:p.adjust"`) still works, but it is deprecated and emits a
warning. Row selection is governed by `order_by`, not by `metric`.

For "bar", "dot", "lollipop", "comparison", and "heatmap" plot types,
`GeneRatio` (stored as strings like `"38/225"`) and `BgRatio` are
automatically converted to numeric ratios.

## Term ordering and selection

Rows are ranked once, before any selection, by `order_by`, which
defaults to the detected significance column (`sig_metric`): a
comma-separated list of
[`dplyr::arrange()`](https://dplyr.tidyverse.org/reference/arrange.html)
expressions. A bare column name is ordered ascending when it is a
p-value column (`pvalue`, `p.adjust`, `qvalue`), enrichR's
`P.value`/`Adjusted.P.value`, or `Rank`, and descending otherwise; wrap
it in [`desc()`](https://dplyr.tidyverse.org/reference/desc.html) (or
use any other expression
[`arrange()`](https://dplyr.tidyverse.org/reference/arrange.html)
accepts) to control the direction explicitly. So
`metric = "zScore", sig_metric = "qvalue"` ranks rows by `qvalue` unless
`order_by` says otherwise. Two deterministic tie-breakers are appended
when the user did not name them: the fill metric (descending) and
`Description` (ascending). This makes
[`row_number()`](https://dplyr.tidyverse.org/reference/row_number.html)
stable.

Selection then happens in one of two ways:

1.  `select`, if given, keeps the rows where the predicate is `TRUE`. It
    replaces `top_term`.

2.  Otherwise `top_term` keeps the first `top_term` rows.

The predicate in `select` is evaluated per group, where a group is one
combination of `split_by`, `group_by`, and `facet_by` levels. Inside it,
[`row_number()`](https://dplyr.tidyverse.org/reference/row_number.html)
counts rows within the group and
[`n()`](https://dplyr.tidyverse.org/reference/context.html) is the group
size. The package-supplied columns `.row_number` and `.n_rows` count
across the whole table instead, so `select = ".row_number <= 2"` keeps
two rows overall while `select = "row_number() <= 2"` keeps two rows per
group. The package-supplied column `.term_rank` ranks each term
(`Description`) once, on the incoming data before any selection: one
rank per distinct term, by that term's best `sig_metric` value anywhere
in the table (smallest first for p-value columns, largest first
otherwise), with ties broken by `Description` ascending. It is therefore
the rank among the incoming terms, not among the rows that survive
`select` — no single-pass predicate can rank the survivors.
`select = ".term_rank <= 10"` keeps the 10 best terms with every row of
each kept.

Conditions in one predicate all see the same pre-filter rows and
intersect; a second condition does not renumber after the first. For
example, `select = ".term_rank <= 10 & row_number() <= 3"` keeps the
first three rows of each group for the top 10 terms.

There are four ways to select terms, from narrowest to broadest scope:

- `top_term` — the first N **rows** in each
  `split_by`/`group_by`/`facet_by` group.

- `select` — a predicate over the same grouped rows.

- `.row_number`/`.n_rows` — the same predicate, counted across the whole
  table, to select rows overall.

- `.term_rank` — the same predicate, ranking **terms** overall and
  keeping every row of each selected term.

A row is one term in one group, so `top_term = 10` and
`select = ".term_rank <= 10"` count different things when terms occur in
several groups.

`cutoff` marks cells and never changes which rows are displayed; row and
term selection is the job of `order_by`, `select`, and `top_term` (see
`cutoff`).

## See also

[`plotthis::BarPlot()`](https://pwwang.github.io/plotthis/reference/barplot.html),
[`plotthis::DotPlot()`](https://pwwang.github.io/plotthis/reference/dotplot.html),
[`plotthis::LollipopPlot()`](https://pwwang.github.io/plotthis/reference/dotplot.html),
[`plotthis::EnrichNetwork()`](https://pwwang.github.io/plotthis/reference/enrichmap1.html),
[`plotthis::EnrichMap()`](https://pwwang.github.io/plotthis/reference/enrichmap1.html),
[`plotthis::WordCloudPlot()`](https://pwwang.github.io/plotthis/reference/WordCloudPlot.html),
[`plotthis::Heatmap()`](https://pwwang.github.io/plotthis/reference/Heatmap.html),
[`plotthis::show_palettes()`](https://pwwang.github.io/plotthis/reference/show_palettes.html)

## Examples

``` r
# \donttest{
set.seed(8525)
data(enrich_example, package = "plotthis")
enrich_example$Group <- sample(LETTERS[1:3], nrow(enrich_example), replace = TRUE)
data(enrich_multidb_example, package = "plotthis")

EnrichmentPlot(enrich_example)

EnrichmentPlot(enrich_example, cutoff = 0.05)

EnrichmentPlot(enrich_example, palette = "Paired")


enrich_example$Description <- enrich_example$ID
EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group",
 show_row_names = TRUE, show_column_names = TRUE, cutoff = 0.05)


# Color by zScore, and mark the cells whose p.adjust passes the cutoff
EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group",
 metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05)

EnrichmentPlot(enrich_example, plot_type = "dot",
 metric = "zScore", sig_metric = "p.adjust", cutoff = 1e-9)


# Rows are ranked by the significance column unless `order_by` says otherwise
EnrichmentPlot(enrich_example, plot_type = "bar", top_term = 10,
 order_by = "desc(zScore)")


# `select` is a predicate over the ranked rows. `row_number()` counts within
# each group and `n()` is the group size
EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group",
 select = "row_number() <= 2")

EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group",
 select = "row_number() <= 0.5 * n()")


# `.row_number` counts across the whole table instead of per group
EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group",
 select = ".row_number <= 10")


# `.term_rank` keeps the N best terms together with all of their cells
EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group",
 select = ".term_rank <= 5")


# `cutoff` only marks cells: it never removes rows, even when nothing passes
EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group",
 metric = "zScore", sig_metric = "p.adjust", cutoff = 1e-9)


# Multiple databases#'
EnrichmentPlot(enrich_multidb_example, facet_by = "Database", facet_nrow = 2)


enrich_example$Group <- sample(c("A", "B"), nrow(enrich_example), replace = TRUE)
EnrichmentPlot(enrich_example, plot_type = "comparison", group_by = "Group")

EnrichmentPlot(enrich_example, plot_type = "dot", top_term = 10)

EnrichmentPlot(enrich_example, plot_type = "lollipop", top_term = 10)

EnrichmentPlot(enrich_example, plot_type = "network")

EnrichmentPlot(enrich_example, plot_type = "enrichmap")

EnrichmentPlot(enrich_example, plot_type = "wordcloud")

# Wordcloud with feature
EnrichmentPlot(enrich_example, plot_type = "wordcloud", word_type = "feature")

# }
```
