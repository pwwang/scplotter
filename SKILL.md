# scplotter

`scplotter` 0.10.1 (R \>= 4.5.0, GPL-3.0;
<https://github.com/pwwang/scplotter>, docs
<https://pwwang.github.io/scplotter/>) creates publication-quality plots
for single-cell RNA-seq, TCR/BCR repertoires, spatial transcriptomics,
cell-cell communication, and enrichment analyses.

Plot functions extract embeddings, metadata, and expression from
`Seurat`, `giotto`, `.h5ad` (`H5File` or path), or `data.frame` objects,
then delegate rendering to
[`plotthis`](https://github.com/pwwang/plotthis). Styling arguments
(`palette`, `palcolor`, `theme`, `theme_args`, `legend.position`,
`legend.direction`, `title`, `subtitle`, `xlab`, `ylab`, `split_by`,
`facet_by`, `combine`, `nrow`, `ncol`, …) are forwarded through `...` to
the underlying plotthis function. Every function returns a `ggplot`
object (or a list when `combine = FALSE`), so plots can be printed,
saved with
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html),
or combined with `patchwork`.

## When to use this skill

Trigger cues / typical requests:

- “Plot a UMAP of my Seurat object colored by cell type” / “highlight
  the Beta cells” / “make a t-SNE” -\> `CellDimPlot`
- “What fraction of each cell type is in each condition?” / “stacked
  bar, pie, ring, sankey, circos, heatmap of cell counts” -\>
  `CellStatPlot`
- “Violin / box / bar / ridge / dot / heatmap of marker-gene or metadata
  values per cluster” -\> `FeatureStatPlot`
- “RNA velocity arrows / grid / stream plot” -\> `CellVelocityPlot` (or
  `CellDimPlot(velocity = ...)`)
- “How do clusters split or merge across clustering resolutions?” -\>
  `ClustreePlot`
- “Volcano / jitter / heatmap plot of `FindMarkers` output” -\>
  `MarkersPlot`
- “GO/KEGG/Enrichr enrichment bar, dot, lollipop, network, wordcloud,
  heatmap” -\> `EnrichmentPlot`
- “GSEA running-score plot / GSEA summary table” -\> `GSEAPlot`,
  `GSEASummaryPlot`
- “Cell-cell communication (ligand-receptor) dot, heatmap, network,
  chord, sankey” -\> `CCCPlot`
- “Plot cell types / gene expression on Visium, VisiumHD, Xenium, CosMx
  (or Giotto) tissue coordinates” -\> `SpatDimPlot`, `SpatFeaturePlot`
- “TCR/BCR clonal abundance, diversity, overlap, gene usage, CDR3
  length, k-mer, rarefaction, top clones” -\> `Clonal*Plot` functions
  plus the clone selector DSL
- “Ask an LLM to pick and run the right plot from a natural-language
  prompt” -\> `SCPlotterChat`

Use scplotter for **visualization only**. Run the underlying analysis
first (Seurat for DE/clustering, scRepertoire for clonal calls,
clusterProfiler/enrichR for enrichment, LIANA/CellPhoneDB for CCC) and
pass its result to scplotter.

## Installation

``` r
# GitHub. Installs Imports; the Remotes: field pulls plotthis, scRepertoire,
# immApex, GiottoClass, GiottoData and tidyprompt from their GitHub repos.
remotes::install_github("pwwang/scplotter")

# metap is only in Suggests, but is required at runtime by:
#   - CCCPlot(method = "aggregation") when the data has a specificity column
#     (e.g. cellphonedb_res$cellphone_pvals)
#   - MarkersPlot heatmap summaries that combine duplicated p-values (Fisher's method)
# metap imports mutoss, which imports multtest from Bioconductor:
BiocManager::install(c("multtest", "metap"))
```

``` bash
# conda package (bundles metap, plotthis, scRepertoire, tidyprompt)
conda install pwwang::r-scplotter
```

Optional packages declared in `Suggests` (loaded only when that plot
path is used; install if a call fails with a missing-package error):

| Package | Needed for |
|----|----|
| `metap` | `CCCPlot` aggregation-mode specificity; `MarkersPlot` p-value combination |
| `tidyprompt` | `SCPlotterChat` (LLM provider from Git: `KennispuntTwente/tidyprompt`) |
| `hdf5r` | `.h5ad` path / `H5File` inputs |
| `GiottoClass`, `GiottoData` | `giotto` objects (`CellDimPlot`, `CellStatPlot`, `FeatureStatPlot`, `Spat*`) |
| `terra` | spatial image backgrounds |
| `igraph` | graph overlays on embeddings; Giotto nearest-neighbour networks |
| `data.table` | Giotto metadata extraction |
| `ComplexHeatmap` | heatmap plot types (`FeatureStatPlot`, `MarkersPlot`, clonal heatmaps) |
| `iNEXT` | `ClonalRarefactionPlot` |
| `clustree` | `ClustreePlot` layout |
| `scattermore`, `hexbin` | fast point rendering / hexagonal binning (`hex = TRUE`) |
| `plotly` | interactive output where supported |
| `tidyseurat` | dplyr verbs on Seurat objects inside clonal helpers (`screp_subset`) |
| `ggpubr` | statistical comparisons (`comparisons = TRUE`) |
| `ggVennDiagram`, `ggupset` | `ClonalResidencyPlot(plot_type = "venn"/"upset")` |
| `ggalluvial`, `ggridges`, `ggwordcloud`, `ggforce`, `ggraph` | sankey/alluvial, ridge, wordcloud, marks, network layouts |

The full optional-package list is in `DESCRIPTION` `Suggests` (also
`Matrix`, `concaveman`, `gridGraphics`, `callr`, `tidygraph`, `proxyC`,
`metR`, `knitr`, `rmarkdown`).

Minimum versions: R \>= 4.5.0, Seurat \>= 5.0.0, scRepertoire \>= 2.7.3,
plotthis \>= 0.14.1 (plotthis is resolved through the `Remotes:` field).

## Bundled example data

[`data()`](https://rdrr.io/r/utils/data.html) loads three datasets that
every recipe below uses:

| Dataset | Size / class | Key columns / features |
|----|----|----|
| `pancreas_sub` | 15,958 genes x 1,000 cells, `Seurat` | `SubCellType` (Ductal, Ngn3 low EP, Ngn3 high EP, Pre-endocrine, Beta, Alpha, Delta, Epsilon), `CellType`, `Phase` (G1, S, G2M), `seurat_clusters`, `S_score`, `G2M_score`, `Lineage1`-`Lineage3`, `BranchID`; reductions `PCA`, `UMAP`, `stochastic_PCA`; RNA has only the `data` layer |
| `ifnb_sub` | 13,215 genes x 2,000 cells, `Seurat` | `stim` (CTRL, STIM), `seurat_annotations` (CD14 Mono, CD4 Naive T, …), `seurat_clusters` (0-9), `RNA_snn_res.0.2/0.4/0.6/0.8/1/1.2`; reductions `pca`, `umap`; RNA has only the `data` layer |
| `cellphonedb_res` | 437 x 12, `data.frame` | CellPhoneDB/LIANA output: `ligand`, `ligand_complex`, `ligand_means`, `ligand_props`, `receptor`, `receptor_complex`, `receptor_means`, `receptor_props`, `source`, `target`, `lr_means`, `cellphone_pvals` |

## Decision table: goal -\> function

### scRNA-seq, CCC, enrichment (10 functions)

| Goal | Function |
|----|----|
| UMAP / t-SNE / PCA of cells colored by clusters or metadata | [`CellDimPlot()`](https://pwwang.github.io/scplotter/reference/CellDimPlot.md) |
| Cell counts, proportions, composition across groups (bar, pie, ring, trend, area, sankey, circos, heatmap, radar, spider, violin, box) | [`CellStatPlot()`](https://pwwang.github.io/scplotter/reference/CellStatPlot.md) |
| Distribution / spatial view of gene or metadata features (violin, box, bar, ridge, dim, cor, heatmap, dot) | [`FeatureStatPlot()`](https://pwwang.github.io/scplotter/reference/FeatureStatPlot.md) |
| RNA velocity vectors (arrow, grid, stream) | [`CellVelocityPlot()`](https://pwwang.github.io/scplotter/reference/CellVelocityPlot.md) |
| Cluster stability across resolutions (clustree) | [`ClustreePlot()`](https://pwwang.github.io/scplotter/reference/ClustreePlot.md) |
| Enrichment results (bar, dot, lollipop, network, enrichmap, wordcloud, comparison, heatmap) | [`EnrichmentPlot()`](https://pwwang.github.io/scplotter/reference/EnrichmentPlot.md) |
| GSEA summary table with running-score lines | [`GSEASummaryPlot()`](https://pwwang.github.io/plotthis/reference/gsea.html) (re-exported from plotthis) |
| GSEA running-score enrichment plot | [`GSEAPlot()`](https://pwwang.github.io/plotthis/reference/gsea.html) (re-exported from plotthis) |
| DE / marker table (volcano, jitter, heatmap, dot, violin, box, bar, ridge) | [`MarkersPlot()`](https://pwwang.github.io/scplotter/reference/MarkersPlot.md) |
| Ligand-receptor cell-cell communication (dot, network, chord, circos, heatmap, sankey, alluvial, box, violin, ridge, linkedheatmap) | [`CCCPlot()`](https://pwwang.github.io/scplotter/reference/CCCPlot.md) |

### Immune repertoire / TCR-BCR (12 functions + 12 selectors)

| Goal | Function |
|----|----|
| Top / selected / shared / unique clones, clone abundance & frequency | [`ClonalStatPlot()`](https://pwwang.github.io/scplotter/reference/ClonalStatPlot.md) |
| Clone expansion volume per sample | [`ClonalVolumePlot()`](https://pwwang.github.io/scplotter/reference/ClonalVolumePlot.md) |
| Clone abundance distribution (trend, histogram, density) | [`ClonalAbundancePlot()`](https://pwwang.github.io/scplotter/reference/ClonalAbundancePlot.md) |
| CDR3 amino-acid length distribution | [`ClonalLengthPlot()`](https://pwwang.github.io/scplotter/reference/ClonalLengthPlot.md) |
| Clonal residency / sharing between samples (scatter, venn, upset) | [`ClonalResidencyPlot()`](https://pwwang.github.io/scplotter/reference/ClonalResidencyPlot.md) |
| Clone composition (homeostasis, relative, top, rare) | [`ClonalCompositionPlot()`](https://pwwang.github.io/scplotter/reference/ClonalCompositionPlot.md) |
| Overlap between samples (raw, overlap, morisita, jaccard, cosine) | [`ClonalOverlapPlot()`](https://pwwang.github.io/scplotter/reference/ClonalOverlapPlot.md) |
| Diversity indices (shannon, gini.coeff, inv.simpson, norm.entropy, gini.simpson, chao1, ACE, d50, dXX) | [`ClonalDiversityPlot()`](https://pwwang.github.io/scplotter/reference/ClonalDiversityPlot.md) |
| V(D)J gene segment usage (TRBV, TRBJ, …; bar, heatmap, circos, chord, alluvial, sankey) | [`ClonalGeneUsagePlot()`](https://pwwang.github.io/scplotter/reference/ClonalGeneUsagePlot.md) |
| CDR3 positional properties (AA, physicochemical scales) | [`ClonalPositionalPlot()`](https://pwwang.github.io/scplotter/reference/ClonalPositionalPlot.md) |
| CDR3 k-mer / motif frequency | [`ClonalKmerPlot()`](https://pwwang.github.io/scplotter/reference/ClonalKmerPlot.md) |
| Rarefaction / species richness curves | [`ClonalRarefactionPlot()`](https://pwwang.github.io/scplotter/reference/ClonalRarefactionPlot.md) |

Clone selection DSL (12 exported helpers):
[`top()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`sel()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`uniq()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`shared()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`gt()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`ge()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`lt()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`le()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`eq()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
[`ne()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md),
plus combinators
[`and()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md)
and
[`or()`](https://pwwang.github.io/scplotter/reference/clone_selectors.md).
Use them as expression strings in `ClonalStatPlot(clones = ...)`
(e.g. `"top(10, group_by = 'Sample')"`,
`"shared(P17B, P17L, group_by = 'Sample', top = 10)"`) or directly
inside `dplyr` pipelines.

### Spatial (2 functions)

| Goal | Function |
|----|----|
| Discrete groups (cell types, regions) on tissue coordinates | [`SpatDimPlot()`](https://pwwang.github.io/scplotter/reference/SpatDimPlot.md) |
| Continuous features (genes, scores) on tissue coordinates | [`SpatFeaturePlot()`](https://pwwang.github.io/scplotter/reference/SpatFeaturePlot.md) |

### AI-assisted (1 function)

| Goal | Function |
|----|----|
| Natural-language plotting via an LLM provider | `SCPlotterChat` (R6 class; `SCPlotterChat$new(provider)`) |

### Object dispatch

| Function | `Seurat` | `giotto` | `H5File` / `.h5ad` path | `data.frame` |
|----|----|----|----|----|
| `CellDimPlot`, `CellVelocityPlot` | yes | yes | yes | no |
| `CellStatPlot` | yes | yes | yes | yes |
| `FeatureStatPlot` | yes | yes | yes | no |
| `SpatDimPlot`, `SpatFeaturePlot` | yes (spatial Seurat) | yes | no | no |
| `EnrichmentPlot`, `CCCPlot`, `MarkersPlot` | no (take results) | no | no | yes |
| `Clonal*Plot` | no | no | no | yes (`scRepertoire` list of data frames) |
| `ClustreePlot` | yes | no | no | no (reads `object@meta.data`) |

All 37 exported symbols: 25 visualization/chat functions (`CellDimPlot`,
`CellStatPlot`, `FeatureStatPlot`, `CellVelocityPlot`, `ClustreePlot`,
`EnrichmentPlot`, `MarkersPlot`, `CCCPlot`, `GSEAPlot`,
`GSEASummaryPlot`, `ClonalStatPlot`, `ClonalVolumePlot`,
`ClonalAbundancePlot`, `ClonalLengthPlot`, `ClonalResidencyPlot`,
`ClonalCompositionPlot`, `ClonalOverlapPlot`, `ClonalDiversityPlot`,
`ClonalGeneUsagePlot`, `ClonalPositionalPlot`, `ClonalKmerPlot`,
`ClonalRarefactionPlot`, `SpatDimPlot`, `SpatFeaturePlot`,
`SCPlotterChat`) + 12 clone selectors (`top`, `sel`, `uniq`, `shared`,
`gt`, `ge`, `lt`, `le`, `eq`, `ne`, `and`, `or`).

## Recipes

### Load the bundled data

``` r
library(scplotter)
data(pancreas_sub)      # 15,958 x 1,000 Seurat, data layer only
data(ifnb_sub)          # 13,215 x 2,000 Seurat, data layer only
data(cellphonedb_res)   # 437 x 12 data.frame
```

### CellDimPlot: UMAP / t-SNE / PCA

``` r
# Color by metadata; reduction is auto-detected for Seurat when omitted
CellDimPlot(pancreas_sub, group_by = "SubCellType", reduction = "UMAP")

# Highlight and label a group
CellDimPlot(pancreas_sub, group_by = "SubCellType", reduction = "UMAP",
            highlight = 'SubCellType == "Epsilon"', label = TRUE)

# Split or facet by a second variable
CellDimPlot(pancreas_sub, group_by = "SubCellType", split_by = "Phase", reduction = "UMAP")
CellDimPlot(pancreas_sub, group_by = "SubCellType", facet_by = "Phase", reduction = "UMAP")

# Velocity overlay (second reduction stores velocity in dims 1:2)
CellDimPlot(pancreas_sub, group_by = "SubCellType", reduction = "PCA",
            velocity = "stochastic_PCA")

# Large data: rasterize points or use hexagonal binning
CellDimPlot(pancreas_sub, group_by = "SubCellType", reduction = "UMAP",
            raster = TRUE, raster_dpi = 30)
CellDimPlot(pancreas_sub, group_by = "SubCellType", reduction = "UMAP",
            hex = TRUE, hex_bins = 20)
```

### CellStatPlot: counts, proportions and composition

``` r
# Counts per ident, colored by stim
CellStatPlot(ifnb_sub, group_by = "stim")
CellStatPlot(ifnb_sub, group_by = "stim", ident = "seurat_annotations")

# Fractions: frac = "none" (default), "group", "ident", "cluster", "all"
CellStatPlot(ifnb_sub, group_by = "stim", frac = "group", ident = "seurat_annotations")

# Other plot types: bar (default), circos, pie, pies, ring, donut, trend, area,
# sankey/alluvial, heatmap, radar, spider, violin, box
CellStatPlot(ifnb_sub, plot_type = "heatmap", group_by = "stim", palette = "Blues")
CellStatPlot(ifnb_sub, plot_type = "sankey", group_by = c("seurat_clusters", "stim"))
CellStatPlot(ifnb_sub, plot_type = "pie")
CellStatPlot(ifnb_sub, group_by = "stim", plot_type = "circos")

# data.frame input works directly
CellStatPlot(ifnb_sub@meta.data, ident = "seurat_clusters", group_by = "stim")
```

### FeatureStatPlot: gene / metadata feature distributions

``` r
# Default plot_type = "violin": expression per cell type
FeatureStatPlot(pancreas_sub, features = c("Ins1", "Gcg"), ident = "SubCellType")
FeatureStatPlot(pancreas_sub, features = c("Ins1", "Gcg"), ident = "SubCellType", plot_type = "box")
FeatureStatPlot(pancreas_sub, features = c("Ins1", "Gcg"), ident = "SubCellType", plot_type = "bar")
FeatureStatPlot(pancreas_sub, features = c("Ins1", "Gcg"), ident = "SubCellType", plot_type = "ridge")

# plot_type = "dim": feature painted on the embedding (metadata features work too)
FeatureStatPlot(pancreas_sub, features = "G2M_score", ident = "SubCellType",
                plot_type = "dim", reduction = "UMAP")

# plot_type = "heatmap" / "dot" default to layer = "scale.data"; these bundled
# objects only have the "data" layer, so pass layer = "data"
FeatureStatPlot(pancreas_sub, features = c("Ins1", "Gcg", "Sst"), ident = "SubCellType",
                plot_type = "dot", layer = "data")
FeatureStatPlot(pancreas_sub, features = c("Ins1", "Gcg", "Sst"), ident = "SubCellType",
                plot_type = "heatmap", layer = "data")

# Thin cells within each ident: fraction in (0, 1] or exact count > 1
FeatureStatPlot(pancreas_sub, features = "Rbp4", ident = "SubCellType", downsample = 100)
FeatureStatPlot(pancreas_sub, features = "Rbp4", ident = "SubCellType", downsample = 0.5)
```

### CellVelocityPlot: RNA velocity

``` r
# Arrow plot (default); both reductions are required
CellVelocityPlot(pancreas_sub, reduction = "PCA", v_reduction = "stochastic_PCA")
# Grid and stream variants
CellVelocityPlot(pancreas_sub, reduction = "PCA", v_reduction = "stochastic_PCA", plot_type = "grid")
CellVelocityPlot(pancreas_sub, reduction = "PCA", v_reduction = "stochastic_PCA", plot_type = "stream")
# Optional grouping
CellVelocityPlot(pancreas_sub, reduction = "PCA", v_reduction = "stochastic_PCA",
                 group_by = "SubCellType")
```

### ClustreePlot: clustering resolution stability

``` r
# prefix is required and identifies the resolution columns (RNA_snn_res.0.2, ...)
ClustreePlot(ifnb_sub, prefix = "RNA_snn_res.")
```

### EnrichmentPlot: GO / KEGG / enrichR results

``` r
data(enrich_example, package = "plotthis")   # bundled 57-row enrichment table
enrich_example$Group <- sample(LETTERS[1:3], nrow(enrich_example), replace = TRUE)

EnrichmentPlot(enrich_example)                              # bar (default)
EnrichmentPlot(enrich_example, plot_type = "dot", top_term = 10)
EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group", cutoff = 0.05)
```

`plot_type` options: `bar`, `dot`, `lollipop`, `network`, `enrichmap`,
`wordcloud`, `comparison`, `heatmap`. `cutoff` only marks significance
(does not remove rows); select rows with `top_term`, `order_by`, or
`select` (e.g. `select = "row_number() <= 2"`).

### GSEASummaryPlot and GSEAPlot

``` r
data(gsea_example, package = "plotthis")   # bundled GSEA result table
GSEASummaryPlot(gsea_example, top_term = 5)
GSEAPlot(gsea_example)
```

Both functions are re-exported from plotthis.

### MarkersPlot: differential-expression tables

``` r
# FindMarkers output needs gene (or rownames), p_val, avg_log2FC; pct.* for pct plots
markers <- Seurat::FindMarkers(pancreas_sub, group.by = "Phase",
                               ident.1 = "G2M", ident.2 = "G1")
MarkersPlot(markers)                              # volcano (default)
MarkersPlot(markers, plot_type = "volcano_pct")

# Types that need one panel per group require `each` (e.g. cluster/comparison column)
markers$comparison <- "G2M_vs_G1"
MarkersPlot(markers, plot_type = "heatmap_log2fc", each = "comparison", select = 3)

# Expression-based types (heatmap, violin, box, bar, ridge, dot) also need `object`
markers$cluster <- "G2M_vs_G1"
MarkersPlot(markers, object = pancreas_sub, plot_type = "violin",
            each = "comparison", select = 3, layer = "data")
```

Other `plot_type` values: `volcano_log2fc`, `jitter`, `jitter_log2fc`,
`jitter_pct`, `heatmap_pct`, `dot_log2fc`, `dot_pct`, `heatmap`,
`violin`, `box`, `bar`, `ridge`, `dot`. `FindAllMarkers()` adds a
`cluster` column suitable for `each = "cluster"`.

### CCCPlot: cell-cell communication

``` r
# Aggregation mode (default): cell-type-level communication
CCCPlot(cellphonedb_res, plot_type = "dot")         # size = magnitude, color = specificity
CCCPlot(cellphonedb_res, plot_type = "heatmap")
CCCPlot(cellphonedb_res, plot_type = "network")
CCCPlot(cellphonedb_res, plot_type = "chord")
CCCPlot(cellphonedb_res, plot_type = "sankey")
CCCPlot(cellphonedb_res, plot_type = "dot",
        magnitude_agg = mean, magnitude_name = "Mean LR score")

# Interaction mode: individual ligand-receptor pairs
CCCPlot(cellphonedb_res, plot_type = "dot", method = "interaction")
CCCPlot(cellphonedb_res, plot_type = "heatmap", method = "interaction")
CCCPlot(cellphonedb_res, plot_type = "violin", method = "interaction")

# Linked heatmap: ligand expression (left) linked to receptor expression (right)
CCCPlot(cellphonedb_res, plot_type = "linkedheatmap")
```

### Spatial plots

``` r
# seurat_spatial is any spatial Seurat object (Visium, VisiumHD, Xenium, CosMx, ...)
# or a Giotto object; there is no bundled spatial dataset.
SpatDimPlot(seurat_spatial, group_by = "cell_type")
SpatFeaturePlot(seurat_spatial, features = c("EPCAM", "COL1A1"))
# Molecule-level view for FOV-based data (Xenium / CosMx / MERSCOPE):
SpatDimPlot(seurat_spatial, group_by = "molecules",
            features = c("EPCAM", "MALAT1"), nmols = 1000)
```

### Clonal repertoire plots (TCR/BCR)

Build the input once from scRepertoire, then every clonal function
accepts it:

``` r
library(scRepertoire)
data(contig_list, package = "scRepertoire")
repertoire <- scRepertoire::combineTCR(
  contig_list,
  samples = c("P17B", "P17L", "P18B", "P18L", "P19B", "P19L", "P20B", "P20L")
)
repertoire <- scRepertoire::addVariable(repertoire, variable.name = "Type",
  variables = factor(rep(c("B", "L"), 4), levels = c("L", "B")))
repertoire <- scRepertoire::addVariable(repertoire, variable.name = "Subject",
  variables = rep(c("P17", "P18", "P19", "P20"), each = 2))

# Top 10 clones per sample (clones default is "top(10)")
ClonalStatPlot(repertoire, group_by = "Sample")
# Selectors are strings evaluated in the data context; quote group values inside them
ClonalStatPlot(repertoire, group_by = "Sample", groups = c("P17B", "P17L"),
  clones = "top(10, group_by = 'Sample')", relabel = TRUE)
ClonalStatPlot(repertoire, group_by = "Sample", groups = c("P17B", "P17L"),
  clones = "shared(P17B, P17L, group_by = 'Sample', top = 10)", relabel = TRUE)
ClonalStatPlot(repertoire, group_by = "Sample", groups = c("P17B", "P17L"),
  clones = "sel(P17B > 10, group_by = 'Sample', top = 5, order = desc(P17B))",
  relabel = TRUE)
ClonalStatPlot(repertoire, group_by = "Sample", clones = "top(10, group_by = 'Sample')",
  values_by = "fraction", position = "stack")
ClonalStatPlot(repertoire, group_by = "Sample", groups = c("P17B", "P17L"),
  clones = "sel(P17L > 10 & P17B > 0, group_by = 'Sample')", relabel = TRUE,
  plot_type = "heatmap")

# One-function repertoire overviews
ClonalVolumePlot(repertoire)                          # bar/box/violin (default bar)
ClonalAbundancePlot(repertoire)                       # trend/histogram/density
ClonalLengthPlot(repertoire)                          # bar/box/violin/density
ClonalResidencyPlot(repertoire)                       # scatter/venn/upset
ClonalCompositionPlot(repertoire)                     # homeostasis/rel/top/rare
ClonalOverlapPlot(repertoire)                         # raw/overlap/morisita/jaccard/cosine
ClonalDiversityPlot(repertoire)                       # shannon (default), gini.coeff, ...
ClonalGeneUsagePlot(repertoire)                       # genes = "TRBV", top = 20
ClonalPositionalPlot(repertoire)                      # chain = "TRB", aa_length = 20
ClonalKmerPlot(repertoire)                            # k = 3, top = 25
ClonalRarefactionPlot(repertoire, n_boots = 2)        # n_boots default 20
```

### Clone selector DSL

``` r
# Wide clone table: one row per clone (CloneID), one column per group
clone_df <- data.frame(
  CloneID = paste0("cl", 1:5),
  A = c(10, 5, 1, 0, 0),
  B = c(1, 8, 0, 2, 0)
)
# Standalone calls need data, in_form, and output explicitly
top(2, data = clone_df, in_form = "wide", output = "id")      # cl1, cl2, NA, NA, NA
sel(A > 5, data = clone_df, in_form = "wide", output = "id")
uniq(A, B, data = clone_df, in_form = "wide", output = "id")
shared(A, B, data = clone_df, in_form = "wide", output = "id")
gt(A, B, data = clone_df, in_form = "wide", output = "id")
ge(A, B, data = clone_df, in_form = "wide", output = "id")
lt(A, B, data = clone_df, in_form = "wide", output = "id")
le(A, B, data = clone_df, in_form = "wide", output = "id")
eq(A, B, data = clone_df, in_form = "wide", output = "id")
ne(A, B, data = clone_df, in_form = "wide", output = "id")
# Combine logical selectors with and() / or()
and(gt(A, B, data = clone_df, in_form = "wide", output = "logical"),
    shared(A, B, data = clone_df, in_form = "wide", output = "logical"))
or(gt(A, B, data = clone_df, in_form = "wide", output = "logical"),
   eq(A, B, data = clone_df, in_form = "wide", output = "logical"))

# Inside dplyr: selectors return clone IDs (NA when not selected); `output` can be
# "id" (default), "logical" / "indicator", or "data" (filtered rows)
library(dplyr)
long <- data.frame(
  CloneID = rep(c("cl1", "cl2", "cl3"), each = 2),
  group = rep(c("A", "B"), 3),
  count = c(10, 1, 5, 8, 1, 0)
)
mutate(long, top2 = top(2, group_by = "group", id = "CloneID", output = "id"))
```

`output` values: `"id"`/`"ids"`, `"logical"`/`"bool"`/`"indicator"`,
`"data"`/`"df"`. Options `within` and `output_within` restrict selection
to a subset of rows (long format only), and `top`/`order` rank the
candidates.

### SCPlotterChat: natural-language plotting

``` r
# Requires tidyprompt + an LLM provider (OpenAI, OpenRouter, Ollama, ...)
provider <- tidyprompt::llm_provider_openai(api_key = Sys.getenv("OPENAI_API_KEY"))
chat <- SCPlotterChat$new(provider)

chat$list_tools()  # exported plot functions the LLM can choose from
chat$list_data()   # data.frames / Seurat objects in .GlobalEnv + package datasets

chat$ask("Generate a cell-cell communication dot plot for the cellphonedb_res data.")
chat$ask("Do a heatmap instead")   # follow-up reuses tool + data from history

# Pin the data object instead of letting the LLM locate it
chat$set_data(cellphonedb_res, name = "cellphonedb_res")
chat$ask("Make a dot plot", verbose = TRUE)

chat$get_history()    # character vector of prompts, tools, data, generated code
chat$clear_history()  # start a fresh conversation
```

Scope of `SCPlotterChat` (be honest with users):

- One `chat$ask()` call dispatches to **one** tool: `locate_tool()`
  picks a function, `locate_data()` picks a data object (skipped when
  data is pinned via `set_data()`), then `run_tool()` generates,
  evaluates, and returns one plot object. It is a single-tool
  dispatcher, not a general multi-step agent.
- Conversational refinement works through stored history
  (`private$history`): “do a heatmap instead”, “change the palette to
  Spectral”, “add a title” reuse the previous tool, data, and code. Use
  `add_to_history = FALSE` for one-off queries and `verbose = TRUE` to
  inspect the prompts and responses.
- `run_tool()` gives the LLM the tool documentation and the data object,
  but it does **not** inspect column values. Requests that depend on
  data contents (exact cell-type labels, clone IDs, thresholds) may be
  missed: name exact labels in the prompt, or subset the object first
  and pin it
  (e.g. `mono <- cellphonedb_res[cellphonedb_res$source == "Dendritic", ]; chat$set_data(mono, name = "mono")`).
- `list_tools()` / `list_data()` show what the LLM can see;
  `get_history()` returns it; `clear_history()` resets it;
  `set_data(NULL)` restores automatic data detection.

## Performance and large datasets

- Embedding point count (`CellDimPlot`,
  `FeatureStatPlot(plot_type = "dim")`): above ~50,000 cells, use
  `raster = TRUE` (default `raster_dpi = c(512, 512)`; lower it,
  e.g. `raster_dpi = 30`) or `hex = TRUE` (default `hex_bins = 50`;
  e.g. `hex_bins = 20`), or subsample cells before plotting.
- [`FeatureStatPlot()`](https://pwwang.github.io/scplotter/reference/FeatureStatPlot.md):
  `downsample` thins cells within each `ident` for violin/box/ridge
  paths: a fraction in `(0, 1]`, or an exact number per group when `> 1`
  (requires `ident`).
- [`ClustreePlot()`](https://pwwang.github.io/scplotter/reference/ClustreePlot.md):
  edges get dense fast; subsample above ~50,000 cells.
- Spatial molecule mode: `nmols = 1000` caps molecules plotted per
  feature (`group_by = "molecules"`); lower it for dense FOVs.
- [`CCCPlot()`](https://pwwang.github.io/scplotter/reference/CCCPlot.md):
  `method = "aggregation"` (default) collapses all LR pairs per
  source-target cell type (fast, cell-type-level view);
  `method = "interaction"` plots every LR pair (slower/heavier: subset
  cell types first,
  e.g. `cellphonedb_res[cellphonedb_res$source %in% c("Dendritic", "CD14+ Monocyte"), ]`).
- `ClonalRarefactionPlot(..., n_boots = 20)`: bootstrap iterations scale
  computation linearly; `2`-`20` for exploration, `100+` for
  publication. `ClonalDiversityPlot` does **not** expose `n_boots` (the
  internal
  [`ClonalDiversity()`](https://pwwang.github.io/scplotter/reference/ClonalDiversity.md)
  has it, the exported wrapper does not).
- [`Seurat::FindMarkers()`](https://satijalab.org/seurat/reference/FindMarkers.html)
  is much faster with the `presto` package installed (slow without it on
  full transcriptomes).

## Common pitfalls

- **`scale.data` missing in bundled data.** `pancreas_sub` and
  `ifnb_sub` only have the RNA `data` layer.
  `FeatureStatPlot(plot_type = "heatmap"/"dot")` defaults to
  `layer = "scale.data"` and fails with “does not have any data in layer
  ‘scale.data’” — pass `layer = "data"` (or add a `scale.data` layer).
  The `layer` default is `"scale.data"` only for `heatmap`/`dot`,
  `"data"` otherwise, and `center_zero` defaults to `TRUE` only for
  `scale.data`.
- **`ClonalStatPlot` selector strings.** Group values inside the string
  are column names and must be quoted:
  `clones = "top(10, group_by = 'Sample')"`. Selectors evaluate in the
  data context, not the global environment.
- **Clone selector defaults differ by context.** In `dplyr` pipelines
  the clone-ID column defaults to `CTaa` (pass `id = "CloneID"` if your
  column is named differently) and `output` defaults to `"id"`; in
  scplotter functions `output` defaults to `"data"`. Standalone calls
  should pass `data`, `in_form`, and `output` explicitly — otherwise the
  selector looks for a variable named `data` in the caller and errors
  when none is found.
- **`ClustreePlot` takes a Seurat object.** It reads `object@meta.data`;
  a plain `data.frame` fails even though the docs mention data frames.
  `prefix` is required (e.g. `"RNA_snn_res."` for `ifnb_sub`,
  `"SCT_snn_res."` for SCT clustering).
- **`MarkersPlot` input hygiene.** Needs `gene` (or rownames) +
  `p_val` + `avg_log2FC`; pct plot types also need `pct.1`/`pct.2`. When
  reading DE CSV, use `read.csv(file, check.names = FALSE)` and do
  **not** set `row.names = 1` (the `p_val` column has duplicate values
  and duplicate rownames error). `each` is required for the `jitter*`
  types and the DE summary types `heatmap_log2fc`, `heatmap_pct`,
  `dot_log2fc`, `dot_pct` (it is optional for the expression-based
  `heatmap`/`dot`/`violin`/`box`/`bar`/`ridge`, where it selects markers
  per group). `object` is required for expression-based types
  (`heatmap`, `violin`, `box`, `bar`, `ridge`, `dot`). For heatmap
  marks, `sig_mark = "*"` is rejected by the Heatmap mark parser; use
  e.g. `"{}"` or `"[x]"` and set `show_labels = TRUE` for numeric
  labels.
- **`CCCPlot` columns.** `data` must have `source`, `target`, `ligand`,
  `receptor`; `magnitude` defaults to the second-to-last column and
  `specificity` to the last column (set them explicitly when your
  columns differ, or `specificity = NULL`). `facet_by` is deprecated and
  must stay `NULL` — use `split_by`. `chord`/`circos` and
  `sankey`/`alluvial` exist only in aggregation mode;
  `box`/`violin`/`ridge` only in interaction mode. Aggregation mode with
  a specificity column calls `metap` (see Installation).
- **`ClonalRarefactionPlot` has no faceting.** `facet_by` is not
  supported (it errors) — use `split_by` or `group_by`.
  `ClonalDiversityPlot(plot_type = "box"/"violin")` requires `group_by`.
- **Spatial specifics.** `SpatFeaturePlot` requires `features`
  (otherwise the plot is empty) and, for Giotto, forbids `group_by`.
  Molecule rendering needs `group_by = "molecules"` plus `features`
  (FOV-based Seurat / Giotto); `nmols` caps molecules per feature.
  `masks = TRUE` currently errors (“not supported”).
- **`.h5ad` inputs.** A `character` object is treated as an `.h5ad` path
  and must end in `.h5ad`; needs `hdf5r`. Seurat h5ad reductions may be
  prefixed `"X_"` automatically. Giotto objects need
  `GiottoClass`/`GiottoData`; spatial images need `terra`.
- **`CellStatPlot` identity default.** When `ident = NULL` on a Seurat
  object, `Idents(object)` is used as the identity column.
- **`EnrichmentPlot` `cutoff` never filters rows.** It only marks
  significance (asterisks, grey-out, dashed line). Select rows with
  `top_term`, `order_by`, or `select`
  (e.g. `select = "row_number() <= 2"`, or `.term_rank <= 5`).
- **`GSEAPlot` / `GSEASummaryPlot` are plotthis re-exports** — see their
  plotthis docs for arguments (`in_form`, `gene_ranks`, `gene_sets`,
  `top_term`, …).

## Contributor reference

For repository conventions read
[`.github/copilot-instructions.md`](https://pwwang.github.io/scplotter/copilot-instructions.md).
Key points:

- **Architecture**: scplotter is a thin extraction layer; plot functions
  must not re-implement plotting logic. Pattern:
  `Plot*() -> UseMethod() -> Plot*.Seurat / Plot*.giotto / Plot*.H5File -> plotthis::*Plot()`.
  Add S3 methods for all supported containers (`Seurat`, `giotto`,
  `H5File`, `.h5ad` `character` path, and `data.frame` where
  applicable).
- **Source layout**: one file per family in `R/` (`celldimplot.R`,
  `cellstatplot.R`, `featurestatplot.R`, `cccplot.R`,
  `enrichmentplot.R`, `markersplot.R`, `clustreeplot.R`, `clonal*.R`,
  `clone_selectors.R`, `clonalutils.R`, `spatialplot.R`,
  `spatialutils.R`, `chat.R`, …); roxygen2 (`markdown = TRUE`) generates
  `man/*.Rd`; tests in `tests/testthat/`; vignettes in `vignettes/`;
  site config `_pkgdown.yml`.
- **Dependencies**: use `@importFrom` for specific imports (never
  `@import` except `R6`); declare new packages in `DESCRIPTION`.
  `scRepertoire` is pinned to v2.7.3 and `immApex` to 1.4.0 via
  `Remotes:` — do not bump them blindly (see copilot-instructions for
  the R-version rationale). Optional backends live in `Suggests` and are
  called with `pkg::fn`.
- **Clone selector DSL**: implemented with
  [`rlang::parse_expr()`](https://rlang.r-lib.org/reference/parse_expr.html)
  and context detection via
  [`rlang::caller_env()`](https://rlang.r-lib.org/reference/stack.html);
  changes must preserve both `dplyr` and scplotter call contexts.
- **Spatial platform dispatch**: check the platform first
  (`class(object@images[[first_image]])`) and keep coordinate naming per
  technology (`imagerow`/`imagecol` for Visium, `x`/`y` for FOV-based,
  `scale_factor` for VisiumHD, Giotto `spat_unit`/`feat_type`).
- **Workflow**: `make test`, `make docs`, `make install`, `make readme`
  (see `Makefile`); add examples using the bundled datasets
  (`pancreas_sub`, `ifnb_sub`, `cellphonedb_res`) and update `NEWS.md`
  for user-facing changes.
- **This file** is excluded from the R build via `^SKILL\.md$` in
  `.Rbuildignore`.
