# Changelog

## Version 0.11.0

- fix: correct cellphonedb_res docs, accept data.frame in ClustreePlot,
  refresh copilot instructions
  ([\#52](https://github.com/pwwang/scplotter/issues/52))
- fix(deps): guard metap and optional Suggests packages with install
  hints ([\#53](https://github.com/pwwang/scplotter/issues/53))
- fix: fix open invariant counterexamples INV-1, INV-2, INV-3, INV-5
  ([\#54](https://github.com/pwwang/scplotter/issues/54))
- docs: add SKILL.md agent usage guide and exclude from R build
  ([\#55](https://github.com/pwwang/scplotter/issues/55))
- perf: slice obsm dims on HDF5 read and subset Giotto expression before
  densifying ([\#56](https://github.com/pwwang/scplotter/issues/56))
- bench: add revision scaling, complexity, cold-load, and chat evidence
  ([\#57](https://github.com/pwwang/scplotter/issues/57))
- fix(tests): use real H5Group objects for h5group_to_matrix guards
- test: expect deprecated-metric warnings and drop tidyselect
  deprecation
- build: add micromamba Docker image and GitHub Actions workflow
- chore: normalize file modes for the Docker workflow and example
  notebook
- chore: exclude Docker files from R package builds
- build: split Dockerfile into scplotter-deps and scplotter stages
- ci: cache Docker buildx layers across runs
- docs: add Docker and Conda distributions vignette
- docs: add donttest for examples for ClonalDiversityPlot

## Version 0.10.1

- fix: update documentation for magnitude aggregation functions in CCC
  and enrichment plots
- fix: enhance center limit calculation with quantile bounds in
  FeatureStatPlot
- feat(EnrichmentPlot): `cutoff` marks cells only — asterisks on
  heatmaps, grey-out for dot/lollipop/comparison, a dashed line for bar
  — and never changes which rows are displayed. Row and term selection
  is controlled by `order_by` (rank order, defaulting to the detected
  significance column `sig_metric`), `select` (row predicate), and
  `top_term` (top N rows per group); `select` can use the
  package-supplied `.row_number`/`.n_rows` (rows overall) and
  `.term_rank` (terms overall, keeping every row of a term), while the
  significance column used by `cutoff` is selected by `sig_metric`,
  which defaults to `p.adjust` for both clusterProfiler and enrichR
  input. The two-part `metric = "color:sig"` form still works but is
  deprecated in favour of `metric` plus `sig_metric`.
- ci: fix CI resolution of archived evmix dependency
  ([\#43](https://github.com/pwwang/scplotter/issues/43))
- docs(MarkersPlot): clarify select, sig_mark, and CSV reading of
  markers ([\#47](https://github.com/pwwang/scplotter/issues/47))
- perf: lazy-load scRepertoire and SeuratObject namespaces in scplotter
  (namespace load ~6.4x faster)
  ([\#44](https://github.com/pwwang/scplotter/issues/44))
- test: implicit invariants audit: proofs, argued-only invariants and
  minimized counterexamples
  ([\#46](https://github.com/pwwang/scplotter/issues/46))
- test: property tests for historical bug fixes
  ([\#45](https://github.com/pwwang/scplotter/issues/45))

## Version 0.10.0

- fix: update documentation for magnitude aggregation functions in CCC
  and enrichment plots
- fix: enhance center limit calculation with quantile bounds in
  FeatureStatPlot
- feat(EnrichmentPlot): `cutoff` marks cells only — asterisks on
  heatmaps, grey-out for dot/lollipop/comparison, a dashed line for bar
  — and never changes which rows are displayed. Row and term selection
  is controlled by `order_by` (rank order, defaulting to the detected
  significance column `sig_metric`), `select` (row predicate), and
  `top_term` (top N rows per group); `select` can use the
  package-supplied `.row_number`/`.n_rows` (rows overall) and
  `.term_rank` (terms overall, keeping every row of a term), while the
  significance column used by `cutoff` is selected by `sig_metric`,
  which defaults to `p.adjust` for both clusterProfiler and enrichR
  input. The two-part `metric = "color:sig"` form still works but is
  deprecated in favour of `metric` plus `sig_metric`.
- ci: fix CI resolution of archived evmix dependency
  ([\#43](https://github.com/pwwang/scplotter/issues/43))

## Version 0.9.0

- deps: upgrade scRepertoire to v2.7.3
  ([\#38](https://github.com/pwwang/scplotter/issues/38))
- deps: bump Giotto to latest version
  ([\#37](https://github.com/pwwang/scplotter/issues/37))
- fix(check): declare the NSE column; render notebook HTML in CI instead
  of committing it
- docs(CellVelocityPlot): document the arguments plotthis actually
  accepts
- ci: run the notebook render step with bash, not Rscript

## Version 0.8.2

- feat(EnrichmentPlot): support `metric = "color:sig"`
  (e.g. `"zScore:p.adjust"`) so cells are colored by one column while
  `cutoff`/marking is governed by another; terms failing the cutoff in
  every group are dropped (a term significant in any group is kept in
  all groups; dot/lollipop/comparison keep them all and show them gray),
  and `top_term` ranks by the coloring column (smallest for p-value
  columns, largest otherwise); grey-out follows the significance column
  via plotthis’ new `fill_cutoff_by`
- feat(EnrichmentPlot): heatmap `*` marks for `cutoff` now come with a
  legend entry (title from `label_name`, default “Significance”)
- feat(CellStatPlot): add “:expand” modifier for ‘group_by’ in
  sankey/alluvial plots, expanding a column into one x-axis node per
  value

## Version 0.8.1

- fix(FeatureStatPlot): plot features taken from meta.data for objects
  without a dimensional reduction, where cbind(<object@meta.data>, NULL)
  failed with “arguments imply differing number of rows”
- fix(FeatureStatPlot): change error to warning for colorbar centering
  and set default center_limit
- fix(FeatureStatPlot): remove redundant in_form argument in function
  call
- fix(FeatureStatPlot): update default layer handling and documentation
  for plot types (scale.data for heatmp/dot, data otherwise)

## Version 0.8.0

- BREAKING: set default layer parameter to “scale.data” in
  FeatureStatPlot and update documentation
- BREAKING: add group_by and flatten_markers parameters and revise
  select and each argument descriptions, improve metadata column mapping
  details, deprecate subset_by and subset_as_facet parameters
- feat(FeatureStatPlot): add center_zero parameter to control colorbar
  centering⏎
- fix: set default order_by parameter to “desc(abs(avg_log2FC))” in
  MarkersPlot function
- fix: update order_by parameter to use absolute log2FC in MarkersPlot
  function
- fix: add tidygraph to Suggests in DESCRIPTION and update comment in
  utils.R
- fix: add methods import for slot and slotNames in NAMESPACE and
  utils.R
- fix: update MarkersPlot function to replace deprecated subset_by with
  each, and update documentation accordingly
- fix(ClonalGeneUsagePlot): fix passing rows_name not working for
  Heatmap
- fix(FeatureStatPlot): fix group_by not working for ridge plots
- fix(FeatureStatPlot): ensure FeatureGroups are factors with specified
  levels
- fix(FeatureStatPlot): update bg_cutoff default value to NULL for
  consistency across functions
- chore: use r-meta \>=1.12 as conda dependency
- chore(CCCPlot): use 0x2192 unicode for -\> in plots
- chore(CellStatPlot): use annotation name instead of row_names to hide
  rows name
- chore(ClonalOverlapPlot): use annotation name instead of row_names
- chore(FeatureStatPlot): avoid deprecation warning in the examples to
  adopt latest plotthis
- docs(MarkersPlot): make visualization better for the examples

## Version 0.7.6

- fix(CCCPlot): clarify link_alpha usage in parameter documentation
- fix(CCCPlot): ensure link_width_by defaults to magnitude in
  linkedheatmap
- fix: adapt plot APIs/docs for plotthis 0.13

## Version 0.7.5

- fix(DESCRIPTION): specify exact version for drieslab/GiottoClass
  dependency
- fix(DESCRIPTION): update GiottoClass and GiottoUtils dependency
  versions
- fix(DESCRIPTION): update GiottoClass dependency to use the latest
  version without a specific commit
- ci: update GiottoClass dependency to version 0.4.7
- ci: update GiottoClass dependency to version R4.4.0
- chore(DESCRIPTION): specify exact version for drieslab/GiottoClass
  dependency
- ci: update GiottoClass and GiottoUtils dependencies to specific
  versions
- ci: update GiottoClass dependency to use the latest version
- docs: add documentation section with link to online resources \[skip
  ci\]
- fix: enhance gene selection logic in MarkersPlot function for heatmap
  and dot plots
- fix(CCCPlot): fix rows_split_by and columns_split_by for heatmp with
  method = ‘interaction’
- docs: update LLM provider model and API endpoint in
  Visualizing_data_with_LLMs vignette
- docs: update example in FeatureStatPlot documentation to include row
  annotation palette
- fix: enhance handling of heatmap and dot plot types in FeatureStatPlot
  function
- fix(FeatureStatPlot): hide column names for heatmap with cell_type
  bars
- refactor(do_call): use do_call from plotthis
- feat: add linkedheatmap plot type to CCCPlot function with new
  parameters for ligand and receptor expressions
- docs(CCCPlot): enhance CCCPlot documentation: Update title, arguments,
  and descriptions for clarity and detail. Improve data format and
  method sections, and refine examples for better usability.
- docs(CellDimPlot/CellVelocityPlot): enhance documentation for
  CellDimPlot and CellVelocityPlot functions
- docs(CellStatPlot): enhance CellStatPlot documentation and argument
  descriptions
- docs(SCPlotterChat): enhance documentation for LLM-powered chat
  interface, including detailed descriptions of architecture,
  conversation history, tool registry, and LLM provider setup
- docs: update documentation for Clonal Composition, Length, Overlap,
  Residency, and Volume plots
- docs: enhance ClonalDiversityPlot and ClonalRarefactionPlot
  documentation for clarity and detail
- docs(ClonalGeneUsagePlot): enhance documentation for clarity and
  detail, including usage examples and parameter descriptions
- docs: update documentation for ClonalKmerPlot and ClonalPositionalPlot
- docs: enhance ClonalStatPlot documentation with detailed arguments and
  usage examples
- docs: enhance documentation for clonal data processing functions,
  improving clarity and detail
- docs: enhance ClustreePlot documentation for clarity and detail,
  including usage examples and parameter descriptions
- docs: enhance EnrichmentPlot documentation for clarity and detail,
  including comprehensive parameter descriptions and usage examples
- docs: enhance FeatureStatPlot documentation and internal dispatcher
- docs: enhance MarkersPlot documentation for clarity and detail
- docs: enhance documentation for spatial plot functions in Seurat and
  Giotto
- docs: update documentation links and examples for clarity and
  consistency across multiple plot functions

## Version 0.7.4

- feat(ClonalStatPlot): enhance group selection (argument: groups) with
  named vector/list
- feat(ClonalResidencyPlot): enhance group handling for scatter plots
  with named vectors/lists
- feat(MarkersPlot): enhance selection functionality with custom
  filtering conditions

## Version 0.7.3

- fix(ClonalResidencyPlot): update data selection to include unique
  split_by parameter for upset plots
- chore: update LLM provider configuration in vignette to use new model
  and API key
- fix: update LLM provider model to use openai/gpt-5.4-nano in vignette
- fix(ClonalResidencyPlot): remove unused title parameter and update
  function usage in documentation
- fix(ClonalResidencyPlot): refactor segment data handling for improved
  readability
- feat: implement default dimension reduction functions for Seurat
  objects
- ci: update package dependencies in workflow for improved compatibility
- feat(MarkersPlot): add options to show labels and customize
  significant markers in heatmap plots
- fix: fix setting default dimreduction when “DefaultDimReduc\<-\` is
  available
- fix(CellStatPlot): ensure rows_name is set correctly for heatmap
  arguments
- refactor(CellStatPlot): remove rows_name parameter from function and
  documentation
- chore(CellStatPlot): improve error messages for ‘group_by’ and
  ‘rows_by’ parameters in pie heatmap
- refactor(FeatureStatPlot): comment out row and column name annotation
  arguments

## Version 0.7.2

- docs: update title and description to include spatial data analysis
- refactor: make implementation of group level retaining consistant
  across all clonal functions
- fix: set sample identity for Seurat objects in ClonalLengthPlot
  function
- fix: adjust x-axis breaks in ClonalLengthPlot to nearest tens and
  handle missing breaks
- chore(ClonalLengthPlot): add default value for position_dodge_preserve

## Version 0.7.1

- fix(ClonalStatPlot): streamline xlab assignment for clarity in plots
- feat(ClonalResidencyPlot): add group_by_sep parameter for combining
  multiple group_by columns
- feat(ClonalResidencyPlot): add with_class parameter to control clonal
  class inclusion in plots
- feat(utils): implement do_call function for improved performance in
  function calls
- feat(CellStatPlot): refactor Heatmap call to use do_call for improved
  argument handling
- feat(ClonalStatPlot): refactor Heatmap call to use do_call for
  improved argument handling
- feat(CellStatPlot): enhance’rows_by’ and ‘rows_split_by’ parameters in
  heatmap plots
- feat(ClonalStatPlot): support subgroup_by for heatmap
- ci: update ggrepel package version to 0.9.5 in dependencies (0.9.6
  requires R 4.5)
- fix(ClonalVolumePlot): ensure grouping_levels are simplified correctly
  (fixing order not working)
