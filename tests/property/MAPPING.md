# Property-test mapping for scplotter

- Repo: scplotter
- Branch: property-tests
- Base: origin/master
- Run command: `cd /home/pwwang/github/.r-opt-run/scplotter/prop && /home/pwwang/miniconda3/bin/Rscript --vanilla -e 'testthat::test_local("/home/pwwang/github/.r-opt-run/scplotter/prop", filter="property", reporter="summary", stop_on_failure=FALSE)'`
- Test count: 24
- Pre-fix verification: each test was run in a detached worktree at its primary fix's parent commit (see tests/property/verification.json for the raw outcomes).
- Pre-fix outcomes: {'errored_pre_fix': 6, 'load_or_run_error_pre_fix': 8, 'failed_pre_fix': 9, 'passed_pre_fix': 1}

## Per-test invariants

### `tests/testthat/test-property-clonal.R::clone selectors return id output as character regardless of id column type`

- Invariant: Selector id output is always character and aligns with logical selection for any id column type.
- Primary fix: `f733723314d6420e5ea88ce52ff7ebfd5472ae17` (fix(clone_selectors): ensure id column values are returned as characters)
- Pre-fix commit: `e881b95bf2fa821e6d0ff9473045104f95f861a7`
- Pre-fix demonstration: confirmed: ERRORED at pre-fix e881b95bf2
- Related commits: `f733723314d6420e5ea88ce52ff7ebfd5472ae17`

### `tests/testthat/test-property-clonal.R::long clonal_size_data selectors agree with wide weighted selection`

- Invariant: Selectors on clonal_size_data long count/fraction data agree with weighted wide-format selection and tolerate unused factor groups.
- Primary fix: `e881b95bf2fa821e6d0ff9473045104f95f861a7` (fix(clone_selectors): make selectors work for data from clonal_size_data())
- Pre-fix commit: `37a79a8040e0253f21c95a0946cf4a252b6c20bf`
- Pre-fix demonstration: confirmed: ERRORED at pre-fix 37a79a8040
- Related commits: `e881b95bf2fa821e6d0ff9473045104f95f861a7`, `14726d37750bf06580b3be55d2a95a03aef73072`

### `tests/testthat/test-property-clonal.R::ClonalDiversity gini.coeff matches the Gini mean-difference definition`

- Invariant: ClonalDiversity gini.coeff equals the Gini mean-difference definition and is invariant to clone order and count scaling.
- Primary fix: `201b0daeea2dbdd66af3c5fceda5b11e84108b50` (fix(ClonalDiversityPlot): fix calculating Gini coefficient)
- Pre-fix commit: `4c756d47bafa9ae6abf87d1cafca010fee707329`
- Pre-fix demonstration: confirmed: ERRORED at pre-fix 4c756d47ba
- Related commits: `201b0daeea2dbdd66af3c5fceda5b11e84108b50`

### `tests/testthat/test-property-clonal.R::ClonalDiversity computes finite values for every supported method`

- Invariant: ClonalDiversity returns one finite value per sample for every supported method, including dotted method names.
- Primary fix: `180fe7ee44190303d2bb24e95eba5ab5c22a4a4a` (fix: fix Some of the methods for ClonalDiversityPlot not working (#5))
- Pre-fix commit: `6de8852d77aaa4f0febde8afd49f7b31187ec74c`
- Pre-fix demonstration: not demonstrated: package load/run error at pre-fix 6de8852d77
- Related commits: `180fe7ee44190303d2bb24e95eba5ab5c22a4a4a`

### `tests/testthat/test-property-clonal.R::ClonalDiversity bootstrap keeps one finite row per sample and n_boots=0 is deterministic`

- Invariant: ClonalDiversity n_boots>0 yields one finite row per sample deterministically while n_boots=0 computes exact Shannon entropy.
- Primary fix: `3c78c03b425bb7698726d223ac99b148fe8ea6b8` (fix(ClonalDiversity): fix `n_boots` not working)
- Pre-fix commit: `ae1eeb1b48da585fd8e739559674d911f9daf3d3`
- Pre-fix demonstration: not demonstrated: package load/run error at pre-fix ae1eeb1b48
- Related commits: `3c78c03b425bb7698726d223ac99b148fe8ea6b8`

### `tests/testthat/test-property-clonal.R::merge_clonal_groupings handles empty and multi-column groupings without row loss`

- Invariant: merge_clonal_groupings handles empty and multi-column groupings without losing samples or rows, preserving sample identity and group concatenation.
- Primary fix: `ddf2872ba3397a37a32bd35bcc0f5d7f337ec3f1` (fix: fix empty groupings for merge_clonal_groupings)
- Pre-fix commit: `b2aceb201e64dc8a3f426eff39f0ad83870bfa27`
- Pre-fix demonstration: not demonstrated: package load/run error at pre-fix b2aceb201e
- Related commits: `ddf2872ba3397a37a32bd35bcc0f5d7f337ec3f1`

### `tests/testthat/test-property-clonal.R::clonal grouping levels preserve factor levels and explicit order`

- Invariant: get_clonal_grouping_levels and clonal_size_data preserve factor levels and explicit order for grouping variables.
- Primary fix: `3f09e3d6f4532c18206ab4f26bcbd3ec26bd3701` (fix: keep orders (levels of factors) of grouping variables for clonal functions)
- Pre-fix commit: `98de44221b5a8be537b2dae8463a025bce085c22`
- Pre-fix demonstration: confirmed: ERRORED at pre-fix 98de44221b
- Related commits: `3f09e3d6f4532c18206ab4f26bcbd3ec26bd3701`

### `tests/testthat/test-property-clonal.R::clonal_size_data handles empty/single groupings and preserves dots in group values`

- Invariant: clonal_size_data handles empty/single groupings and preserves grouping values containing dots through pivot_longer.
- Primary fix: `8532b0e5f2c0ca6380b8f5ea4d76e990a2b1de34` (fix: enhance clonal size data function to handle empty groupings and improve data processing)
- Pre-fix commit: `e2ef88afb34e02d83cfe0d8c9fcced954536b4bf`
- Pre-fix demonstration: confirmed: ERRORED at pre-fix e2ef88afb3
- Related commits: `8532b0e5f2c0ca6380b8f5ea4d76e990a2b1de34`, `15f8e2136388663964c9eb97bcaa3963e7038c6e`, `fad7e3563c07e0da22963d6f2dcad0eb5e8ac974`

### `tests/testthat/test-property-clonal.R::ClonalScatterPlot normalization uses the maximum group total as denominator`

- Invariant: DummyClonalScatterPlot normalizes both groups by the maximum group total, keeping smaller-group coordinates well below one.
- Primary fix: `a8ae1586e0da1f4d02aa733ee5a8c4b26b41efb5` (fix(ClonalScatterPlot): normalize counts using maximum of sum counts to avoid skewed plot with imbalanced number of clones for the two groups)
- Pre-fix commit: `b5f7a749794838a52e6a4a34f7d649a400c1d451`
- Pre-fix demonstration: confirmed: FAILED at pre-fix b5f7a74979
- Related commits: `a8ae1586e0da1f4d02aa733ee5a8c4b26b41efb5`

### `tests/testthat/test-property-enrichment.R::EnrichmentPlot enrichr input falls back to inferring n_input from Genes`

- Invariant: EnrichmentPlot enrichr input infers n_input from Genes when plotthis cannot, preserving all terms and normalizing gene separators.
- Primary fix: `973324dc60841faa78ad944fe20b6a470606ea22` (fix(EnrichmentPlot): improve error handling for enrichr data preparation)
- Pre-fix commit: `a17dbae7f265e0c4df9a82dc478ca4036df80901`
- Pre-fix demonstration: not demonstrated: package load/run error at pre-fix a17dbae7f2
- Related commits: `973324dc60841faa78ad944fe20b6a470606ea22`

### `tests/testthat/test-property-enrichment.R::EnrichmentPlot top_term keeps exactly top_term rows even when significance ties`

- Invariant: EnrichmentPlot top_term returns exactly top_term unique rows even when significance values are tied.
- Primary fix: `323a24c63460d99c912da11f9d1c6c8efc66f4ab` (fix(EnrichmentPlot): ensure unique top terms in EnrichmentPlot by disabling ties in slice_min)
- Pre-fix commit: `2f0ee0e7fc450c3870792c7daadec14ae9640989`
- Pre-fix demonstration: not demonstrated: package load/run error at pre-fix 2f0ee0e7fc
- Related commits: `323a24c63460d99c912da11f9d1c6c8efc66f4ab`

### `tests/testthat/test-property-featurestat.R::FeatureStatPlot handles metadata features on objects without a reduction`

- Invariant: FeatureStatPlot plots metadata features on objects without a reduction and reports missing assay layers clearly.
- Primary fix: `96731292cc238d48827e323bbdcd6928ce84e6c6` (fix(FeatureStatPlot): plot features taken from meta.data for objects without a dimensional reduction, where cbind(object@meta.data, NULL) failed with "arguments imply differing number of rows")
- Pre-fix commit: `7213705bd07b7696ab459f886567e7dae086d1d9`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 7213705bd0
- Related commits: `96731292cc238d48827e323bbdcd6928ce84e6c6`, `ee664d5b13269e4c7285337eeb1a629e57296dac`, `84ffb481f4eed2dbb75bf64f0597a88cf76daf07`

### `tests/testthat/test-property-featurestat.R::.feature_stat_plot derives centered limits from supplied quantiles`

- Invariant: Centered limits in .feature_stat_plot derive from the supplied lower/upper quantiles rather than raw extrema.
- Primary fix: `d0f848b9a06546e2dcc2ecca8604dd80defefc4f` (fix: enhance center limit calculation with quantile bounds in FeatureStatPlot)
- Pre-fix commit: `83c2860e8daf25c5bcba0479879147675587efe7`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 83c2860e8d
- Related commits: `d0f848b9a06546e2dcc2ecca8604dd80defefc4f`

### `tests/testthat/test-property-featurestat.R::.feature_stat_plot warns and falls back to limit 1 when all values are NA`

- Invariant: All-NA feature values warn and fall back to centered limits of 1 instead of erroring.
- Primary fix: `6f2524ded0ab0239083f95dcc4b3e94ca949cc55` (fix(FeatureStatPlot): change error to warning for colorbar centering and set default center_limit)
- Pre-fix commit: `e9e7a00ec4c46b599a8753b6f27ba146597a72f9`
- Pre-fix demonstration: confirmed: ERRORED at pre-fix e9e7a00ec4
- Related commits: `6f2524ded0ab0239083f95dcc4b3e94ca949cc55`

### `tests/testthat/test-property-featurestat.R::FeatureStatPlot named feature groups become a factor with levels in given order`

- Invariant: Named feature groups become a factor with levels in the given names order and align with feature order.
- Primary fix: `d525246151181cedeeab22971ccd62c5ebf1005f` (fix(FeatureStatPlot): ensure FeatureGroups are factors with specified levels)
- Pre-fix commit: `1443199832e8c6f86566a85818ba3a8bb107c616`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 1443199832
- Related commits: `d525246151181cedeeab22971ccd62c5ebf1005f`, `b6c7102a2117843fd2a0618410531360bd0d2e12`

### `tests/testthat/test-property-featurestat.R::FeatureStatPlot default bg_cutoff is NULL and equivalent to explicit NULL`

- Invariant: FeatureStatPlot default bg_cutoff is NULL and equivalent to explicitly passing NULL.
- Primary fix: `630b92165915425f140de766e9a7660cb12fbd09` (fix(FeatureStatPlot): update bg_cutoff default value to NULL for consistency across functions)
- Pre-fix commit: `cdc35314bc9652bf0f1e6b79b0ced14813114530`
- Pre-fix demonstration: confirmed: FAILED at pre-fix cdc35314bc
- Related commits: `630b92165915425f140de766e9a7660cb12fbd09`

### `tests/testthat/test-property-featurestat.R::.feature_stat_plot feature selection handles punctuation and pivots all features`

- Invariant: Feature selection in .feature_stat_plot handles punctuation-containing names without warnings and pivots all features.
- Primary fix: `ab51d7626606eea8329e298db2638c47775b08b4` (fix(FeatureStatPlot): update pivot_longer to use all_of for column selection)
- Pre-fix commit: `7011538059a840ff5399a9b7e8fac1888297074b`
- Pre-fix demonstration: not demonstrated: PASSED at pre-fix 7011538059
- Related commits: `ab51d7626606eea8329e298db2638c47775b08b4`

### `tests/testthat/test-property-featurestat.R::.feature_stat_plot dot size ignores NA values`

- Invariant: Dot-size aggregation ignores NA values and returns a finite fraction for NA-only input.
- Primary fix: `12b50a486fb0c06dfe53dca97ad1e8bb23ef7fcf` (fix(FeatureStatPlot): handle NA values in dot size calculation)
- Pre-fix commit: `373011b1859d3d2f51ba3e86e8b5dd9a0c86245b`
- Pre-fix demonstration: not demonstrated: package load/run error at pre-fix 373011b185
- Related commits: `12b50a486fb0c06dfe53dca97ad1e8bb23ef7fcf`

### `tests/testthat/test-property-featurestat.R::.feature_stat_plot ridge plot swaps group_by/split_by instead of dropping group_by`

- Invariant: Ridge plots map group_by/split_by so an explicit group_by is kept and ident becomes split_by, rather than dropping group_by.
- Primary fix: `6b485bad7dcd889f45295fcae65e183e31c6d0a1` (fix(FeatureStatPlot): fix group_by not working for ridge plots)
- Pre-fix commit: `96436aa81fd372cfbe70d2da5ee27418a0c125ae`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 96436aa81f
- Related commits: `6b485bad7dcd889f45295fcae65e183e31c6d0a1`

### `tests/testthat/test-property-featurestat.R::.feature_stat_plot bar aggregation includes group_by and feature columns`

- Invariant: Bar aggregation groups by ident, group_by, split_by and feature, matching per-group mean values.
- Primary fix: `ca61706530015a5dd82ff5806cc845a84b0f135a` (fix: include 'group_by' in grouping for bar plot in FeatureStatPlot)
- Pre-fix commit: `98ece4b88b1f930bcca24e4ce5140c763d2d560a`
- Pre-fix demonstration: not demonstrated: package load/run error at pre-fix 98ece4b88b
- Related commits: `ca61706530015a5dd82ff5806cc845a84b0f135a`

### `tests/testthat/test-property-featurestat.R::.feature_stat_plot heatmap hides column names only for cell_type bars`

- Invariant: Heatmap hides column names only when cell_type is bars, keeping names otherwise.
- Primary fix: `3f64aafb14e79261e2276f4e053e56ffec1671fe` (fix(FeatureStatPlot): hide column names for heatmap with cell_type bars)
- Pre-fix commit: `41eb8c41e2ba5d80c44d279de6492ff83e87b996`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 41eb8c41e2
- Related commits: `3f64aafb14e79261e2276f4e053e56ffec1671fe`, `41eb8c41e2ba5d80c44d279de6492ff83e87b996`

### `tests/testthat/test-property-plots.R::ClonalCompositionPlot scale=TRUE normalizes within group for method homeo`

- Invariant: ClonalCompositionPlot with scale=TRUE normalizes values to sum to one within each group for method homeo.
- Primary fix: `6be2a4234775e2984088b6feec7b7295ffa29b16` (fix: fix 'scale = TRUE' not working for ClonalCompositionPlot with method "homeo")
- Pre-fix commit: `e033001b4d83728548a94896cb39a8458ef9bc3b`
- Pre-fix demonstration: not demonstrated: package load/run error at pre-fix e033001b4d
- Related commits: `6be2a4234775e2984088b6feec7b7295ffa29b16`

### `tests/testthat/test-property-plots.R::ClonalLengthPlot bar breaks are unnamed rounded bounds and survive missing lengths`

- Invariant: ClonalLengthPlot bar x breaks are unnamed numeric values reaching rounded observed length bounds and missing lengths do not error.
- Primary fix: `ed3bbc75510e808fbec40bdbc7ddb0cbba0e703e` (fix: adjust x-axis breaks in ClonalLengthPlot to nearest tens and handle missing breaks)
- Pre-fix commit: `603e364d8c73d41e677601a46bd8381831b52482`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 603e364d8c
- Related commits: `ed3bbc75510e808fbec40bdbc7ddb0cbba0e703e`, `96c27cfb1109c9bc7f5b3f3160314823bfbe3cde`, `c2f2ffae31f62659ebc1e51dfbe83cbc81013866`

### `tests/testthat/test-property-plots.R::ClonalVolumePlot keeps explicit grouping level order for multiple groupings`

- Invariant: ClonalVolumePlot applies explicit grouping level order for multiple groupings to the plotted factor levels.
- Primary fix: `ab082f37b3d52523a8db9900d2231c4fd82c2ea4` (fix(ClonalVolumePlot): ensure grouping_levels are simplified correctly (fixing order not working))
- Pre-fix commit: `3cbf96c7582032655e914370e1eb58dfda317295`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 3cbf96c758
- Related commits: `ab082f37b3d52523a8db9900d2231c4fd82c2ea4`

## Per-commit mapping

| sha | date | module | subject | test / reason |
|---|---|---|---|---|
| ccd0a30771 | 2026-12-08 | - | ci: fix CI resolution of archived evmix dependency (#43) | unmapped: CI workflow only (.github/workflows/main.yml). |
| d0f848b9a0 | 2026-11-25 | R/featurestatplot.R | fix: enhance center limit calculation with quantile bounds in FeatureStatPlot | tests/testthat/test-property-featurestat.R::.feature_stat_plot derives centered limits from supplied quantiles |
| 348effe41c | 2026-11-13 | R/cccplot.R | fix: update documentation for magnitude aggregation functions in CCC and enrichment plots | unmapped: Roxygen documentation/comments for magnitude aggregation only in R/cccplot.R and R/enrichmentplot.R. |
| a199ac05e8 | 2026-11-12 | - | fix: fix R 4.5 dependency resolution | unmapped: Dependency/CI resolution metadata only (DESCRIPTION). |
| 5efbbfd6db | 2026-11-12 | R/spatialplot.R | fix(spatialplot): add exportS3Method for Seurat plot functions | unmapped: NAMESPACE/roxygen S3 method export registration only for Seurat plot methods. |
| 71e66f5906 | 2026-11-08 | R/globals.R | fix(check): declare the NSE column; render notebook HTML in CI instead of committing it | unmapped: R CMD check global-variable declaration and CI/notebook documentation only. |
| ebeb75f446 | 2026-11-08 | R/enrichmentplot.R | deps: bump Giotto to latest version (#37) | unmapped: Giotto dependency/API compatibility and S3 method updates; Giotto object integration requires GiottoData fixtures. |
| 50bfbd9508 | 2026-11-08 | R/clonaldivplot.R | deps: upgrade scRepertoire to v2.7.3 (#38) | unmapped: scRepertoire v2.7.3 dependency compatibility layer and package metadata; no pure data invariant changed. |
| 2f9be52b72 | 2026-11-04 | - | ci: avoid Conda dependency when building spatial vignette (#36) | unmapped: Spatial vignette CI/dependency workaround only (vignette Rmd). |
| ab51d76266 | 2026-11-03 | R/featurestatplot.R | fix(FeatureStatPlot): update pivot_longer to use all_of for column selection | tests/testthat/test-property-featurestat.R::.feature_stat_plot feature selection handles punctuation and pivots all features |
| ee664d5b13 | 2026-09-18 | R/featurestatplot.R | fix(FeatureStatPlot): update default layer handling and documentation for plot types | tests/testthat/test-property-featurestat.R::FeatureStatPlot handles metadata features on objects without a reduction |
| 96731292cc | 2026-09-12 | R/featurestatplot.R | fix(FeatureStatPlot): plot features taken from meta.data for objects without a dimensional reduction, where cbind(object@meta.data, NULL) failed with "arguments imply differing number of rows" | tests/testthat/test-property-featurestat.R::FeatureStatPlot handles metadata features on objects without a reduction |
| 84ffb481f4 | 2026-09-08 | R/featurestatplot.R | fix(FeatureStatPlot): remove redundant in_form argument in function call | tests/testthat/test-property-featurestat.R::FeatureStatPlot handles metadata features on objects without a reduction |
| 6f2524ded0 | 2026-09-06 | R/featurestatplot.R | fix(FeatureStatPlot): change error to warning for colorbar centering and set default center_limit | tests/testthat/test-property-featurestat.R::.feature_stat_plot warns and falls back to limit 1 when all values are NA |
| 630b921659 | 2026-08-24 | R/featurestatplot.R | fix(FeatureStatPlot): update bg_cutoff default value to NULL for consistency across functions | tests/testthat/test-property-featurestat.R::FeatureStatPlot default bg_cutoff is NULL and equivalent to explicit NULL |
| 212b786c13 | 2026-08-22 | R/markersplot.R | fix(MarkersPlot): ensure gene selection maintains order and respects factor levels | unmapped: MarkersPlot gene selection preserving order and factor levels; requires Seurat FindMarkers marker tables. |
| d525246151 | 2026-08-22 | R/featurestatplot.R | fix(FeatureStatPlot): ensure FeatureGroups are factors with specified levels | tests/testthat/test-property-featurestat.R::FeatureStatPlot named feature groups become a factor with levels in given order |
| 1443199832 | 2026-08-22 | R/markersplot.R | fix(MarkersPlot): enforce object requirement when using 'each' format and improve group validation | unmapped: MarkersPlot format validation and object requirement for each format; requires Seurat FindMarkers workflow. |
| f52de16be5 | 2026-08-21 | R/markersplot.R | fix(MarkersPlot): ensure unique gene selection for top markers | unmapped: MarkersPlot unique top-marker gene selection; requires Seurat FindMarkers marker tables. |
| 6b485bad7d | 2026-08-19 | R/featurestatplot.R | fix(FeatureStatPlot): fix group_by not working for ridge plots | tests/testthat/test-property-featurestat.R::.feature_stat_plot ridge plot swaps group_by/split_by instead of dropping group_by |
| b3b1b3d9c5 | 2026-08-17 | R/clonalgeneusageplot.R | fix(ClonalGeneUsagePlot): fix passing rows_name not working for Heatmap | unmapped: ClonalGeneUsagePlot heatmap rows_name forwarding; requires scRepertoire vizGenes gene-usage tables. |
| af78dc355c | 2026-08-16 | R/markersplot.R | fix: update MarkersPlot function to replace deprecated subset_by with each, and update documentation accordingly | unmapped: MarkersPlot parameter rename (subset_by -> each) and documentation update. |
| b12aec9d77 | 2026-08-16 | R/utils.R | fix: add methods import for slot and slotNames in NAMESPACE and utils.R | unmapped: NAMESPACE/import registration for methods::slot and slotNames only. |
| caa21e8b8b | 2026-08-15 | R/utils.R | fix: add tidygraph to Suggests in DESCRIPTION and update comment in utils.R | unmapped: DESCRIPTION Suggests metadata and comment-only edit in R/utils.R. |
| 447181d431 | 2026-08-13 | R/markersplot.R | fix: update order_by parameter to use absolute log2FC in MarkersPlot function | unmapped: MarkersPlot order_by expression on Seurat differential-expression results; requires FindMarkers output. |
| ff11866463 | 2026-08-13 | R/markersplot.R | fix: set default order_by parameter to "desc(avg_log2FC)" in MarkersPlot function | unmapped: MarkersPlot default order_by expression for differential-expression results; requires FindMarkers output. |
| 3812fe97f8 | 2026-07-09 | R/clonalgeneusageplot.R | fix: adapt plot APIs/docs for plotthis 0.13 | unmapped: plotthis 0.13 row_annotation API adaptation and documentation in ClonalGeneUsagePlot. |
| c74144d100 | 2026-07-02 | R/cccplot.R | fix(CCCPlot): ensure link_width_by defaults to magnitude in linkedheatmap | unmapped: CCCPlot LinkedHeatmap link_width_by default forwarding in plotthis rendering call. |
| d69a2b4455 | 2026-07-02 | R/cccplot.R | fix(CCCPlot): clarify link_alpha usage in parameter documentation | unmapped: Roxygen documentation clarification for link_alpha in R/cccplot.R only. |
| a43eafbf0b | 2026-06-30 | R/cccplot.R | fix(CCCPlot): fix rows_split_by and columns_split_by for heatmp with method = 'interaction' | unmapped: CCCPlot interaction heatmap rows_split_by/columns_split_by forwarding in plotthis call. |
| 3f64aafb14 | 2026-06-08 | R/featurestatplot.R | fix(FeatureStatPlot): hide column names for heatmap with cell_type bars | tests/testthat/test-property-featurestat.R::.feature_stat_plot heatmap hides column names only for cell_type bars |
| 41eb8c41e2 | 2026-06-08 | R/featurestatplot.R | fix: enhance handling of heatmap and dot plot types in FeatureStatPlot function | tests/testthat/test-property-featurestat.R::.feature_stat_plot heatmap hides column names only for cell_type bars |
| 09fc4ae4c5 | 2026-06-08 | R/markersplot.R | fix: enhance gene selection logic in MarkersPlot function for heatmap and dot plots | unmapped: MarkersPlot gene-selection logic for heatmap/dot plot types; requires Seurat FindMarkers output. |
| 678884b0a8 | 2026-05-14 | - | fix(DESCRIPTION): update GiottoClass dependency to use the latest version without a specific commit | unmapped: DESCRIPTION/workflow dependency metadata only. |
| 84f7b7c199 | 2026-05-14 | - | fix(DESCRIPTION): update GiottoClass and GiottoUtils dependency versions | unmapped: DESCRIPTION dependency version metadata only. |
| 77687760fb | 2026-05-14 | - | fix(DESCRIPTION): specify exact version for drieslab/GiottoClass dependency | unmapped: DESCRIPTION dependency version metadata only. |
| b457bb7b3c | 2026-04-24 | R/cellstatplot.R | fix(CellStatPlot): ensure rows_name is set correctly for heatmap arguments | unmapped: CellStatPlot heatmap rows_name argument forwarding in plotthis call; rendering-only path. |
| 6ad5861c95 | 2026-04-23 | R/utils.R | fix: fix setting default dimreduction when "DefaultDimReduc<-` is available | unmapped: Seurat default reduction setter compatibility branch; Seurat object integration only. |
| ab8bcd747a | 2026-04-17 | R/clonalcompositionplot.R | fix(ClonalResidencyPlot): refactor segment data handling for improved readability | unmapped: Internal refactor of ClonalResidencyPlot segment data handling for readability with behaviour preserved. |
| 027f8b8643 | 2026-04-17 | R/clonalcompositionplot.R | fix(ClonalResidencyPlot): remove unused title parameter and update function usage in documentation | unmapped: Removes unused title plotting parameter and updates its documentation only. |
| 48337260e5 | 2026-04-10 | - | fix: update LLM provider model to use openai/gpt-5.4-nano in vignette | unmapped: Vignette LLM provider prompt documentation only. |
| 36b931a0c9 | 2026-04-07 | R/clonalcompositionplot.R | fix(ClonalResidencyPlot): update data selection to include unique split_by parameter for upset plots | unmapped: ClonalResidencyPlot UpSet data-selection branch; plot rendering path not observable from data-frame helpers. |
| ed3bbc7551 | 2026-03-28 | R/clonalcompositionplot.R | fix: adjust x-axis breaks in ClonalLengthPlot to nearest tens and handle missing breaks | tests/testthat/test-property-plots.R::ClonalLengthPlot bar breaks are unnamed rounded bounds and survive missing lengths |
| 603e364d8c | 2026-03-28 | R/clonalcompositionplot.R | fix: set sample identity for Seurat objects in ClonalLengthPlot function | unmapped: ClonalLengthPlot Seurat Idents sample identity assignment; Seurat-object branch. |
| ab082f37b3 | 2026-03-09 | R/clonalcompositionplot.R | fix(ClonalVolumePlot): ensure grouping_levels are simplified correctly (fixing order not working) | tests/testthat/test-property-plots.R::ClonalVolumePlot keeps explicit grouping level order for multiple groupings |
| 0cbef58981 | 2026-02-24 | R/clonalstatplot.R | fix(ClonalStatPlot): streamline xlab assignment for clarity in plots | unmapped: ClonalStatPlot xlab default assignment cosmetic cleanup only. |
| f733723314 | 2026-02-22 | R/clonalutils.R | fix(clone_selectors): ensure id column values are returned as characters | tests/testthat/test-property-clonal.R::clone selectors return id output as character regardless of id column type |
| e881b95bf2 | 2026-02-22 | R/clonalutils.R | fix(clone_selectors): make selectors work for data from clonal_size_data() | tests/testthat/test-property-clonal.R::long clonal_size_data selectors agree with wide weighted selection |
| a8ae1586e0 | 2026-02-14 | R/clonalcompositionplot.R | fix(ClonalScatterPlot): normalize counts using maximum of sum counts to avoid skewed plot with imbalanced number of clones for the two groups | tests/testthat/test-property-clonal.R::ClonalScatterPlot normalization uses the maximum group total as denominator |
| 14726d3775 | 2026-02-12 | R/clonalutils.R | fix: ensure groups are treated as factors in long format and update group_by behavior | tests/testthat/test-property-clonal.R::long clonal_size_data selectors agree with wide weighted selection |
| 8940dc2051 | 2026-02-10 | R/celldimplot.R | fix: update data binding in CellDimPlot to exclude redundant metadata columns | unmapped: CellDimPlot Seurat metadata data-binding cleanup; requires Seurat dimensional reduction input. |
| 8532b0e5f2 | 2026-02-10 | R/clonalutils.R | fix: enhance clonal size data function to handle empty groupings and improve data processing | tests/testthat/test-property-clonal.R::clonal_size_data handles empty/single groupings and preserves dots in group values |
| d8f30a65ee | 2026-02-09 | R/enrichmentplot.R | fix: update fill parameter in BarPlot function for enrichment plots (adopting plotthis v0.10.1) | unmapped: plotthis BarPlot fill argument adaptation in EnrichmentPlot rendering path only. |
| c7eca8946e | 2026-01-26 | R/celldimplot.R | fix: update condition for group_by and ident validation in CellDimPlot and CellVelocityPlot functions | unmapped: CellDimPlot/CellVelocityPlot Seurat group_by/ident validation; requires Seurat velocity/embedding context. |
| 3f09e3d6f4 | 2026-01-18 | R/clonalcompositionplot.R | fix: keep orders (levels of factors) of grouping variables for clonal functions | tests/testthat/test-property-clonal.R::clonal grouping levels preserve factor levels and explicit order |
| 391ea3f856 | 2026-01-08 | R/chat.R | fix(SCPlotterChat): correct ellipsis (non-ASCII) formatting in decision process comments to ASCII characters | unmapped: Comment/string punctuation cleanup only in SCPlotterChat decision-process comments. |
| 2e09abd6d2 | 2026-01-08 | R/chat.R | fix(SCPlotterChat): optimize the prompts for better and more accurate output | unmapped: LLM prompt wording and vignette/README documentation only. |
| eee5cecb8b | 2026-01-08 | R/chat.R | fix(SCPlotterChat): suppress plot display by redirecting to a null device | unmapped: SCPlotterChat interactive null-device plot suppression; requires live LLM/chat session. |
| 9e9b965027 | 2025-11-27 | R/markersplot.R | fix(MarkersPlot): exclude groups that failed DE analysis from plotting | unmapped: MarkersPlot filtering of groups whose Seurat FindMarkers differential-expression run failed. |
| be19eabfb5 | 2025-11-24 | R/markersplot.R | fix(MarkersPlot): handle errors when subsetting object features | unmapped: MarkersPlot error handling when subsetting Seurat object features; Seurat feature-subset path. |
| 201b0daeea | 2025-11-17 | R/clonaldivplot.R | fix(ClonalDiversityPlot): fix calculating Gini coefficient | tests/testthat/test-property-clonal.R::ClonalDiversity gini.coeff matches the Gini mean-difference definition |
| 4c756d47ba | 2025-11-12 | - | fix(conda) pin bioconductor-screpertoire version | unmapped: Conda packaging pin only (conda/meta.yaml). |
| 5208327354 | 2025-11-09 | R/markersplot.R | fix(MarkersPlot): set default value_fill to 0 for improved heatmap visualization | unmapped: MarkersPlot default heatmap value_fill option for rendering; FindMarkers-based plotting path. |
| 15f8e21363 | 2025-11-05 | R/clonalutils.R | fix(clonal_size_data): update names_sep to names_pattern for better regex handling | tests/testthat/test-property-clonal.R::clonal_size_data handles empty/single groupings and preserves dots in group values |
| 96c27cfb11 | 2025-11-05 | R/clonalcompositionplot.R | fix(ClonalLengthPlot): adjust quantile breaks calculation for bar plot | tests/testthat/test-property-plots.R::ClonalLengthPlot bar breaks are unnamed rounded bounds and survive missing lengths |
| c2f2ffae31 | 2025-11-04 | R/clonalcompositionplot.R | fix(ClonalLengthPlot): ensure quantile breaks are unname'd (actual number instead of percentile) | tests/testthat/test-property-plots.R::ClonalLengthPlot bar breaks are unnamed rounded bounds and survive missing lengths |
| 0ec407d584 | 2025-11-04 | R/clonalutils.R | fix(screp_subset): update Seurat object handling to use tidyseurat | unmapped: screp_subset Seurat/tidyseurat integration branch; list-format filtering behaviour is unchanged. |
| 2ce3f0eb23 | 2025-10-22 | R/markersplot.R | fix(MarkersPlot): swap subsetting genes and comparisons to avoid "incorrect number of dimensions" error | unmapped: MarkersPlot internal subsetting order around Seurat FindMarkers comparisons. |
| 1efff6f375 | 2025-10-17 | - | test: fix tests for top() when default order to "-.n" | unmapped: Test-only update (tests/testthat/test-clone_selectors_top.R). |
| 65fbf1e3d5 | 2025-10-16 | R/markersplot.R | fix(MarkersPlot): correct variable reference for order_by in JitterPlot function | unmapped: MarkersPlot JitterPlot order_by variable reference cleanup in plotting call. |
| 543446ae51 | 2025-10-13 | R/markersplot.R | fix(MarkersPlot): fix when ident_2 is NULL while running FindMarkers | unmapped: MarkersPlot FindMarkers comparison handling when ident_2 is NULL; Seurat DE-dependent. |
| 12b50a486f | 2025-10-12 | R/featurestatplot.R | fix(FeatureStatPlot): handle NA values in dot size calculation | tests/testthat/test-property-featurestat.R::.feature_stat_plot dot size ignores NA values |
| b6c7102a21 | 2025-09-09 | R/featurestatplot.R | fix(featurestatplot): improve feature group handling in data frame | tests/testthat/test-property-featurestat.R::FeatureStatPlot named feature groups become a factor with levels in given order |
| fad7e3563c | 2025-08-06 | R/clonalutils.R | fix(clonal_size_data): fix when grouping is not Sample | tests/testthat/test-property-clonal.R::clonal_size_data handles empty/single groupings and preserves dots in group values |
| 973324dc60 | 2025-07-25 | R/enrichmentplot.R | fix(EnrichmentPlot): improve error handling for enrichr data preparation | tests/testthat/test-property-enrichment.R::EnrichmentPlot enrichr input falls back to inferring n_input from Genes |
| e53774b083 | 2025-07-18 | R/celldimplot.R | fix(CellDimPlot/FeatureStatPlot): fix when reduction is only on a subset of cells | unmapped: Seurat reduction-subset cell alignment in CellDimPlot/FeatureStatPlot; requires reduced-dim Seurat object. |
| 323a24c634 | 2025-07-15 | R/enrichmentplot.R | fix(EnrichmentPlot): ensure unique top terms in EnrichmentPlot by disabling ties in slice_min | tests/testthat/test-property-enrichment.R::EnrichmentPlot top_term keeps exactly top_term rows even when significance ties |
| 925d6f7579 | 2025-06-25 | R/celldimplot.R | docs: add examples for velocity plot ([#11) | unmapped: Examples/documentation and CI/pkdown config only for velocity plots. |
| 542446b7f7 | 2025-06-25 | R/celldimplot.R | fix: rename velocity_embedding parameter to v_embedding in CellVelocityPlot.Seurat function | unmapped: S3 method parameter rename (velocity_embedding -> v_embedding) and docs alignment in CellVelocityPlot. |
| 2fcfc61768 | 2025-06-24 | R/spatialplot.R | fix: adjust x and y coordinates based on assay type in SpatPlot.Seurat.FOV function | unmapped: SpatPlot Seurat FOV x/y coordinate adjustment; requires Seurat spatial image object. |
| 69cd528cab | 2025-06-13 | R/spatialplot.R | chore: fix checks | unmapped: R CMD check fixes and documentation updates only (DESCRIPTION, R/spatialplot.R roxygen, man). |
| ddf2872ba3 | 2025-05-30 | R/clonalcompositionplot.R | fix: fix empty groupings for merge_clonal_groupings | tests/testthat/test-property-clonal.R::merge_clonal_groupings handles empty and multi-column groupings without row loss |
| 23dc52e74f | 2025-05-16 | - | docs: fix links for venn and upset plot references in ClonalResidencyPlot documentation | unmapped: Documentation links only in man/ClonalResidencyPlot.Rd. |
| ae3eba6484 | 2025-04-25 | - | chore: update scRepertoire dependency (BorchLab/scRepertoire#493) | unmapped: Dependency metadata only (DESCRIPTION and conda/meta.yaml). |
| ee06f0876c | 2025-04-12 | R/clonalstatplot.R | fix(ClonalOverlapPlot): adopt plotthis 0.6.2 for label in heatmap | unmapped: ClonalOverlapPlot plotthis 0.6.2 heatmap label API adaptation. |
| ba983f5abe | 2025-03-18 | R/cccplot.R | fix: fix 'split_by' not working for various plot types in CCCPlot | unmapped: CCCPlot split_by dispatch across plot types in plotthis rendering path. |
| ca61706530 | 2025-02-10 | R/featurestatplot.R | fix: include 'group_by' in grouping for bar plot in FeatureStatPlot | tests/testthat/test-property-featurestat.R::.feature_stat_plot bar aggregation includes group_by and feature columns |
| ab908c54ac | 2025-01-13 | R/clonalgeneusageplot.R | fix: handle 'split_by' parameter in ChordPlot for two genes in ClonalGeneUsagePlot | unmapped: ClonalGeneUsagePlot ChordPlot split_by handling for dual-gene rendering mode. |
| 08ae9aa7f7 | 2025-01-12 | R/clonalutils.R | fix: update documentation to use scplotter functions in examples | unmapped: Roxygen examples and documentation only in R/clonalutils.R. |
| e345b7a638 | 2025-01-12 | - | fix: update DESCRIPTION to include additional remote repository | unmapped: DESCRIPTION Remotes metadata only. |
| 6c035718a2 | 2025-01-12 | R/cccplot.R | docs: fix cross-links to plotthis functions | unmapped: Roxygen cross-link documentation only across R source comments. |
| 59c825bdbd | 2025-01-12 | R/cccplot.R | fix: fix all places using SankeyPlot to adopt plotthis 0.5.1 | unmapped: plotthis 0.5.1 SankeyPlot API migration across R sources; rendering compatibility only. |
| 75092c6ca3 | 2025-01-11 | R/cellstatplot.R | fix(CellStatPlot): update sankey plot to adopt plotthis 0.5.1 | unmapped: plotthis 0.5.1 SankeyPlot API adaptation in CellStatPlot. |
| 6be2a42347 | 2025-01-02 | R/clonalstatplot.R | fix: fix 'scale = TRUE' not working for ClonalCompositionPlot with method "homeo" | tests/testthat/test-property-plots.R::ClonalCompositionPlot scale=TRUE normalizes within group for method homeo |
| 3c78c03b42 | 2024-12-10 | R/clonaldivplot.R | fix(ClonalDiversity): fix `n_boots` not working | tests/testthat/test-property-clonal.R::ClonalDiversity bootstrap keeps one finite row per sample and n_boots=0 is deterministic |
| 7a964ee428 | 2024-11-05 | R/data.R | docs: fix URLs in README and other docs | unmapped: Documentation URLs and roxygen comments only (DESCRIPTION, R/data.R, README, man). |
| 8251d0187a | 2024-10-31 | - | docs: fix link for scRepertoire in README | unmapped: README documentation link only. |
| 180fe7ee44 | 2024-10-31 | R/clonaldivplot.R | fix: fix Some of the methods for ClonalDiversityPlot not working (#5) | tests/testthat/test-property-clonal.R::ClonalDiversity computes finite values for every supported method |
| a1608d29ac | 2024-10-14 | - | style: fix CMD check issues | unmapped: R CMD check metadata only (DESCRIPTION). |
| 88b6380508 | 2024-10-14 | - | style: fix CMD check issues | unmapped: Documentation man page only (man/pancreas_sub.Rd). |
| 33d039bf98 | 2024-10-14 | R/data.R | style: fix CMD check issues | unmapped: R CMD check/style fixes only across workflow metadata, DESCRIPTION and roxygen data docs. |
| bcb9304227 | 2024-10-14 | - | style: fix CMD check issues | unmapped: Documentation/data-check metadata only (workflow, DESCRIPTION, data, Rd). |
| f2a47d25f1 | 2024-10-14 | R/data.R | style: update .Rbuildignore and .github/workflows/main.yml to fix CMD check issues | unmapped: R CMD check/build-ignore metadata and roxygen data docs only. |
| 728e5a09ef | 2024-10-13 | R/celldimplot.R | style: fix R CMD check | unmapped: R CMD check/style fixes across roxygen comments, DESCRIPTION and metadata only. |
| 7089af7c52 | 2024-10-04 | R/cellstatplot.R | fix: fix sankey plot in CellStatPlot | unmapped: CellStatPlot SankeyPlot rendering adaptation for plotthis compatibility. |
