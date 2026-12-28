test_that("require_pkg() succeeds invisibly for installed packages and errors clearly otherwise", {
    expect_invisible(expect_true(require_pkg("base")))

    expect_error(
        require_pkg("scplotterNonExistentPkgXYZ", context = "to run a test check"),
        regexp = "Package 'scplotterNonExistentPkgXYZ' is required to run a test check.*install\\.packages\\(\"scplotterNonExistentPkgXYZ\"\\)"
    )

    expect_error(
        require_pkg("scplotterNonExistentBiocXYZ", context = "for a Bioc check", bioc = TRUE),
        regexp = "Package 'scplotterNonExistentBiocXYZ' is required for a Bioc check.*BiocManager::install\\(\"scplotterNonExistentBiocXYZ\"\\)"
    )

    expect_error(
        require_pkg(
            "scplotterNonExistentMetaXYZ",
            context = "to combine p-values",
            extra = 'BiocManager::install(c("multtest", "metap"))'
        ),
        regexp = "BiocManager::install\\(c\\(\"multtest\", \"metap\"\\)\\)"
    )
})

test_that("CCCPlot() guards metap with BiocManager install guidance when unavailable", {
    ccc_df <- data.frame(
        source = c("A", "A"),
        target = c("B", "B"),
        ligand = c("L1", "L2"),
        receptor = c("R1", "R2"),
        magnitude = c(1.0, 2.0),
        specificity = c(0.01, 0.05)
    )

    seen <- NULL
    local_mocked_bindings(
        require_pkg = function(pkg, context = NULL, bioc = FALSE, extra = NULL) {
            seen <<- list(pkg = pkg, context = context, bioc = bioc, extra = extra)
            if (identical(pkg, "metap")) {
                stop(
                    sprintf(
                        "Package '%s' is required %s, but it is not installed. Install it with:\n  %s",
                        pkg, context, extra
                    ),
                    call. = FALSE
                )
            }
            invisible(TRUE)
        },
        .package = "scplotter"
    )

    expect_error(
        CCCPlot(ccc_df, plot_type = "dot"),
        regexp = "Package 'metap' is required.*BiocManager::install\\(c\\(\"multtest\", \"metap\"\\)\\)"
    )
    expect_identical(seen$pkg, "metap")
    expect_match(seen$extra, "multtest")
})

test_that("CCCPlot() handles magnitude = NULL in aggregation mode", {
    ccc_df <- data.frame(
        source = c("A", "A"),
        target = c("B", "B"),
        ligand = c("L1", "L2"),
        receptor = c("R1", "R2"),
        magnitude = c(1.0, 2.0),
        specificity = c(0.01, 0.05)
    )
    p <- CCCPlot(ccc_df, plot_type = "dot", magnitude = NULL, specificity = "specificity")
    expect_s3_class(p, "ggplot")
})

test_that("optional dependency guards fire in MarkersPlot(), SCPlotterChat, and h5ad/Giotto paths", {
    expect_guarded <- function(expr, expected_pkg, expected_extra = NULL) {
        seen <- NULL
        local_mocked_bindings(
            require_pkg = function(pkg, context = NULL, bioc = FALSE, extra = NULL) {
                seen <<- list(pkg = pkg, context = context, bioc = bioc, extra = extra)
                stop(paste0("MISSING:", pkg), call. = FALSE)
            },
            .package = "scplotter"
        )
        expect_error(expr, regexp = paste0("MISSING:", expected_pkg))
        expect_identical(seen$pkg, expected_pkg)
        if (!is.null(expected_extra)) {
            expect_match(seen$extra, expected_extra, fixed = TRUE)
        }
    }

    expect_guarded(
        SCPlotterChat$new(provider = NULL),
        "tidyprompt",
        "KennispuntTwente/tidyprompt"
    )

    expect_guarded(
        CellDimPlot("dummy.h5ad", group_by = "cluster"),
        "hdf5r"
    )
    expect_guarded(
        CellVelocityPlot("dummy.h5ad", reduction = "pca", v_reduction = "vel"),
        "hdf5r"
    )
    expect_guarded(
        CellStatPlot("dummy.h5ad", ident = "cluster"),
        "hdf5r"
    )
    expect_guarded(
        FeatureStatPlot("dummy.h5ad", features = "G1", ident = "cluster"),
        "hdf5r"
    )

    fake_giotto <- structure(list(), class = "giotto")
    expect_guarded(
        CellDimPlot(fake_giotto, group_by = "cluster"),
        "GiottoClass",
        "giotto-suite/GiottoClass"
    )
    expect_guarded(
        CellVelocityPlot(fake_giotto, reduction = "pca", v_reduction = "vel"),
        "GiottoClass",
        "giotto-suite/GiottoClass"
    )
    expect_guarded(
        CellStatPlot(fake_giotto, ident = "cluster"),
        "GiottoClass",
        "giotto-suite/GiottoClass"
    )
    expect_guarded(
        FeatureStatPlot(fake_giotto, features = "G1", ident = "cluster"),
        "GiottoClass",
        "giotto-suite/GiottoClass"
    )
    expect_guarded(
        SpatPlot(fake_giotto, group_by = "cluster"),
        "GiottoClass",
        "giotto-suite/GiottoClass"
    )

    markers <- data.frame(
        gene = c("A", "A", "B"),
        comparison = rep("G1:G2M", 3),
        avg_log2FC = c(1, 2, 3),
        pct.1 = c(0.9, 0.8, 0.7),
        pct.2 = c(0.1, 0.1, 0.2),
        p_val = c(0.01, 0.02, 1e-5),
        p_val_adj = c(0.01, 0.02, 1e-5)
    )
    expect_guarded(
        MarkersPlot(
            markers, plot_type = "heatmap_log2fc", each = "comparison",
            cutoff = 0.05, show_labels = TRUE, sig_mark = "{}"
        ),
        "metap",
        'BiocManager::install(c("multtest", "metap"))'
    )
    expect_guarded(
        MarkersPlot(
            markers[2:3, ], plot_type = "dot_log2fc", each = "comparison",
            order_by = NULL
        ),
        "ComplexHeatmap"
    )
    expect_guarded(
        screp_subset(structure(list(), class = "Seurat"), "a == 1"),
        "tidyseurat"
    )
    # Build H5Group objects for the h5group_to_matrix() guards. When hdf5r is
    # installed, use real H5Group objects from a temporary HDF5 file: a list-based
    # fake with class "H5Group" hits hdf5r's names.H5Group S3 method once hdf5r
    # is loaded (e.g. by an earlier test file) and fails with "attempt to apply
    # non-function" before any guard is reached.
    if (requireNamespace("hdf5r", quietly = TRUE)) {
        tf <- tempfile(fileext = ".h5")
        h5 <- hdf5r::H5File$new(tf, mode = "w")
        on.exit({
            try(h5$close_all(), silent = TRUE)
            unlink(tf)
        }, add = TRUE)

        h5_no_shape <- h5$create_group("no_shape")
        h5_no_shape$create_dataset("data", robj = 1)
        h5_no_shape$create_dataset("indices", robj = 0L)
        h5_no_shape$create_dataset("indptr", robj = c(0L, 1L))
        expect_guarded(
            h5group_to_matrix(h5_no_shape),
            "hdf5r"
        )

        h5_with_shape <- h5$create_group("with_shape")
        h5_with_shape$create_dataset("data", robj = 1)
        h5_with_shape$create_dataset("indices", robj = 0L)
        h5_with_shape$create_dataset("indptr", robj = c(0L, 1L))
        h5_with_shape$create_dataset("shape", robj = c(1L, 1L))
        expect_guarded(
            h5group_to_matrix(h5_with_shape),
            "Matrix"
        )
    } else {
        fake_h5_no_shape <- structure(
            list(data = 1, indices = 0, indptr = c(0, 1)),
            class = "H5Group"
        )
        expect_guarded(
            h5group_to_matrix(fake_h5_no_shape),
            "hdf5r"
        )
        fake_h5_with_shape <- structure(
            list(
                data = list(read = function() 1),
                indices = list(read = function() 0),
                indptr = list(read = function() c(0, 1)),
                shape = list(read = function() c(1, 1))
            ),
            class = "H5Group"
        )
        expect_guarded(
            h5group_to_matrix(fake_h5_with_shape),
            "Matrix"
        )
    }
})

test_that("DESCRIPTION Suggests declares all optional packages used in R/", {
    desc_path <- testthat::test_path("..", "..", "DESCRIPTION")
    if (!file.exists(desc_path)) {
        desc_path <- system.file("DESCRIPTION", package = "scplotter")
    }
    suggests_raw <- read.dcf(desc_path, fields = "Suggests")[1, "Suggests"]
    suggests_pkgs <- trimws(sub("\\s*\\(.*\\)$", "", strsplit(suggests_raw, ",")[[1]]))

    expected <- c(
        "tidyseurat", "metap", "ComplexHeatmap", "GiottoClass", "tidyprompt",
        "hdf5r", "terra", "igraph", "data.table", "Matrix"
    )
    expect_true(all(expected %in% suggests_pkgs), info = paste(
        "Missing from Suggests:",
        paste(setdiff(expected, suggests_pkgs), collapse = ", ")
    ))
})
