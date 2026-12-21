test_that("FeatureStatPlot handles metadata features on objects without a reduction", {
    skip_if_not_installed("Seurat")
    suppressPackageStartupMessages(library(Seurat))
    set.seed(20261216)
    n_cases <- sample(10:18, 1)
    for (ci in seq_len(n_cases)) {
        n_genes <- sample(10:25, 1)
        n_cells <- sample(12:30, 1)
        mat <- matrix(
            rpois(n_genes * n_cells, lambda = sample(1:8, 1)),
            nrow = n_genes,
            dimnames = list(paste0("gene", seq_len(n_genes)), paste0("cell", seq_len(n_cells)))
        )
        obj <- suppressWarnings(CreateSeuratObject(mat))
        obj$meta_num <- runif(n_cells, 0, 10)
        obj$Sample <- sample(c("A", "B", "C"), n_cells, replace = TRUE)
        feat <- sample(c("nCount_RNA", "meta_num"), 1)
        plot_type <- sample(c("violin", "box", "bar"), 1)
        expect_no_error(
            p <- FeatureStatPlot(
                obj, features = feat, ident = "Sample",
                group_by = "Sample", plot_type = plot_type
            )
        )
        expect_true(inherits(p, "ggplot"))
        expect_error(
            suppressWarnings(FeatureStatPlot(
                obj, features = "gene1", ident = "Sample",
                group_by = "Sample", plot_type = "violin"
            )),
            "does not have any data in layer 'data'"
        )
    }
})

test_that(".feature_stat_plot derives centered limits from supplied quantiles", {
    set.seed(20261216)
    n_cases <- sample(10:20, 1)
    for (ci in seq_len(n_cases)) {
        n_cells <- sample(20:50, 1)
        df <- data.frame(
            grp = sample(c("A", "B"), n_cells, replace = TRUE),
            f1 = rnorm(n_cells, 0, sample(1:5, 1)),
            f2 = rnorm(n_cells, 0, sample(1:5, 1)),
            stringsAsFactors = FALSE
        )
        # inject a large outlier to distinguish raw max from a quantile bound
        df$f1[sample(n_cells, 1)] <- sample(c(50, 100, 200), 1)
        vals <- as.matrix(df[, c("f1", "f2")])
        vals <- vals[is.finite(vals)]
        lower_q <- sample(c(0, 0.05, 0.1), 1)
        upper_q <- sample(c(0.5, 0.9, 0.95), 1)
        expected <- max(abs(stats::quantile(vals, c(lower_q, upper_q))))
        captured <- NULL
        local_mocked_bindings(
            Heatmap = function(...) {
                captured <<- list(...)
                "heatmap"
            },
            .package = "scplotter"
        )
        res <- scplotter:::.feature_stat_plot(
            data = df, features = c("f1", "f2"), plot_type = "heatmap",
            should_shrink = FALSE, should_pivot = FALSE, downsample = NULL,
            ident = "grp", center_zero = TRUE,
            lower_quantile = lower_q, upper_quantile = upper_q
        )
        expect_equal(res, "heatmap")
        expect_equal(captured$lower_cutoff, -expected, tolerance = 1e-10)
        expect_equal(captured$upper_cutoff, expected, tolerance = 1e-10)
    }
})

test_that(".feature_stat_plot warns and falls back to limit 1 when all values are NA", {
    set.seed(20261216)
    n_cases <- sample(10:15, 1)
    for (ci in seq_len(n_cases)) {
        n_cells <- sample(5:20, 1)
        df <- data.frame(
            grp = sample(c("A", "B"), n_cells, replace = TRUE),
            f1 = NA_real_,
            f2 = NA_real_,
            stringsAsFactors = FALSE
        )
        captured <- NULL
        local_mocked_bindings(
            Heatmap = function(...) {
                captured <<- list(...)
                "heatmap"
            },
            .package = "scplotter"
        )
        expect_warning(
            res <- scplotter:::.feature_stat_plot(
                data = df, features = c("f1", "f2"), plot_type = "heatmap",
                should_shrink = FALSE, should_pivot = FALSE, downsample = NULL,
                ident = "grp", center_zero = TRUE
            ),
            "Cannot center colorbar at zero"
        )
        expect_equal(res, "heatmap")
        expect_equal(captured$lower_cutoff, -1)
        expect_equal(captured$upper_cutoff, 1)
    }
})

test_that("FeatureStatPlot named feature groups become a factor with levels in given order", {
    set.seed(20261216)
    n_cases <- sample(10:15, 1)
    for (ci in seq_len(n_cases)) {
        n_groups <- sample(2:4, 1)
        n_cells <- sample(8:20, 1)
        df <- data.frame(
            grp = sample(c("A", "B"), n_cells, replace = TRUE),
            stringsAsFactors = FALSE
        )
        group_names <- paste0("G", seq_len(n_groups))
        features <- setNames(lapply(seq_len(n_groups), function(i) {
            cols <- paste0("f", i, "_", seq_len(sample(1:3, 1)))
            for (cc in cols) df[[cc]] <<- rnorm(n_cells)
            cols
        }), group_names)
        captured <- NULL
        local_mocked_bindings(
            Heatmap = function(...) {
                captured <<- list(...)
                "heatmap"
            },
            .package = "scplotter"
        )
        res <- scplotter:::.feature_stat_plot(
            data = df, features = features, plot_type = "heatmap",
            should_shrink = FALSE, should_pivot = TRUE, downsample = NULL,
            ident = "grp", center_zero = FALSE
        )
        expect_equal(res, "heatmap")
        fg <- captured$rows_data[[captured$rows_split_name]]
        expect_true(is.factor(fg))
        expect_equal(levels(fg), group_names)
        expect_equal(as.character(fg), rep(group_names, vapply(features, length, integer(1))))
    }
})

test_that("FeatureStatPlot default bg_cutoff is NULL and equivalent to explicit NULL", {
    expect_null(eval(formals(FeatureStatPlot)$bg_cutoff))
    expect_identical(eval(formals(FeatureStatPlot)$bg_cutoff), NULL)
    # explicit NULL and default produce the same call form
    f <- function(bg_cutoff = NULL) list(bg_cutoff = bg_cutoff)
    expect_null(formals(FeatureStatPlot)$bg_cutoff)
    expect_equal(f(), f(NULL))
})

test_that(".feature_stat_plot feature selection handles punctuation and pivots all features", {
    set.seed(20261216)
    n_cases <- sample(10:15, 1)
    for (ci in seq_len(n_cases)) {
        n_cells <- sample(6:20, 1)
        df <- data.frame(
            grp = sample(c("A", "B"), n_cells, replace = TRUE),
            `gene-1` = rnorm(n_cells),
            `gene.2` = rnorm(n_cells),
            check.names = FALSE
        )
        captured <- NULL
        local_mocked_bindings(
            ViolinPlot = function(data, ...) {
                captured <<- list(data = data, ...)
                "violin"
            },
            .package = "scplotter"
        )
        res <- expect_no_warning(scplotter:::.feature_stat_plot(
            data = df, features = c("gene-1", "gene.2"), plot_type = "violin",
            should_shrink = FALSE, should_pivot = TRUE, downsample = NULL,
            ident = "grp", center_zero = FALSE
        ))
        expect_equal(res, "violin")
        expect_equal(nrow(captured$data), 2L * n_cells)
        expect_setequal(as.character(captured$data$.features), c("gene-1", "gene.2"))
    }
})

test_that(".feature_stat_plot dot size ignores NA values", {
    set.seed(20261216)
    n_cases <- sample(10:15, 1)
    for (ci in seq_len(n_cases)) {
        n_cells <- sample(6:15, 1)
        df <- data.frame(
            grp = sample(c("A", "B"), n_cells, replace = TRUE),
            f1 = rnorm(n_cells),
            f2 = rnorm(n_cells),
            stringsAsFactors = FALSE
        )
        df$f1[sample(n_cells, 1)] <- NA_real_
        df$f1[1] <- 2
        df$f1[2] <- 0
        df$f1[3] <- NA_real_
        captured <- NULL
        local_mocked_bindings(
            Heatmap = function(...) {
                captured <<- list(...)
                "dot"
            },
            .package = "scplotter"
        )
        res <- scplotter:::.feature_stat_plot(
            data = df, features = c("f1", "f2"), plot_type = "dot",
            should_shrink = FALSE, should_pivot = FALSE, downsample = NULL,
            ident = "grp", center_zero = FALSE
        )
        expect_equal(res, "dot")
        expect_true(is.function(captured$dot_size))
        expect_equal(captured$dot_size(c(1, 2, NA, 0)), 0.5)
        expect_true(is.finite(captured$dot_size(c(NA_real_, NA_real_))))
    }
})

test_that(".feature_stat_plot ridge plot swaps group_by/split_by instead of dropping group_by", {
    set.seed(20261216)
    n_cases <- sample(10:15, 1)
    for (ci in seq_len(n_cases)) {
        n_cells <- sample(8:20, 1)
        df <- data.frame(
            ident = sample(c("C1", "C2"), n_cells, replace = TRUE),
            other = sample(c("X", "Y", "Z"), n_cells, replace = TRUE),
            f1 = rnorm(n_cells),
            f2 = rnorm(n_cells),
            stringsAsFactors = FALSE
        )
        captured <- NULL
        local_mocked_bindings(
            RidgePlot = function(data, ...) {
                captured <<- list(data = data, ...)
                "ridge"
            },
            .package = "scplotter"
        )
        res <- scplotter:::.feature_stat_plot(
            data = df, features = c("f1", "f2"), plot_type = "ridge",
            should_shrink = FALSE, should_pivot = FALSE, downsample = NULL,
            ident = "ident", group_by = "other", center_zero = FALSE
        )
        expect_equal(res, "ridge")
        expect_equal(captured$group_by, "other")
        expect_equal(captured$split_by, "ident")

        res2 <- scplotter:::.feature_stat_plot(
            data = df, features = c("f1", "f2"), plot_type = "ridge",
            should_shrink = FALSE, should_pivot = FALSE, downsample = NULL,
            ident = "ident", center_zero = FALSE
        )
        expect_equal(res2, "ridge")
        expect_equal(captured$group_by, "ident")
    }
})

test_that(".feature_stat_plot bar aggregation includes group_by and feature columns", {
    set.seed(20261216)
    n_cases <- sample(10:15, 1)
    for (ci in seq_len(n_cases)) {
        n_cells <- sample(10:25, 1)
        df <- data.frame(
            ident = sample(c("C1", "C2"), n_cells, replace = TRUE),
            grp = sample(c("X", "Y"), n_cells, replace = TRUE),
            f1 = rnorm(n_cells),
            f2 = rnorm(n_cells),
            stringsAsFactors = FALSE
        )
        captured <- NULL
        local_mocked_bindings(
            BarPlot = function(data, ...) {
                captured <<- list(data = data, ...)
                "bar"
            },
            .package = "scplotter"
        )
        res <- scplotter:::.feature_stat_plot(
            data = df, features = c("f1", "f2"), plot_type = "bar",
            should_shrink = FALSE, should_pivot = TRUE, downsample = NULL,
            ident = "ident", group_by = "grp", agg = mean, center_zero = FALSE
        )
        expect_equal(res, "bar")
        long <- data.frame(
            ident = rep(df$ident, 2L),
            grp = rep(df$grp, 2L),
            .features = rep(c("f1", "f2"), each = nrow(df)),
            .value = c(df$f1, df$f2),
            stringsAsFactors = FALSE
        )
        expected <- stats::aggregate(.value ~ ident + grp + .features, data = long, FUN = mean)
        expect_equal(nrow(captured$data), nrow(expected))
        m <- merge(captured$data, expected,
                   by = c("ident", "grp", ".features"), suffixes = c(".got", ".exp"))
        expect_equal(nrow(m), nrow(expected))
        expect_equal(m$.value.got, m$.value.exp, tolerance = 1e-8)
    }
})

test_that(".feature_stat_plot heatmap hides column names only for cell_type bars", {
    set.seed(20261216)
    n_cases <- sample(10:15, 1)
    for (ci in seq_len(n_cases)) {
        n_cells <- sample(8:18, 1)
        df <- data.frame(
            grp = sample(c("A", "B", "C"), n_cells, replace = TRUE),
            f1 = rnorm(n_cells),
            f2 = rnorm(n_cells),
            stringsAsFactors = FALSE
        )
        captured <- NULL
        local_mocked_bindings(
            Heatmap = function(...) {
                captured <<- list(...)
                "heatmap"
            },
            .package = "scplotter"
        )
        res <- scplotter:::.feature_stat_plot(
            data = df, features = c("f1", "f2"), plot_type = "heatmap",
            should_shrink = FALSE, should_pivot = FALSE, downsample = NULL,
            ident = "grp", cell_type = "bars", center_zero = FALSE
        )
        expect_equal(res, "heatmap")
        expect_false(captured$show_column_names)
        res2 <- scplotter:::.feature_stat_plot(
            data = df, features = c("f1", "f2"), plot_type = "heatmap",
            should_shrink = FALSE, should_pivot = FALSE, downsample = NULL,
            ident = "grp", center_zero = FALSE
        )
        expect_equal(res2, "heatmap")
        expect_true(captured$show_column_names)
    }
})
