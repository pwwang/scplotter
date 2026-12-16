test_that("ClonalCompositionPlot scale=TRUE normalizes within group for method homeo", {
    set.seed(20261216)
    n_cases <- sample(5:10, 1)
    for (ci in seq_len(n_cases)) {
        n_samples <- sample(2:3, 1)
        n_clones <- sample(4:8, 1)
        mat <- matrix(sample(0:8, n_clones * n_samples, replace = TRUE),
                      nrow = n_clones, ncol = n_samples)
        mat[1, ] <- mat[1, ] + 1L
        data <- prop_clonal_list(mat, sample_names = paste0("S", seq_len(n_samples)))
        for (j in seq_along(data)) {
            d <- data[[j]]
            d$Type <- factor(sample(c("L", "B"), nrow(d), replace = TRUE), levels = c("L", "B"))
            data[[j]] <- d
        }
        captured <- NULL
        local_mocked_bindings(
            BarPlot = function(data, ...) {
                captured <<- list(data = data, ...)
                "bar"
            },
            .package = "scplotter"
        )
        res <- suppressWarnings(ClonalCompositionPlot(
            data, clone_call = "aa", method = "homeo",
            group_by = "Type", plot_type = "bar", scale = TRUE
        ))
        expect_equal(res, "bar")
        expect_false(is.null(captured))
        sums <- tapply(captured$data$.values, captured$data$Type, sum)
        expect_true(all(abs(sums - 1) < 1e-8))
    }
})

test_that("ClonalLengthPlot bar breaks are unnamed rounded bounds and survive missing lengths", {
    set.seed(20261216)
    n_cases <- sample(10:18, 1)
    for (ci in seq_len(n_cases)) {
        n_samples <- sample(1:2, 1)
        data <- lapply(seq_len(n_samples), function(j) {
            len <- sample(3:47, 15, replace = TRUE)
            ids <- vapply(len, function(l) paste0(strrep("A", l), "_", j, "_", sample(1:9, 1)), character(1))
            data.frame(
                barcode = paste0("b", seq_along(ids)),
                sample = paste0("S", j),
                Sample = paste0("S", j),
                CTaa = ids,
                CTgene = ids,
                CTnt = ids,
                CTstrict = ids,
                stringsAsFactors = FALSE
            )
        })
        names(data) <- paste0("S", seq_len(n_samples))
        x_nbreaks <- sample(3:6, 1)
        expect_no_error(
            p <- ClonalLengthPlot(
                data, clone_call = "aa", chain = "both",
                plot_type = "bar", x_nbreaks = x_nbreaks, group_by = "Sample"
            )
        )
        expect_true(inherits(p, "ggplot"))
        sc <- p$scales$get_scales("x")
        expect_false(is.null(sc))
        breaks <- sc$breaks
        merged <- scplotter:::merge_clonal_groupings(data, "Sample")
        lens <- scRepertoire::clonalLength(
            merged, cloneCall = "aa", chain = "both", group.by = ".group", exportTable = TRUE
        )$length
        expect_true(is.numeric(breaks))
        expect_null(names(breaks))
        expect_equal(length(breaks), x_nbreaks + 1L)
        expect_equal(min(breaks), floor(min(lens) / 10) * 10)
        expect_equal(max(breaks), ceiling(max(lens) / 10) * 10)
        expect_true(all(diff(breaks) >= 0))
    }
})


test_that("ClonalVolumePlot keeps explicit grouping level order for multiple groupings", {
    set.seed(20261216)
    n_cases <- sample(5:10, 1)
    for (ci in seq_len(n_cases)) {
        n_samples <- sample(2:3, 1)
        n_clones <- sample(3:6, 1)
        mat <- matrix(sample(1:6, n_clones * n_samples, replace = TRUE),
                      nrow = n_clones, ncol = n_samples)
        data <- prop_clonal_list(mat, sample_names = paste0("S", seq_len(n_samples)))
        for (j in seq_along(data)) {
            d <- data[[j]]
            d$Type <- factor(sample(c("L", "B"), nrow(d), replace = TRUE), levels = c("L", "B"))
            d$Subject <- factor(sample(c("X", "Y"), nrow(d), replace = TRUE), levels = c("X", "Y"))
            data[[j]] <- d
        }
        captured <- NULL
        local_mocked_bindings(
            BarPlot = function(data, ...) {
                captured <<- list(data = data, ...)
                "bar"
            },
            .package = "scplotter"
        )
        res <- suppressWarnings(ClonalVolumePlot(
            data, clone_call = "aa", x = c("Type", "Subject"), plot_type = "bar",
            order = list(Type = c("B", "L"), Subject = c("Y", "X"))
        ))
        expect_equal(res, "bar")
        expect_false(is.null(captured))
        expect_true(is.factor(captured$data$Type))
        expect_true(is.factor(captured$data$Subject))
        expect_equal(levels(captured$data$Type), c("B", "L"))
        expect_equal(levels(captured$data$Subject), c("Y", "X"))
    }
})
