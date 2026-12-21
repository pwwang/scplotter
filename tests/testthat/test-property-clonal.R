test_that("clone selectors return id output as character regardless of id column type", {
    set.seed(20261216)
    n_cases <- sample(10:30, 1)
    for (ci in seq_len(n_cases)) {
        n_clones <- sample(4:25, 1)
        id_is_numeric <- sample(c(TRUE, FALSE), 1)
        ids <- if (id_is_numeric) seq_len(n_clones) + sample(0:100, 1) else paste0("cl", seq_len(n_clones))
        df <- data.frame(
            CloneID = ids,
            A = sample(0:20, n_clones, replace = TRUE),
            B = sample(0:20, n_clones, replace = TRUE),
            grp = sample(c("g1", "g2"), n_clones, replace = TRUE),
            stringsAsFactors = FALSE
        )
        n_top <- sample(1:3, 1)
        res_top <- top(n_top, data = df, id = "CloneID", group_by = "grp", in_form = "wide", output = "id")
        res_sel <- sel("A > B", data = df, id = "CloneID", in_form = "wide", output = "id", group_by = "grp")
        res_gt <- gt(A, B, data = df, id = "CloneID", in_form = "wide", output = "id", group_by = "grp")
        res_uniq <- uniq(A, B, data = df, id = "CloneID", in_form = "wide", output = "id")

        expect_type(res_top, "character")
        expect_type(res_sel, "character")
        expect_type(res_gt, "character")
        expect_type(res_uniq, "character")
        expect_equal(length(res_top), n_clones)
        expect_equal(length(res_sel), n_clones)
        expect_true(all(is.na(res_top) | res_top %in% as.character(ids)))
        expect_true(all(is.na(res_sel) | res_sel %in% as.character(ids)))
        # selected ids must be present exactly once per matching row
        tab <- table(df$grp)
        expect_equal(sum(!is.na(res_top)), sum(pmin(n_top, as.integer(tab))))
        # logical and id outputs agree on selection positions
        res_bool <- sel("A > B", data = df, id = "CloneID", in_form = "wide", output = "logical", group_by = "grp")
        expect_equal(!is.na(res_sel), as.logical(res_bool))
    }
})

test_that("long clonal_size_data selectors agree with wide weighted selection", {
    set.seed(20261216)
    n_cases <- sample(10:25, 1)
    for (ci in seq_len(n_cases)) {
        n_clones <- sample(6:18, 1)
        wide <- prop_wide_clones(n_clones, groups = c("A", "B"), max_count = 7L)
        long <- prop_size_data_long(wide, groups = c("A", "B"))
        # add a large fraction column so count (not row count) must drive selection
        long$fraction <- long$count / ave(long$count, long$group, FUN = sum)

        n_top <- sample(1:3, 1)
        w_top <- top(n_top, data = wide, group_by = NULL, id = "CloneID",
                     in_form = "wide", output = "id", order = "desc(A + B)")
        l_top <- top(n_top, data = long, id = "CloneID", group_by = NULL,
                     in_form = "long", output = "id", order = "desc(.n)")
        w_sel <- sel("A > B", data = wide, id = "CloneID", in_form = "wide", output = "id")
        l_sel <- sel("A > B", data = long, id = "CloneID", group_by = "group",
                     in_form = "long", output = "id")
        w_uniq <- uniq(A, B, data = wide, id = "CloneID", in_form = "wide", output = "id")
        l_uniq <- uniq(A, B, data = long, id = "CloneID", group_by = "group",
                       in_form = "long", output = "id")

        totals <- wide$A + wide$B
        names(totals) <- wide$CloneID
        expected_totals <- sort(unname(sort(totals, decreasing = TRUE)[seq_len(min(n_top, length(totals)))]))
        expect_equal(sort(unname(totals[unique(stats::na.omit(w_top))])), expected_totals)
        expect_equal(sort(unname(totals[unique(stats::na.omit(l_top))])), expected_totals)
        expect_setequal(unique(stats::na.omit(w_sel)), unique(stats::na.omit(l_sel)))
        expect_setequal(unique(stats::na.omit(w_uniq)), unique(stats::na.omit(l_uniq)))

        # an unused factor level in the grouping column must not break selection
        long$group <- factor(long$group, levels = c("A", "B", "Unused"))
        expect_no_error(
            sel("A > B", data = long, id = "CloneID", group_by = "group",
                in_form = "long", output = "id")
        )
    }
})

test_that("ClonalDiversity gini.coeff matches the Gini mean-difference definition", {
    set.seed(20261216)
    n_cases <- sample(10:25, 1)
    for (ci in seq_len(n_cases)) {
        n_clones <- sample(2:12, 1)
        counts <- sample(1:60, n_clones, replace = TRUE)
        data <- list(S1 = prop_clonal_df(counts, "S1"))
        got <- scplotter:::ClonalDiversity(data, method = "gini.coeff", cloneCall = "aa", chain = "both")
        ref <- prop_gini_mean_diff(counts)
        expect_equal(as.numeric(got[1, "gini.coeff"]), ref, tolerance = 1e-9)

        # invariant under permutation of clone order
        data_perm <- list(S1 = prop_clonal_df(sample(counts), "S1"))
        got_perm <- scplotter:::ClonalDiversity(data_perm, method = "gini.coeff", cloneCall = "aa", chain = "both")
        expect_equal(as.numeric(got_perm[1, "gini.coeff"]), ref, tolerance = 1e-9)

        # invariant under uniform scaling of all clone counts
        k <- sample(2:6, 1)
        data_scaled <- list(S1 = prop_clonal_df(counts * k, "S1"))
        got_scaled <- scplotter:::ClonalDiversity(data_scaled, method = "gini.coeff", cloneCall = "aa", chain = "both")
        expect_equal(as.numeric(got_scaled[1, "gini.coeff"]), ref, tolerance = 1e-9)

        # perfectly even repertoire has zero Gini coefficient
        data_even <- list(S1 = prop_clonal_df(rep(3L, n_clones), "S1"))
        got_even <- scplotter:::ClonalDiversity(data_even, method = "gini.coeff", cloneCall = "aa", chain = "both")
        expect_equal(as.numeric(got_even[1, "gini.coeff"]), 0, tolerance = 1e-12)
    }
})

test_that("ClonalDiversity computes finite values for every supported method", {
    set.seed(20261216)
    methods <- c("shannon", "gini.coeff", "inv.simpson", "norm.entropy",
                 "gini.simpson", "chao1", "ACE", "d50", "dXX")
    n_cases <- sample(10:20, 1)
    for (ci in seq_len(n_cases)) {
        n_samples <- sample(1:3, 1)
        n_clones <- sample(3:10, 1)
        mat <- matrix(sample(1:25, n_samples * n_clones, replace = TRUE),
                      nrow = n_clones, ncol = n_samples)
        data <- prop_clonal_list(mat)
        method <- sample(methods, 1)
        got <- scplotter:::ClonalDiversity(
            data, method = method, cloneCall = "aa", chain = "both", n_boots = 0
        )
        expect_equal(nrow(got), n_samples)
        expect_true(all(is.finite(got[[method]])))
        expect_equal(as.character(got$Group), names(data))
    }
})

test_that("ClonalDiversity bootstrap keeps one finite row per sample and n_boots=0 is deterministic", {
    set.seed(20261216)
    n_cases <- sample(10:20, 1)
    for (ci in seq_len(n_cases)) {
        n_samples <- sample(1:3, 1)
        n_clones <- sample(3:9, 1)
        mat <- matrix(sample(1:30, n_samples * n_clones, replace = TRUE),
                      nrow = n_clones, ncol = n_samples)
        data <- prop_clonal_list(mat)

        det <- scplotter:::ClonalDiversity(data, method = "shannon", cloneCall = "aa",
                                           chain = "both", n_boots = 0)
        expect_equal(nrow(det), n_samples)
        expect_true(all(is.finite(det$shannon)))
        expect_equal(as.character(det$Group), names(data))

        # shannon index of empirical counts: -sum(p log p)
        for (j in seq_len(n_samples)) {
            counts <- data[[j]]$CTaa
            p <- table(counts) / length(counts)
            ref <- -sum(p * log(p))
            expect_equal(det$shannon[j], ref, tolerance = 1e-9)
        }

        n_boots <- sample(1:5, 1)
        b1 <- scplotter:::ClonalDiversity(data, method = "shannon", cloneCall = "aa",
                                          chain = "both", n_boots = n_boots)
        b2 <- scplotter:::ClonalDiversity(data, method = "shannon", cloneCall = "aa",
                                          chain = "both", n_boots = n_boots)
        expect_equal(nrow(b1), n_samples)
        expect_true(all(is.finite(b1$shannon)))
        expect_equal(as.character(b1$Group), names(data))
        expect_equal(b1$shannon, b2$shannon)
    }
})

test_that("merge_clonal_groupings handles empty and multi-column groupings without row loss", {
    set.seed(20261216)
    n_cases <- sample(10:25, 1)
    for (ci in seq_len(n_cases)) {
        n_samples <- sample(1:4, 1)
        sizes <- matrix(sample(0:5, 6 * n_samples, replace = TRUE), nrow = 6, ncol = n_samples)
        data <- prop_clonal_list(sizes, sample_names = paste0("P", seq_len(n_samples)))
        data <- lapply(data, function(d) {
            if (nrow(d) > 0) {
                d$Type <- sample(c("L", "B"), nrow(d), replace = TRUE)
                d$Subject <- sample(c("X", "Y"), nrow(d), replace = TRUE)
            } else {
                d$Type <- character()
                d$Subject <- character()
            }
            d
        })
        nrows_before <- vapply(data, nrow, integer(1))

        empty <- scplotter:::merge_clonal_groupings(data, character(0))
        expect_equal(names(empty), names(data))
        expect_equal(vapply(empty, nrow, integer(1)), nrows_before)
        for (nm in names(empty)) {
            expect_true(all(empty[[nm]]$.group == ""))
            expect_equal(unique(empty[[nm]]$Sample), nm)
        }

        expected_group <- lapply(data, function(d) {
            if (nrow(d) > 0) paste(d$Type, d$Subject, sep = " // ") else character()
        })
        merged <- scplotter:::merge_clonal_groupings(data, c("Type", "Subject"), sep = " // ")
        expect_equal(names(merged), names(data))
        expect_equal(vapply(merged, nrow, integer(1)), nrows_before)
        for (nm in names(merged)) {
            d <- merged[[nm]]
            if (nrow(d) > 0) {
                expect_equal(as.character(d$.group), expected_group[[nm]])
                expect_false("Type" %in% colnames(d))
                expect_false("Subject" %in% colnames(d))
            }
        }
    }
})

test_that("clonal grouping levels preserve factor levels and explicit order", {
    set.seed(20261216)
    n_cases <- sample(10:20, 1)
    for (ci in seq_len(n_cases)) {
        n_samples <- sample(2:4, 1)
        lv <- sample(c("L", "B", "M"), sample(2:3, 1))
        sizes <- matrix(sample(1:5, 4 * n_samples, replace = TRUE), nrow = 4, ncol = n_samples)
        data <- prop_clonal_list(sizes, sample_names = paste0("S", seq_len(n_samples)))
        for (nm in names(data)) {
            d <- data[[nm]]
            d$Type <- factor(rep(lv, length.out = nrow(d)), levels = lv)
            data[[nm]] <- d
        }
        lev <- scplotter:::get_clonal_grouping_levels(data, c("Sample", "Type"))
        expect_equal(lev$Sample, names(data))
        expect_equal(lev$Type, lv)

        rev_lv <- rev(lv)
        lev2 <- scplotter:::get_clonal_grouping_levels(
            data, c("Sample", "Type"), order = list(Type = rev_lv)
        )
        expect_equal(lev2$Type, rev_lv)
        expect_equal(lev2$Sample, names(data))

        sized <- scplotter:::clonal_size_data(data, "aa", "both", c("Sample", "Type"), NULL)
        expect_true(is.factor(sized$Type))
        expect_equal(levels(sized$Type), lv)
        expect_true(is.factor(sized$Sample))
        expect_equal(levels(sized$Sample), names(data))
        expect_true(all(sized$count > 0))
        # fractions sum to one within each group
        sums <- tapply(sized$fraction, paste(sized$Sample, sized$Type), sum)
        expect_true(all(abs(sums - 1) < 1e-8))
    }
})

test_that("clonal_size_data handles empty/single groupings and preserves dots in group values", {
    set.seed(20261216)
    n_cases <- sample(10:20, 1)
    for (ci in seq_len(n_cases)) {
        n_samples <- sample(1:3, 1)
        n_clones <- sample(3:8, 1)
        mat <- matrix(sample(0:6, n_clones * n_samples, replace = TRUE), nrow = n_clones, ncol = n_samples)
        mat[1, ] <- mat[1, ] + 1L # ensure at least one clone
        data <- prop_clonal_list(mat, sample_names = paste0("S", seq_len(n_samples)))

        # no grouping: all cells pooled into a single .group and fractions = count / total
        pooled <- scplotter:::clonal_size_data(data, "aa", "both", character(0), NULL)
        rs <- rowSums(mat)
        keep_clones <- rs > 0
        total_counts <- sort(rs[keep_clones])
        expected <- data.frame(
            CloneID = paste0("clon", seq_along(rs))[keep_clones][order(rs[keep_clones])],
            count = as.numeric(total_counts),
            stringsAsFactors = FALSE
        )
        got <- pooled[order(pooled$count), c("CloneID", "count")]
        rownames(got) <- NULL
        rownames(expected) <- NULL
        expect_equal(as.character(got$CloneID), expected$CloneID)
        expect_equal(as.numeric(got$count), as.numeric(expected$count))
        expect_equal(sum(pooled$fraction), 1, tolerance = 1e-8)

        # grouping values containing "." must round-trip unchanged through pivot_longer
        dots <- c("A.1", "B.2", "C.3")[seq_len(min(3, n_samples))]
        names(data) <- dots
        for (j in seq_along(dots)) data[[j]]$Sample <- dots[j]
        sized <- scplotter:::clonal_size_data(data, "aa", "both", "Sample", NULL)
        expect_setequal(as.character(unique(sized$Sample)), dots)
        expect_equal(sum(sized$count), sum(mat))
    }
})

test_that("ClonalScatterPlot normalization uses the maximum group total as denominator", {
    set.seed(20261216)
    n_cases <- sample(10:20, 1)
    for (ci in seq_len(n_cases)) {
        n_clones <- sample(4:15, 1)
        df <- data.frame(
            CloneID = paste0("C", seq_len(n_clones)),
            group = rep(c("G1", "G2"), each = n_clones),
            count = c(sample(20:60, n_clones, replace = TRUE),
                      sample(1:4, n_clones, replace = TRUE)),
            stringsAsFactors = FALSE
        )
        df$fraction <- df$count / ave(df$count, df$group, FUN = sum)
        df$group <- factor(df$group, levels = c("G1", "G2"))
        captured <- NULL
        local_mocked_bindings(
            ScatterPlot = function(data, ...) {
                captured <<- data
                prop_dummy_ggplot()
            },
            .package = "scplotter"
        )
        res <- suppressWarnings(scplotter:::DummyClonalScatterPlot(
            df, group_by = "group", scatter_cor = "pearson", size_by = "max"
        ))
        expect_s3_class(res, "ggplot")
        expect_false(is.null(captured))
        expect_true(all(c("G1", "G2") %in% names(captured)))
        # smaller group is normalized by the larger group's total and stays well below 1
        expect_true(max(captured$G2, na.rm = TRUE) < 0.5)
        expect_true(all(captured$G1 > 0 & captured$G2 > 0))
    }
})
