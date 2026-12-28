test_that("INV-1 and()/or() follow Kleene logic for logical vectors with NA", {
    # Elementwise conjunction/disjunction must keep R's three-valued logic:
    # FALSE dominates in `and`, TRUE dominates in `or`, NA only when unknown.
    expect_identical(and(c(TRUE, NA), c(FALSE, NA)), c(FALSE, NA))
    expect_identical(or(c(FALSE, NA), c(TRUE, NA)), c(TRUE, NA))
    # Mixed NA/non-NA logical vectors are accepted (not misread as "id").
    expect_identical(and(c(TRUE, TRUE, NA), c(TRUE, NA, NA)), c(TRUE, NA, NA))
    expect_identical(and(c(FALSE, NA), c(NA, NA)), c(FALSE, NA))
    expect_identical(or(c(FALSE, FALSE, NA), c(FALSE, NA, NA)), c(FALSE, NA, NA))
    expect_identical(or(c(TRUE, NA), c(NA, NA)), c(TRUE, NA))
    # All-NA logical vectors propagate the unknown value.
    expect_identical(and(c(NA, NA), c(NA, NA)), c(NA, NA))
    expect_identical(or(c(NA, NA), c(NA, NA)), c(NA, NA))
    # Character "id" semantics are preserved.
    expect_identical(and(c("A", NA, "C"), c("A", "B", NA)), c("A", NA, NA))
    expect_identical(or(c("A", NA, "C"), c(NA, "B", NA)), c("A", "B", "C"))
    # Mixed logical/id types are still rejected.
    expect_error(and(c(TRUE, FALSE), c("A", "B")))
    expect_error(or(c(TRUE, FALSE), c("A", "B")))
})

test_that("INV-2 pos_only does not turn NA feature values into rows", {
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    filtered <- function(data, features, pos_only) {
        captured <<- NULL
        expect_no_error(.feature_stat_plot(
            data, features = features, plot_type = "heatmap",
            should_shrink = FALSE, should_pivot = FALSE, downsample = NULL,
            ident = "Sample", center_zero = FALSE, pos_only = pos_only
        ))
        captured$data
    }

    # Only the cell with f1 > 0 satisfies the filter; the NA cell must be
    # dropped, not turned into a phantom all-NA row by logical indexing.
    got <- filtered(
        data.frame(Sample = c("A", "A", "A"), f1 = c(1, NA, 0)),
        features = "f1", pos_only = "any"
    )
    expect_equal(nrow(got), 1L)
    expect_identical(got$f1, 1)
    expect_false(anyNA(got$Sample))
    # Single-feature "all" agrees, and the single feature column is preserved.
    expect_identical(
        filtered(data.frame(Sample = c("A", "A", "A"), f1 = c(1, NA, 0)),
                 features = "f1", pos_only = "all")$f1,
        1
    )

    # Multiple features: NA is not > 0, so it never qualifies on its own.
    data <- data.frame(
        Sample = c("A", "A", "A", "A", "A"),
        f1 = c(1, NA, 0, 2, NA),
        f2 = c(NA, NA, -1, 3, NA),
        stringsAsFactors = FALSE
    )
    any_rows <- filtered(data, c("f1", "f2"), "any")
    expect_identical(any_rows$f1, c(1, 2))
    expect_identical(any_rows$f2, c(NA, 3))
    expect_false(anyNA(any_rows$Sample))

    all_rows <- filtered(data, c("f1", "f2"), "all")
    expect_identical(all_rows$f1, 2)
    expect_identical(all_rows$f2, 3)
    expect_false(anyNA(all_rows$Sample))
})

test_that("INV-3 logical clone selector output is total under within", {
    df <- data.frame(
        CTaa = c("A", "A", "B"),
        group = c("X", "X", "Y"),
        stringsAsFactors = FALSE
    )
    res <- top(1, data = df, id = "CTaa", in_form = "long",
               within = group == "X", output = "logical")
    expect_length(res, nrow(df))
    expect_false(anyNA(res))
    # Clone B is not selected; output = "logical" must say FALSE, not NA.
    expect_identical(res, c(TRUE, TRUE, FALSE))
    # `id` output keeps NA for rows without a match.
    expect_identical(
        top(1, data = df, id = "CTaa", in_form = "long",
            within = group == "X", output = "id"),
        c("A", "A", NA)
    )

    # Same guarantee for sel(), with and without group_by.
    df2 <- data.frame(
        CTaa = c("A", "A", "B", "B", "C"),
        group = c("X", "X", "X", "Y", "Y"),
        stringsAsFactors = FALSE
    )
    expect_identical(
        sel(".n > 1", data = df2, id = "CTaa", in_form = "long",
            within = group == "X", output = "logical"),
        c(TRUE, TRUE, FALSE, FALSE, FALSE)
    )
    expect_identical(
        sel(".n > 1", data = df2, id = "CTaa", in_form = "long",
            within = group == "X", output = "id"),
        c("A", "A", NA, NA, NA)
    )
    expect_identical(
        sel("X > 0", data = df2, id = "CTaa", group_by = "group",
            in_form = "long", within = group == "X", output = "logical"),
        c(TRUE, TRUE, TRUE, TRUE, FALSE)
    )

    # Wide outputs: NA produced by output_within or the expression itself is
    # normalized to FALSE as well.
    wide <- data.frame(
        CloneID = c("A", "B", "C", "D"),
        grp = c("X", "X", "Y", "Y"),
        X = c(1, 4, 3, 2),
        flag = c(TRUE, NA, TRUE, FALSE),
        stringsAsFactors = FALSE
    )
    expect_identical(
        sel("X > 2", data = wide, id = "CloneID", in_form = "wide",
            output_within = "flag", output = "logical"),
        c(FALSE, FALSE, TRUE, FALSE)
    )
    expect_identical(
        sel("flag", data = wide, id = "CloneID", in_form = "wide",
            output = "logical"),
        c(TRUE, FALSE, TRUE, FALSE)
    )
})

test_that("INV-4 long-form selectors sum count when count/fraction columns exist", {
    df <- data.frame(
        CTaa = c("A", "A", "B"),
        group = c("X", "Y", "X"),
        count = c(1, 1, 10),
        fraction = c(0.1, 0.1, 0.8),
        stringsAsFactors = FALSE
    )
    # By row count A (2 rows) would win; by summed `count` B (10 > 2) wins.
    expect_identical(
        top(1, data = df, id = "CTaa", in_form = "long", output = "logical"),
        c(FALSE, FALSE, TRUE)
    )
    expect_identical(
        sel(".n > 5", data = df, id = "CTaa", in_form = "long", output = "logical"),
        c(FALSE, FALSE, TRUE)
    )
})

test_that("INV-5 clone selectors preserve input rows and ordering", {
    long_df <- data.frame(
        CTaa = c("A", "A", "B", "A", "C", "C"),
        group = c("X", "X", "X", "Y", "Y", "Y"),
        value = 1:6,
        stringsAsFactors = FALSE
    )
    top_l <- top(1, group_by = "group", data = long_df, id = "CTaa",
                 in_form = "long", output = "logical")
    expect_length(top_l, nrow(long_df))
    expect_identical(top_l, c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE))

    top_data <- top(1, group_by = "group", data = long_df, id = "CTaa",
                    in_form = "long", output = "data")
    expect_true(all(c("CTaa", "group", "value") %in% colnames(top_data)))
    expect_identical(nrow(top_data), 4L)
    expect_identical(top_data$value, c(1L, 2L, 5L, 6L))

    sel_l <- sel("X > 0", group_by = "group", data = long_df, id = "CTaa",
                 in_form = "long", output = "logical")
    expect_length(sel_l, nrow(long_df))
    expect_identical(sel_l, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE))

    sel_top <- sel("X > 0", group_by = "group", data = long_df, id = "CTaa",
                   in_form = "long", top = 1, order = "desc(Y)", output = "logical")
    expect_identical(sel_top, c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE))

    # `within` restricts only the selection pool; excluded rows stay in place
    # and are reported as FALSE/NA rather than being dropped or reordered.
    expect_identical(
        top(1, data = long_df, id = "CTaa", in_form = "long",
            within = group == "X", output = "logical"),
        c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE)
    )
    expect_identical(
        top(1, data = long_df, id = "CTaa", in_form = "long",
            within = group == "X", output = "id"),
        c("A", "A", NA, "A", NA, NA)
    )
    expect_identical(
        top(1, data = long_df, id = "CTaa", in_form = "long",
            within = group == "X", output_within = TRUE, output = "logical"),
        c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
    )
    expect_identical(
        sel(".n >= 2", data = long_df, id = "CTaa", in_form = "long",
            within = group == "X", output = "logical"),
        c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE)
    )

    wide_df <- data.frame(
        CloneID = c("A", "B", "C", "D"),
        grp = c("X", "X", "Y", "Y"),
        X = c(1, 4, 3, 2),
        Y = c(4, 1, 2, 3),
        value = 1:4,
        stringsAsFactors = FALSE
    )
    top_w <- top(1, group_by = "grp", data = wide_df, id = "CloneID",
                 in_form = "wide", order = "desc(X)", output = "logical")
    expect_length(top_w, nrow(wide_df))
    # B (grp X) and C (grp Y) are selected, at input rows 2 and 3.
    expect_identical(top_w, c(FALSE, TRUE, TRUE, FALSE))
    top_w_id <- top(1, group_by = "grp", data = wide_df, id = "CloneID",
                    in_form = "wide", order = "desc(X)", output = "id")
    expect_identical(top_w_id, c(NA, "B", "C", NA))
    # Positional alignment also holds for a global (ungrouped) order.
    expect_identical(
        top(2, data = wide_df, id = "CloneID", in_form = "wide",
            order = "desc(X)", output = "logical"),
        c(FALSE, TRUE, TRUE, FALSE)
    )
    top_w_data <- top(1, group_by = "grp", data = wide_df, id = "CloneID",
                      in_form = "wide", order = "desc(X)", output = "data")
    expect_identical(nrow(top_w_data), 2L)
    expect_setequal(top_w_data$CloneID, c("B", "C"))

    sel_w_id <- sel("X > 2", group_by = "grp", data = wide_df, id = "CloneID",
                    in_form = "wide", top = 1, order = "desc(Y)", output = "id")
    expect_identical(sel_w_id, c(NA, "B", "C", NA))
    sel_w <- sel("X > 2", group_by = "grp", data = wide_df, id = "CloneID",
                 in_form = "wide", top = 1, order = "desc(Y)", output = "data")
    expect_true(all(c("CloneID", "grp", "X", "Y", "value") %in% colnames(sel_w)))
    expect_identical(sel_w$value, c(2L, 3L))
})

test_that("INV-6 EnrichmentPlot heatmap marks aggregate significance by nanmean", {
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    d <- data.frame(
        Description = c("TermA", "TermA", "TermB", "TermB"),
        Group = rep("G1", 4),
        GeneRatio = "10/100", BgRatio = "50/1000",
        Count = 10, geneID = "G1/G2",
        zScore = c(5, 4, 3, 2),
        # TermA: mean of -log10(p) = (6 + 0.301) / 2 > -log10(0.05) -> marked,
        # although the mean p-value would not pass.
        # TermB: all NA -> never marked.
        p.adjust = c(1e-6, 0.5, NA, NA),
        pvalue = c(1e-6, 0.5, NA, NA),
        qvalue = c(1e-6, 0.5, NA, NA)
    )
    EnrichmentPlot(
        d, plot_type = "heatmap", group_by = "Group",
        metric = "zScore", sig_metric = "p.adjust",
        cutoff = 0.05, top_term = 10
    )
    mark <- function(term) {
        v <- captured$label(1, 1, 1, term, "G1")
        if (is.list(v)) v[[1]] else v
    }
    expect_identical(mark("TermA"), "*")
    expect_true(is.na(mark("TermB")))
})

test_that("INV-7 CellStatPlot fractions normalize aggregated values and ignore swap", {
    captured <- list()
    local_mocked_bindings(
        BarPlot = function(data, ...) {
            captured[[length(captured) + 1]] <<- data
            "bar"
        },
        .package = "scplotter"
    )
    df <- data.frame(
        ident = c("A", "B", "A", "B", "A", "B", "A", "B"),
        g = c("X", "X", "X", "X", "Y", "Y", "Y", "Y"),
        s = c("S1", "S1", "S1", "S1", "S1", "S1", "S2", "S2"),
        w = c(1, 3, 2, 2, 4, 1, 5, 5),
        stringsAsFactors = FALSE
    )
    p <- CellStatPlot(df, ident = "ident", group_by = "g", split_by = "s",
                      frac = "group", agg = "sum(w)", plot_type = "bar")
    p_swap <- CellStatPlot(df, ident = "ident", group_by = "g", split_by = "s",
                           frac = "group", agg = "sum(w)", plot_type = "bar",
                           swap = TRUE)
    expect_identical(p, "bar")
    expect_identical(p_swap, "bar")

    d1 <- as.data.frame(captured[[1]])
    d2 <- as.data.frame(captured[[2]])
    # Custom `agg` feeds the numerator, so fractions normalize the aggregated
    # values and sum to 1 per (split, group) denominator.
    expect_equal(sum(d1$.frac[d1$s == "S1" & d1$g == "X"]), 1)
    expect_equal(sum(d1$.frac[d1$s == "S1" & d1$g == "Y"]), 1)
    expect_equal(sum(d1$.frac[d1$s == "S2"]), 1)
    expect_equal(d1$.n[d1$s == "S1" & d1$g == "X" & d1$ident == "A"], 3)
    # swap only remaps axes; the aggregated data are unchanged.
    expect_equal(d1[, c("ident", "g", "s", ".n", ".frac")],
                 d2[, c("ident", "g", "s", ".n", ".frac")])
})

test_that("INV-8 clonal_size_data yields unique groups summing to one", {
    mk <- function(sample, clones, type) {
        data.frame(
            barcode = paste0(sample, "_", seq_along(clones)),
            CTaa = clones,
            Type = type,
            stringsAsFactors = FALSE
        )
    }
    screp <- list(
        S1 = mk("S1", c("A", "A", "B"), "T1"),
        S2 = mk("S2", c("A", "C", "C", "C"), "T1"),
        S3 = mk("S3", c("B", "B"), "T2")
    )
    res <- clonal_size_data(
        screp, clone_call = "aa", chain = "both",
        groupings = "Type", order = list(Type = c("T2", "T1"))
    )
    expect_true(all(c("CloneID", "Type", "count", "fraction") %in% colnames(res)))
    expect_identical(
        nrow(res),
        nrow(unique(res[, c("CloneID", "Type")]))
    )
    expect_true(all(res$count > 0))
    # Samples S1 and S2 share Type T1, so counts are merged before fractions:
    # total cells in T1 = 7 -> A=3, B=1, C=3.
    expect_identical(
        nrow(res),
        4L
    )
    expect_equal(sum(res$fraction[res$Type == "T1"]), 1)
    expect_equal(sum(res$fraction[res$Type == "T2"]), 1)
    expect_equal(
        res$fraction[res$Type == "T1"][match(c("A", "B", "C"),
            as.character(res$CloneID[res$Type == "T1"]))],
        c(3, 1, 3) / 7
    )
    expect_identical(levels(res$Type), c("T2", "T1"))
})
