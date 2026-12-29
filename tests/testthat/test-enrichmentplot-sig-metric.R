set.seed(8525)
data(enrich_example, package = "plotthis")
enrich_example$Group <- sample(LETTERS[1:3], nrow(enrich_example), replace = TRUE)

test_that("heatmap colors by one metric and marks by another", {
    p <- EnrichmentPlot(
        enrich_example, plot_type = "heatmap", group_by = "Group",
        metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05
    )
    expect_s3_class(p, "ggplot")
})

test_that("heatmap with a single metric keeps the old behavior", {
    p <- EnrichmentPlot(
        enrich_example, plot_type = "heatmap", group_by = "Group",
        metric = "p.adjust", cutoff = 0.05
    )
    expect_s3_class(p, "ggplot")
})

test_that("dot and lollipop grey out by the significance metric", {
    p <- EnrichmentPlot(
        enrich_example, plot_type = "dot",
        metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05
    )
    expect_s3_class(p, "ggplot")
    p <- EnrichmentPlot(
        enrich_example, plot_type = "lollipop",
        metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05
    )
    expect_s3_class(p, "ggplot")
    p <- EnrichmentPlot(
        enrich_example, plot_type = "comparison", group_by = "Group",
        metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05
    )
    expect_s3_class(p, "ggplot")
})

test_that("cutoff marks passing cells without hiding terms that never pass", {
    d <- data.frame(
        Description = rep(paste0("Term", 1:2), each = 2),
        Group       = rep(c("A", "B"), times = 2),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(5, 4, 3, 2),
        # Term1 passes only in A; Term2 fails everywhere
        p.adjust    = c(1e-6, 0.5, 0.9, 0.9),
        pvalue      = c(1e-6, 0.5, 0.9, 0.9),
        qvalue      = c(1e-6, 0.5, 0.9, 0.9)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
        metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05, top_term = 10)

    # cutoff marks cells only: every term is displayed, including the one that
    # fails everywhere
    expect_setequal(
        as.character(captured$data$Description),
        c("Term1", "Term1", "Term2", "Term2")
    )
    expect_identical(captured$label(1, 1, 1, "Term1", "A")[[1]], "*")
    expect_true(is.na(captured$label(1, 1, 1, "Term1", "B")))
    expect_true(is.na(captured$label(1, 1, 1, "Term2", "A")))
    expect_true(is.na(captured$label(1, 1, 1, "Term2", "B")))
})

test_that("dot and lollipop keep insignificant terms", {
    d <- data.frame(
        Description = paste0("Term", 1:3),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(5, 4, 3),
        p.adjust    = c(1e-6, 0.5, 0.9),
        pvalue      = c(1e-6, 0.5, 0.9),
        qvalue      = c(1e-6, 0.5, 0.9)
    )
    captured <- NULL
    local_mocked_bindings(
        DotPlot = function(data, ...) {
            captured <<- data
            "dot"
        },
        LollipopPlot = function(data, ...) {
            captured <<- data
            "lollipop"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(d, plot_type = "dot", metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05)
    expect_setequal(as.character(captured$Description), paste0("Term", 1:3))

    EnrichmentPlot(d, plot_type = "lollipop", metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05)
    expect_setequal(as.character(captured$Description), paste0("Term", 1:3))
})

test_that("bar skips the cutoff line when the metrics differ", {
    expect_warning(
        p <- EnrichmentPlot(enrich_example, plot_type = "bar", metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05),
        "No cutoff line is drawn"
    )
    expect_s3_class(p, "ggplot")
})

test_that("heatmap marks are looked up by cell name, not display position", {
    d <- data.frame(
        Description = rep(paste0("Term", 1:4), each = 2),
        Group       = rep(c("A", "B"), times = 4),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(5, -5, 4, -4, 3, -3, 2, -2),
        pvalue      = c(1e-6, 0.5, 0.2, 1e-6, 0.3, 0.4, 1e-6, 0.9),
        # significant: Term1/A, Term2/B, Term4/A
        p.adjust    = c(1e-6, 0.5, 0.9, 1e-6, 0.8, 0.7, 1e-6, 0.9),
        qvalue      = c(1e-6, 0.5, 0.9, 1e-6, 0.8, 0.7, 1e-6, 0.9)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
        metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05, top_term = 10)

    label <- captured$label
    mark <- function(rname, cname) {
        # indices are deliberately arbitrary: only the names may drive the mark
        r <- label(1, 1, 1, rname, cname)
        if (is.list(r)) r[[1]] else r
    }
    expect_identical(mark("Term1", "A"), "*")
    expect_true(is.na(mark("Term1", "B")))
    expect_identical(mark("Term2", "B"), "*")
    expect_true(is.na(mark("Term2", "A")))
    expect_identical(mark("Term4", "A"), "*")
    expect_true(is.na(mark("Term4", "B")))
    # the star is accompanied by a legend entry
    expect_identical(label(1, 1, 1, "Term1", "A")$legend, "p.adjust < 0.05")
    expect_identical(captured$label_name, "Significance")
})

test_that("order_by orders p-value columns ascending and others descending", {
    d <- data.frame(
        Description = c("A", "B", "C"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(10, 1, 5),
        pvalue      = c(0.3, 0.01, 0.1),
        p.adjust    = c(0.3, 0.01, 0.1),
        qvalue      = c(0.3, 0.01, 0.1)
    )
    captured <- NULL
    local_mocked_bindings(
        DotPlot = function(data, ...) {
            captured <<- data
            "dot"
        },
        .package = "scplotter"
    )
    shown <- function(...) {
        EnrichmentPlot(d, plot_type = "dot", top_term = 10, ...)
        as.character(captured$Description)
    }

    # default: smallest p.adjust first
    expect_identical(shown(), c("B", "C", "A"))
    # a bare non-p column is ordered descending
    expect_identical(shown(order_by = "zScore"), c("A", "C", "B"))
    # an explicit arrange expression is used as-is
    expect_identical(shown(order_by = "desc(p.adjust)"), c("A", "C", "B"))
})

test_that("order_by orders a bare Rank ascending and desc(Rank) descending", {
    d <- data.frame(
        Description = c("A", "B", "C"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        Rank        = c(1, 2, 3),
        # opposite to Rank: rank 1 is the best term
        zScore      = c(3, 2, 1),
        pvalue      = c(0.3, 0.2, 0.1),
        p.adjust    = c(0.3, 0.2, 0.1),
        qvalue      = c(0.3, 0.2, 0.1)
    )
    captured <- NULL
    local_mocked_bindings(
        DotPlot = function(data, ...) {
            captured <<- data
            "dot"
        },
        .package = "scplotter"
    )
    shown <- function(order_by) {
        EnrichmentPlot(d, plot_type = "dot", top_term = 1, order_by = order_by)
        as.character(captured$Description)
    }
    # a bare Rank is ascending, so rank 1 is kept
    expect_identical(shown("Rank"), "A")
    # an explicit desc() is still honoured
    expect_identical(shown("desc(Rank)"), "C")
})

test_that("top_term keeps rows in order_by order and equals the equivalent select", {
    d <- data.frame(
        Description = rep(c("A", "B", "C"), times = 2),
        Group       = rep(c("G1", "G2"), each = 3),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = rep(c(1, 9, 5), times = 2),
        pvalue      = rep(c(0.01, 0.5, 0.1), times = 2),
        p.adjust    = rep(c(0.01, 0.5, 0.1), times = 2),
        qvalue      = rep(c(0.01, 0.5, 0.1), times = 2)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    shown <- function(...) {
        EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group", ...)
        as.character(captured$data$Description)
    }

    # top_term counts rows per group, in `order_by` order
    expect_identical(shown(top_term = 1), c("A", "A"))
    expect_identical(shown(top_term = 1, order_by = "zScore"), c("B", "B"))
    # `select` is evaluated in the same grouped context
    expect_identical(shown(select = "row_number() <= 1"), c("A", "A"))
    expect_identical(
        shown(select = "row_number() <= 1", order_by = "zScore"),
        c("B", "B")
    )

    # ungrouped: top_term and the equivalent select keep the same rows
    d_ungrouped <- data.frame(
        Description = c("A", "B", "C"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(1, 9, 5),
        pvalue      = c(0.01, 0.5, 0.1),
        p.adjust    = c(0.01, 0.5, 0.1),
        qvalue      = c(0.01, 0.5, 0.1)
    )
    local_mocked_bindings(
        DotPlot = function(data, ...) {
            captured <<- list(data = data, ...)
            "dot"
        },
        .package = "scplotter"
    )
    shown_dot <- function(...) {
        EnrichmentPlot(d_ungrouped, plot_type = "dot", ...)
        as.character(captured$data$Description)
    }
    expect_identical(shown_dot(top_term = 2), c("A", "C"))
    expect_identical(shown_dot(select = "row_number() <= 2"), c("A", "C"))
})

test_that("select counts per group with row_number()/n() and overall with .row_number/.n_rows", {
    d <- data.frame(
        Description = rep(c("T1", "T2", "T3"), times = 2),
        Group       = rep(c("G1", "G2"), each = 3),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = 1,
        pvalue      = 0.1, p.adjust = 0.1, qvalue = 0.1
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    shown <- function(sel) {
        EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group", select = sel)
        as.character(captured$data$Description)
    }

    # row_number()/n() count within each Group
    expect_identical(shown("row_number() <= 2"), c("T1", "T1", "T2", "T2"))
    expect_length(shown("n() == 3"), 6)
    # .row_number/.n_rows count across the whole table
    expect_identical(shown(".row_number <= 2"), c("T1", "T1"))
    expect_length(shown(".n_rows == 6"), 6)
    EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
        select = ".row_number == .n_rows")
    expect_identical(as.character(captured$data$Description), "T3")
    expect_identical(as.character(captured$data$Group), "G2")
})

test_that("select replaces top_term and validates its input", {
    d <- data.frame(
        Description = c("A", "B", "C"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(10, 1, 5),
        pvalue      = c(0.3, 0.01, 0.1),
        p.adjust    = c(0.3, 0.01, 0.1),
        qvalue      = c(0.3, 0.01, 0.1)
    )
    captured <- NULL
    local_mocked_bindings(
        DotPlot = function(data, ...) {
            captured <<- data
            "dot"
        },
        .package = "scplotter"
    )

    # the default top_term is ignored without a warning
    expect_no_warning(
        EnrichmentPlot(d, plot_type = "dot", select = "row_number() <= 2")
    )
    expect_identical(as.character(captured$Description), c("B", "C"))

    # an explicit top_term = NULL is not "supplied" either
    expect_no_warning(
        EnrichmentPlot(d, plot_type = "dot", select = "row_number() <= 2", top_term = NULL)
    )
    expect_identical(as.character(captured$Description), c("B", "C"))

    # an explicitly supplied top_term is ignored with a warning
    expect_warning(
        EnrichmentPlot(d, plot_type = "dot", select = "row_number() <= 2", top_term = 3),
        "`top_term` is ignored"
    )
    expect_identical(as.character(captured$Description), c("B", "C"))

    expect_error(
        EnrichmentPlot(d, plot_type = "dot", select = 2),
        "top_term"
    )
})

test_that(".term_rank <= N keeps N terms with all of their rows", {
    d <- data.frame(
        Description = rep(c("TermA", "TermB", "TermC"), each = 2),
        Group       = rep(c("G1", "G2"), times = 3),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(1, 2, 9, 0, 3, 3),
        # TermA is best in G1 only; TermB is second; TermC never wins
        pvalue      = c(1e-6, 0.5, 0.01, 0.4, 0.2, 0.3),
        p.adjust    = c(1e-6, 0.5, 0.01, 0.4, 0.2, 0.3),
        qvalue      = c(1e-6, 0.5, 0.01, 0.4, 0.2, 0.3)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
        select = ".term_rank <= 2")
    expect_setequal(
        as.character(captured$data$Description),
        c("TermA", "TermA", "TermB", "TermB")
    )
    expect_setequal(
        as.character(captured$data$Group[as.character(captured$data$Description) == "TermA"]),
        c("G1", "G2")
    )

    # non-p columns are ranked largest first
    EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
        metric = "zScore", sig_metric = "zScore", select = ".term_rank <= 1")
    expect_setequal(
        as.character(captured$data$Description),
        c("TermB", "TermB")
    )
})

test_that(".term_rank ranks by a term's best value, not by row order", {
    d <- data.frame(
        Description = c("LateBest", "LateBest", "Other", "Other"),
        Group       = c("G1", "G2", "G1", "G2"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(1, 0, 9, 8),
        # LateBest has the best p-value, but zScore order puts its rows last
        pvalue      = c(1e-6, 0.5, 0.01, 0.02),
        p.adjust    = c(1e-6, 0.5, 0.01, 0.02),
        qvalue      = c(1e-6, 0.5, 0.01, 0.02)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
        order_by = "zScore", select = ".term_rank <= 1")
    expect_setequal(as.character(captured$data$Description), c("LateBest", "LateBest"))
    expect_true(all(captured$data$.term_rank == 1))
})

test_that(".term_rank breaks ties by Description ascending", {
    d <- data.frame(
        Description = rep(c("Beta", "Alpha"), each = 2),
        Group       = rep(c("G1", "G2"), times = 2),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = 1,
        pvalue      = 0.01, p.adjust = 0.01, qvalue = 0.01
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group")
    rank_of <- function(term) {
        unique(captured$data$.term_rank[
            as.character(captured$data$Description) == term
        ])
    }
    expect_identical(rank_of("Alpha"), 1L)
    expect_identical(rank_of("Beta"), 2L)
    expect_identical(sort(unique(captured$data$.term_rank)), 1:2)
})

test_that(".term_rank composes with row_number() on the same pre-filter rows", {
    d <- data.frame(
        Description = rep(c("TermA", "TermB", "TermC"), each = 2),
        Group       = rep(c("G1", "G2"), times = 3),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = 1,
        # best rows: TermA/G1, then TermB/G2, TermB/G1, TermA/G2, TermC
        pvalue      = c(1e-6, 0.01, 0.01, 0.001, 0.2, 0.3),
        p.adjust    = c(1e-6, 0.01, 0.01, 0.001, 0.2, 0.3),
        qvalue      = c(1e-6, 0.01, 0.01, 0.001, 0.2, 0.3)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
        select = ".term_rank <= 2 & row_number() <= 1")
    expect_identical(nrow(captured$data), 2L)
    expect_setequal(as.character(captured$data$Description), c("TermA", "TermB"))
    expect_setequal(as.character(captured$data$Group), c("G1", "G2"))
    expect_true(all(captured$data$.term_rank <= 2))
})

test_that("invalid metrics are rejected", {
    expect_error(
        EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group", metric = "zScore:p.adjust:qvalue"),
        "must be 'column' or 'column:column'"
    )
    # the deprecated two-part form warns before rejecting an unknown column
    expect_warning(
        expect_error(
            EnrichmentPlot(enrich_example, plot_type = "heatmap", group_by = "Group", metric = "zScore:not_a_column"),
            "not found in data"
        ),
        "deprecated"
    )
})

test_that("order_by rejects unknown columns", {
    d <- data.frame(
        Description = c("A", "B"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(1, 2),
        pvalue      = c(0.1, 0.2), p.adjust = c(0.1, 0.2), qvalue = c(0.1, 0.2)
    )
    expect_error(
        EnrichmentPlot(d, plot_type = "dot", order_by = "not_a_column"),
        "not_a_column"
    )
})

test_that("ties in order_by keep a stable order across runs", {
    d <- data.frame(
        Description = c("B", "A", "C"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = 1,
        pvalue      = 0.1, p.adjust = 0.1, qvalue = 0.1
    )
    captured <- list()
    local_mocked_bindings(
        DotPlot = function(data, ...) {
            captured[[length(captured) + 1]] <<- data
            "dot"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(d, plot_type = "dot", top_term = 10)
    first <- as.character(captured[[1]]$Description)
    EnrichmentPlot(d, plot_type = "dot", top_term = 10)
    second <- as.character(captured[[2]]$Description)

    expect_identical(first, second)
    # all order_by values tie, so Description (ascending) decides
    expect_identical(first, c("A", "B", "C"))

    # comma-separated expressions are parsed as separate arrange keys
    EnrichmentPlot(d, plot_type = "dot", top_term = 10,
        order_by = "p.adjust, zScore")
    expect_identical(as.character(captured[[3]]$Description), c("A", "B", "C"))
})

test_that("a cross-split heatmap only marks cells that have data", {
    d <- data.frame(
        Description = rep(c("TermA", "TermB"), each = 2),
        Group       = rep(c("G1", "G2"), times = 2),
        Part        = c("P1", "P2", "P1", "P2"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(5, 4, 3, 2),
        # TermA is significant only for G1/P1; TermA/G2/P2 has data but is not significant;
        # TermA/G1/P2 and TermA/G2/P1 have no row at all (they are `values_fill` cells)
        p.adjust    = c(1e-6, 0.9, 0.5, 0.9),
        pvalue      = c(1e-6, 0.9, 0.5, 0.9),
        qvalue      = c(1e-6, 0.9, 0.5, 0.9)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) {
            captured <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    EnrichmentPlot(
        d, plot_type = "heatmap", group_by = "Group",
        columns_split_by = "Part", metric = "zScore", sig_metric = "p.adjust", cutoff = 0.05
    )
    lab <- captured$label
    # plotthis names the columns "<split level> // <group>"
    marked <- function(term, part, group) {
        v <- lab(1, 1, 1, term, paste(part, group, sep = " // "))
        is.list(v) && identical(unlist(v)[[1]], "*")
    }
    expect_true(marked("TermA", "P1", "G1"))
    expect_false(marked("TermA", "P1", "G2"))   # no row in that split panel
    expect_false(marked("TermA", "P2", "G1"))   # no row in that split panel
    expect_false(marked("TermA", "P2", "G2"))   # data present, not significant
})

test_that("the significance column defaults to p.adjust for both input formats", {
    # clusterProfiler-style input; pvalue/qvalue differ from p.adjust on purpose
    cp <- data.frame(
        Description = c("T1", "T2"), Group = "G1",
        GeneRatio = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore = c(5, 4),
        pvalue = c(1e-6, 0.5), p.adjust = c(1e-3, 0.4), qvalue = c(1e-2, 0.3)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) { captured <<- list(...); "heatmap" },
        .package = "scplotter"
    )
    EnrichmentPlot(cp, plot_type = "heatmap", group_by = "Group", metric = "zScore")
    implicit <- captured$data
    expect_equal(
        implicit$.sig_metric[match(c("T1", "T2"), implicit$Description)],
        -log10(c(1e-3, 0.4))
    )

    # an explicit sig_metric matches the implicit p.adjust default
    EnrichmentPlot(cp, plot_type = "heatmap", group_by = "Group",
        metric = "zScore", sig_metric = "p.adjust")
    expect_equal(captured$data$.sig_metric, implicit$.sig_metric)
    expect_equal(captured$data$.metric, implicit$.metric)

    # enrichR input: prepare_enrichr_result() maps Adjusted.P.value to p.adjust
    er <- data.frame(
        Term = c("T1", "T2"), Group = "G1", Overlap = "10/100",
        P.value = c(1e-3, 0.4), Adjusted.P.value = c(1e-6, 0.5),
        Odds.Ratio = 3, Combined.Score = c(5, 4), Genes = "A;B", stringsAsFactors = FALSE
    )
    EnrichmentPlot(er, plot_type = "heatmap", group_by = "Group", metric = "Combined.Score")
    expect_equal(
        captured$data$.sig_metric[match(c("T1", "T2"), captured$data$Description)],
        -log10(c(1e-6, 0.5))
    )
})

test_that("a single metric marks the same cells as an explicit sig_metric", {
    d <- data.frame(
        Description = rep(c("T1", "T2", "T3"), each = 2),
        Group       = rep(c("A", "B"), times = 3),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(5, 4, 3, 2, 1, 0.5),
        # T1 passes in A, T2 passes in B, T3 fails everywhere
        pvalue      = c(1e-6, 0.5, 0.5, 1e-6, 0.9, 0.9),
        p.adjust    = c(1e-6, 0.5, 0.5, 1e-6, 0.9, 0.9),
        qvalue      = c(1e-6, 0.5, 0.5, 1e-6, 0.9, 0.9)
    )
    captured <- list()
    local_mocked_bindings(
        Heatmap = function(...) {
            captured[[length(captured) + 1]] <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    run <- function(metric, ...) {
        EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
            metric = metric, cutoff = 0.05, top_term = 10, ...)
        captured[[length(captured)]]
    }
    implicit <- run("zScore")
    explicit <- run("zScore", sig_metric = "p.adjust")

    expect_equal(implicit$data, explicit$data)
    for (rname in c("T1", "T2", "T3")) {
        for (cname in c("A", "B")) {
            expect_identical(
                implicit$label(1, 1, 1, rname, cname),
                explicit$label(1, 1, 1, rname, cname)
            )
        }
    }
    # no term is hidden, including the one that never passes
    expect_setequal(
        as.character(implicit$data$Description),
        c("T1", "T1", "T2", "T2", "T3", "T3")
    )
    expect_true(is.na(implicit$label(1, 1, 1, "T3", "A")))
})

test_that("dot, lollipop and comparison never drop rows for cutoff", {
    d <- data.frame(
        Description = paste0("Term", c("A", "B")), Group = "G1",
        GeneRatio = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore = c(10, 9),
        pvalue = c(1e-6, 0.5), qvalue = c(1e-6, 0.5), p.adjust = c(1e-6, 0.5)
    )
    captured <- list()
    local_mocked_bindings(
        DotPlot = function(data, ...) {
            captured[[length(captured) + 1]] <<- list(data = data, ...)
            "dot"
        },
        LollipopPlot = function(data, ...) {
            captured[[length(captured) + 1]] <<- list(data = data, ...)
            "lollipop"
        },
        .package = "scplotter"
    )
    all_terms <- c("TermA", "TermB")

    EnrichmentPlot(d, plot_type = "dot", metric = "zScore", cutoff = 0.05)
    p <- captured[[length(captured)]]
    expect_setequal(as.character(p$data$Description), all_terms)
    # the failing term is greyed out via fill_cutoff, not dropped
    expect_false(is.null(p$fill_cutoff))
    expect_identical(p$fill_cutoff_by, ".sig_metric")

    EnrichmentPlot(d, plot_type = "lollipop", metric = "zScore", cutoff = 0.05)
    p <- captured[[length(captured)]]
    expect_setequal(as.character(p$data$Description), all_terms)
    expect_false(is.null(p$fill_cutoff))

    EnrichmentPlot(d, plot_type = "comparison", group_by = "Group",
        metric = "zScore", cutoff = 0.05)
    p <- captured[[length(captured)]]
    expect_setequal(as.character(p$data$Description), all_terms)
    expect_false(is.null(p$fill_cutoff))
})

test_that("cutoff is rejected for plots that draw no cells", {
    d <- data.frame(
        Description = "T1",
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = 1,
        pvalue      = 1e-3, p.adjust = 1e-3, qvalue = 1e-3
    )
    for (plot_type in c("network", "enrichmap", "wordcloud")) {
        expect_error(
            EnrichmentPlot(d, plot_type = plot_type, cutoff = 0.05),
            "does not draw"
        )
    }
})

test_that("sig_metric overrides the default and the deprecated two-part suffix", {
    d <- data.frame(
        Description = c("T1", "T2"), Group = "G1",
        GeneRatio = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore = c(5, 4),
        # T1 passes by pvalue only; T2 passes by qvalue only
        pvalue = c(1e-6, 0.5), p.adjust = c(0.5, 0.5), qvalue = c(0.5, 1e-6)
    )
    captured <- list()
    local_mocked_bindings(
        Heatmap = function(...) {
            captured[[length(captured) + 1]] <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    run <- function(...) {
        EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
            cutoff = 0.05, top_term = 10, ...)
        captured[[length(captured)]]
    }

    # default: p.adjust, so neither term passes
    p <- run(metric = "zScore")
    expect_true(is.na(p$label(1, 1, 1, "T1", "G1")))
    expect_true(is.na(p$label(1, 1, 1, "T2", "G1")))

    # sig_metric selects qvalue instead
    p <- run(metric = "zScore", sig_metric = "qvalue")
    expect_true(is.na(p$label(1, 1, 1, "T1", "G1")))
    expect_identical(p$label(1, 1, 1, "T2", "G1")[[1]], "*")

    # the sig_metric argument now wins over the deprecated suffix, which warns
    ws <- capture_warnings(
        p <- run(metric = "zScore:pvalue", sig_metric = "qvalue")
    )
    expect_length(ws, 1)
    expect_match(ws, "deprecated")
    expect_true(is.na(p$label(1, 1, 1, "T1", "G1")))
    expect_identical(p$label(1, 1, 1, "T2", "G1")[[1]], "*")
})

test_that("the two-part metric is deprecated but still sets the significance column", {
    d <- data.frame(
        Description = c("T1", "T2"), Group = "G1",
        GeneRatio = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore = c(5, 4),
        # T1 passes by pvalue only
        pvalue = c(1e-6, 0.5), p.adjust = c(0.5, 0.5), qvalue = c(0.5, 0.5)
    )
    captured <- NULL
    local_mocked_bindings(
        Heatmap = function(...) { captured <<- list(...); "heatmap" },
        .package = "scplotter"
    )
    ws <- capture_warnings(
        EnrichmentPlot(d, plot_type = "heatmap", group_by = "Group",
            metric = "zScore:pvalue", cutoff = 0.05, top_term = 10)
    )
    expect_length(ws, 1)
    expect_match(ws, "deprecated")
    expect_identical(captured$label(1, 1, 1, "T1", "G1")[[1]], "*")
    expect_true(is.na(captured$label(1, 1, 1, "T2", "G1")))
})

test_that("a single-column metric does not warn", {
    expect_no_warning(
        EnrichmentPlot(enrich_example, plot_type = "dot",
            metric = "zScore", top_term = 3)
    )
})

test_that("order_by defaults to sig_metric", {
    d <- data.frame(
        Description = c("A", "B", "C"),
        GeneRatio   = "10/100", BgRatio = "50/1000", Count = 10, geneID = "G1/G2",
        zScore      = c(10, 1, 5),
        pvalue      = c(0.3, 0.2, 0.1),
        p.adjust    = c(0.3, 0.2, 0.1),
        qvalue      = c(0.3, 0.01, 0.1)
    )
    captured <- NULL
    local_mocked_bindings(
        DotPlot = function(data, ...) { captured <<- data; "dot" },
        .package = "scplotter"
    )

    # the ranking follows sig_metric, not the fill metric
    EnrichmentPlot(d, plot_type = "dot", metric = "zScore",
        sig_metric = "qvalue", top_term = 1)
    expect_identical(as.character(captured$Description), "B")

    # with no sig_metric, the detected column (p.adjust) ranks the rows
    EnrichmentPlot(d, plot_type = "dot", metric = "zScore", top_term = 1)
    expect_identical(as.character(captured$Description), "C")

    # an explicit order_by still wins
    EnrichmentPlot(d, plot_type = "dot", metric = "zScore",
        sig_metric = "qvalue", top_term = 1, order_by = "zScore")
    expect_identical(as.character(captured$Description), "A")
})

test_that("enrichR input with default order_by keeps the smallest adjusted p first", {
    er <- data.frame(
        Term = c("T1", "T2", "T3"), Group = "G1", Overlap = "10/100",
        # P.value order differs from Adjusted.P.value order on purpose
        P.value = c(0.01, 0.5, 0.2), Adjusted.P.value = c(0.3, 0.02, 0.1),
        Odds.Ratio = 3, Combined.Score = c(5, 4, 3), Genes = "A;B",
        stringsAsFactors = FALSE
    )
    # the table still runs end to end
    p <- EnrichmentPlot(er, plot_type = "dot", top_term = 1)
    expect_s3_class(p, "ggplot")

    captured <- NULL
    local_mocked_bindings(
        DotPlot = function(data, ...) { captured <<- data; "dot" },
        .package = "scplotter"
    )
    EnrichmentPlot(er, plot_type = "dot", top_term = 1)
    # Adjusted.P.value is converted to p.adjust and ordered ascending
    expect_identical(as.character(captured$Description), "T2")
})

test_that("cutoff leaves the displayed heatmap data unchanged", {
    captured <- list()
    local_mocked_bindings(
        Heatmap = function(...) {
            captured[[length(captured) + 1]] <<- list(...)
            "heatmap"
        },
        .package = "scplotter"
    )
    run <- function(metric, cutoff, sig_metric = NULL) {
        args <- list(
            enrich_example, plot_type = "heatmap", group_by = "Group",
            metric = metric, cutoff = cutoff, top_term = 4
        )
        if (!is.null(sig_metric)) {
            args$sig_metric <- sig_metric
        }
        do.call(EnrichmentPlot, args)
        captured[[length(captured)]]
    }
    cells <- function(p) {
        d <- p$data
        d <- d[order(as.character(d$Description), as.character(d$Group)), , drop = FALSE]
        data.frame(
            Description = as.character(d$Description),
            Group = as.character(d$Group),
            .sig_metric = round(d$.sig_metric, 8),
            stringsAsFactors = FALSE
        )
    }

    for (metric in c("p.adjust", "zScore")) {
        baseline <- run(metric, NULL, "p.adjust")
        # top_term = 4 over three groups gives 12 displayed terms / 12 cells
        expect_identical(length(unique(as.character(baseline$data$Description))), 12L)
        expect_identical(nrow(baseline$data), 12L)
        for (cutoff in c(1e-9, 0.05)) {
            p <- run(metric, cutoff, "p.adjust")
            # same displayed terms and cells as cutoff = NULL
            expect_equal(cells(p), cells(baseline))
        }
    }

    # marks are still produced for cells that pass; 3 terms have p.adjust < 1e-9
    p <- run("zScore", 1e-9, "p.adjust")
    passing <- as.character(p$data$Description[p$data$.sig_metric > -log10(1e-9)])
    expect_length(unique(passing), 3L)
    for (term in unique(passing)) {
        group <- as.character(p$data$Group[p$data$Description == term])
        expect_identical(p$label(1, 1, 1, term, group)[[1]], "*")
    }
})
