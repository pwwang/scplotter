# A gene can appear more than once in the same `each` group, e.g., when
# FindAllMarkers results are relabeled with a shared comparison column.
# Aggregating duplicates in the significance matrix must not fail.
markers <- data.frame(
    gene = c("A", "A", "B", "C"),
    comparison = rep("G1:G2M", 4),
    avg_log2FC = c(1, 2, 3, 0.5),
    pct.1 = c(0.9, 0.8, 0.7, 0.2),
    pct.2 = c(0.1, 0.1, 0.2, 0.2),
    p_val = c(0.01, 0.02, 1e-5, 0.5),
    p_val_adj = c(0.01, 0.02, 1e-5, 0.5)
)

test_that("heatmap_log2fc handles duplicated gene x group rows with cutoff", {
    p <- MarkersPlot(
        markers, plot_type = "heatmap_log2fc", each = "comparison",
        cutoff = 0.05, show_labels = TRUE, sig_mark = "{}"
    )
    expect_s3_class(p, "ggplot")
})

test_that("heatmap_pct handles duplicated gene x group rows with cutoff", {
    p <- MarkersPlot(
        markers, plot_type = "heatmap_pct", each = "comparison",
        cutoff = 0.05, show_labels = FALSE, sig_mark = "{}"
    )
    expect_s3_class(p, "ggplot")
})

test_that("duplicated p-values are combined with Fisher's method", {
    captured <- NULL
    local_mocked_bindings(
        do_call = function(fn, args) {
            captured <<- args
            "heatmap"
        },
        .package = "scplotter"
    )
    p <- MarkersPlot(
        markers, plot_type = "heatmap_log2fc", each = "comparison",
        cutoff = 0.01, show_labels = TRUE, sig_mark = "{}", order_by = NULL
    )
    expect_equal(p, "heatmap")
    # mean(0.01, 0.02) is 0.015 (> 0.01) but Fisher's combined p is 0.0019
    expect_equal(captured$mark(NULL, 1, 1), list("{}", legend = "padj < 0.01"))
    # single-row cells keep their original p-value
    expect_true(is.na(captured$mark(NULL, 3, 1)))
})
