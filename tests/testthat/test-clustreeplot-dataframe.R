# Regression: ClustreePlot() documented that `object` may be a Seurat object or
# a data frame, but unconditionally accessed `object@meta.data`. Passing a data
# frame therefore failed with `trying to get slot "meta.data"`.

make_cluster_df <- function() {
    set.seed(42)
    data.frame(
        RNA_snn_res.0.2 = factor(sample(0:1, 60, replace = TRUE)),
        RNA_snn_res.0.4 = factor(sample(0:2, 60, replace = TRUE)),
        check.names = FALSE
    )
}

test_that("ClustreePlot() accepts a data.frame", {
    skip_if_not_installed("clustree")
    df <- make_cluster_df()

    p <- expect_no_error(
        ClustreePlot(df, prefix = "RNA_snn_res.")
    )
    expect_s3_class(p, "ggplot")
})

test_that("ClustreePlot() still accepts a Seurat object", {
    skip_if_not_installed("clustree")
    skip_if_not_installed("Seurat")
    suppressPackageStartupMessages(library(Seurat))

    set.seed(42)
    mat <- matrix(
        stats::rpois(20 * 60, lambda = 5),
        nrow = 20,
        dimnames = list(paste0("gene", 1:20), paste0("cell", 1:60))
    )
    obj <- suppressWarnings(CreateSeuratObject(mat))
    obj$RNA_snn_res.0.2 <- factor(sample(0:1, ncol(obj), replace = TRUE))
    obj$RNA_snn_res.0.4 <- factor(sample(0:2, ncol(obj), replace = TRUE))

    p <- expect_no_error(
        ClustreePlot(obj, prefix = "RNA_snn_res.")
    )
    expect_s3_class(p, "ggplot")
})

test_that("ClustreePlot() rejects unsupported input types with a clear error", {
    expect_error(
        ClustreePlot(list(), prefix = "RNA_snn_res."),
        "\\[ClustreePlot\\].*Seurat object or a data\\.frame"
    )
    expect_error(
        ClustreePlot(1:10, prefix = "RNA_snn_res."),
        "\\[ClustreePlot\\].*Seurat object or a data\\.frame"
    )
})
