# True HDF5 slicing for obsm embeddings and sparse Giotto subsetting.
#
# Fixtures are real HDF5 files laid out like an AnnData .h5ad: C-order obsm
# arrays, CSR X, and categorical obs. hdf5r exposes the C-order (n_cells,
# n_dims) obsm dataset as (n_dims, n_cells), so the R-side writer takes a
# matrix with rows = dimensions and columns = cells.

write_h5ad_fixture <- function(
    path, n_cells = 12L, n_dims = 10L, n_genes = 5L, n_vel_dims = 4L
) {
    cells <- paste0("cell", seq_len(n_cells))
    genes <- paste0("gene", seq_len(n_genes))
    emb <- matrix(seq_len(n_dims * n_cells), nrow = n_dims, ncol = n_cells)
    vel <- matrix(seq_len(n_vel_dims * n_cells), nrow = n_vel_dims, ncol = n_cells)

    h5 <- hdf5r::H5File$new(path, mode = "w")
    on.exit(h5$close_all(), add = TRUE)

    obs <- h5$create_group("obs")
    obs[["index"]] <- cells
    obs_group <- obs$create_group("group")
    obs_group[["categories"]] <- c("A", "B", "C")
    obs_group[["codes"]] <- rep(0:2, length.out = n_cells)
    obs[["n_counts"]] <- seq_len(n_cells)

    var <- h5$create_group("var")
    var[["_index"]] <- genes
    hdf5r::h5attr(var, "_index") <- "_index"

    obsm <- h5$create_group("obsm")
    obsm[["X_umap"]] <- emb
    obsm[["X_velocity"]] <- vel

    x <- h5$create_group("X")
    n_per_cell <- 2L
    x[["data"]] <- as.numeric(seq_len(n_cells * n_per_cell)) / 10
    x[["indices"]] <- as.integer((seq_len(n_cells * n_per_cell) - 1L) %% n_genes)
    x[["indptr"]] <- as.integer(c(0L, cumsum(rep(n_per_cell, n_cells))))
    x[["shape"]] <- as.integer(c(n_cells, n_genes))

    list(path = path, cells = cells, genes = genes, emb = emb, vel = vel)
}

# Extract the first (or only) ggplot from a plain ggplot or patchwork object.
first_plot <- function(p) {
    if (inherits(p, "patchwork")) p[[1]] else p
}

expect_same_plot_data <- function(p, q) {
    bp <- ggplot2::ggplot_build(p)$data
    bq <- ggplot2::ggplot_build(q)$data
    expect_length(bp, length(bq))
    for (i in seq_along(bp)) {
        expect_equal(bp[[i]], bq[[i]])
    }
}

test_that("h5_obsm_slice() reads only the requested dims from hdf5r obsm datasets", {
    skip_if_not_installed("hdf5r")
    path <- tempfile(fileext = ".h5ad")
    on.exit(unlink(path), add = TRUE)
    fx <- write_h5ad_fixture(path)
    h5 <- hdf5r::H5File$new(path, mode = "r")
    on.exit(h5$close_all(), add = TRUE)

    # AnnData stores C-order (n_cells, n_dims); hdf5r reports it reversed.
    expect_equal(h5[["obsm/X_umap"]]$dims, c(nrow(fx$emb), ncol(fx$emb)))

    # direct hdf5r hyperslab subsetting returns (length(dims), n_cells)
    raw <- h5[["obsm/X_umap"]][c(2, 4), , drop = FALSE]
    expect_equal(dim(raw), c(2L, ncol(fx$emb)))
    expect_equal(
        unname(t(raw)),
        unname(scplotter:::h5_obsm_slice(h5, "X_umap", dims = c(2, 4))$data)
    )

    # default and arbitrary dims, including non-contiguous, out-of-order and
    # duplicate selections (exercises hdf5r hyperslab/element selection)
    for (dims in list(1:2, c(2, 4), c(1, 3), c(4, 2), c(2, 2), 2L)) {
        res <- scplotter:::h5_obsm_slice(h5, "X_umap", dims = dims, col_names = TRUE)
        expect_equal(dim(res$data), c(ncol(fx$emb), length(dims)))
        expect_equal(unname(res$data), t(fx$emb[dims, , drop = FALSE]))
        expect_equal(colnames(res$data), as.character(dims))
        expect_equal(res$dims, seq_along(dims))
    }

    res <- scplotter:::h5_obsm_slice(h5, "X_umap", dims = c(1, 3, 5, 7, 9), col_names = FALSE)
    expect_equal(dim(res$data), c(ncol(fx$emb), 5L))
    expect_equal(unname(res$data), t(fx$emb[c(1, 3, 5, 7, 9), , drop = FALSE]))
    expect_null(colnames(res$data))

    res <- scplotter:::h5_obsm_slice(h5, "X_umap", dims = NULL, col_names = TRUE)
    expect_equal(unname(res$data), t(fx$emb[1:2, , drop = FALSE]))
    expect_equal(colnames(res$data), c("1", "2"))
    expect_null(res$dims)

    # non-numeric dims fall back to a full read with their original semantics
    res <- scplotter:::h5_obsm_slice(h5, "X_umap", dims = c("1", "2"), col_names = TRUE)
    expect_equal(unname(res$data), t(fx$emb))
    expect_equal(res$dims, c("1", "2"))

    expect_error(
        scplotter:::h5_obsm_slice(h5, "X_umap", dims = c(2, 12)),
        "does not have enough dimensions"
    )
})

test_that("h5_obsm_slice() handles non-H5D obsm encodings", {
    skip_if_not_installed("hdf5r")
    path <- tempfile(fileext = ".h5")
    on.exit(unlink(path), add = TRUE)

    n_cells <- 6L
    n_dims <- 2L
    h5 <- hdf5r::H5File$new(path, mode = "w")
    obsm <- h5$create_group("obsm")

    df_grp <- obsm$create_group("X_df")
    df_grp[["d1"]] <- as.numeric(seq_len(n_cells))
    df_grp[["d2"]] <- as.numeric(seq_len(n_cells) * 10)

    sparse_grp <- obsm$create_group("X_sparse")
    sparse_grp[["data"]] <- rep(1, n_cells * n_dims)
    sparse_grp[["indices"]] <- as.integer(rep(seq_len(n_dims) - 1L, times = n_cells))
    sparse_grp[["indptr"]] <- as.integer(seq(0L, n_cells * n_dims, by = n_dims))
    sparse_grp[["shape"]] <- as.integer(c(n_cells, n_dims))
    h5$close_all()

    h5 <- hdf5r::H5File$new(path, mode = "r")
    on.exit(h5$close_all(), add = TRUE)

    res <- scplotter:::h5_obsm_slice(h5, "X_df", dims = c(2, 1), col_names = TRUE)
    expect_equal(dim(res$data), c(n_cells, 2L))
    expect_equal(res$data[, 1], seq_len(n_cells) * 10)
    expect_equal(res$data[, 2], seq_len(n_cells))
    expect_equal(colnames(res$data), c("2", "1"))
    expect_equal(res$dims, 1:2)

    res <- scplotter:::h5_obsm_slice(h5, "X_sparse", dims = 2:1, col_names = TRUE)
    expect_equal(dim(res$data), c(n_cells, 2L))
    expect_equal(unname(res$data), matrix(1, nrow = n_cells, ncol = 2L))
    expect_equal(colnames(res$data), c("2", "1"))

    # in-memory matrix fallback
    mem <- list(obsm = list(X_mem = matrix(seq_len(n_cells * 3L), nrow = n_cells, ncol = 3L)))
    res <- scplotter:::h5_obsm_slice(mem, "X_mem", dims = c(1, 3), col_names = TRUE)
    expect_equal(dim(res$data), c(n_cells, 2L))
    expect_equal(unname(res$data), mem$obsm$X_mem[, c(1, 3), drop = FALSE])
    expect_equal(colnames(res$data), c("1", "3"))
    expect_equal(res$dims, 1:2)
})

test_that("CellDimPlot.H5File() slices obsm dims and matches full-read plots", {
    skip_if_not_installed("hdf5r")
    path <- tempfile(fileext = ".h5ad")
    on.exit(unlink(path), add = TRUE)
    fx <- write_h5ad_fixture(path)
    h5 <- hdf5r::H5File$new(path, mode = "r")
    on.exit(h5$close_all(), add = TRUE)

    obs_df <- scplotter:::h5group_to_dataframe(h5[["obs"]])
    ref_data <- cbind(t(fx$emb), obs_df)
    rownames(ref_data) <- fx$cells

    for (dims in list(1:2, c(2, 4), c(1, 3), c(4, 2))) {
        p <- CellDimPlot.H5File(h5, group_by = "group", dims = dims)
        p_ref <- plotthis::DimPlot(ref_data, group_by = "group", dims = dims)
        expect_s3_class(p, "ggplot")
        expect_equal(p$labels$x, as.character(dims[1]))
        expect_equal(p$labels$y, as.character(dims[2]))
        expect_same_plot_data(p, p_ref)
    }

    p_default <- CellDimPlot.H5File(h5, group_by = "group")
    p_default_ref <- plotthis::DimPlot(ref_data, group_by = "group")
    expect_same_plot_data(p_default, p_default_ref)

    # The 4-dim velocity reduction is sliced to its first two dims; passing
    # the full matrix makes VelocityPlot fail on mismatched dimensions.
    p_vel <- suppressWarnings(CellDimPlot.H5File(
        h5, group_by = "group", velocity = "X_velocity"
    ))
    p_vel_ref <- suppressWarnings(plotthis::DimPlot(
        ref_data,
        group_by = "group",
        velocity = t(fx$vel[1:2, , drop = FALSE])
    ))
    expect_s3_class(first_plot(p_vel), "ggplot")
    expect_same_plot_data(first_plot(p_vel), first_plot(p_vel_ref))

    expect_error(
        CellDimPlot.H5File(h5, group_by = "group", dims = c(1, 11)),
        "does not have enough dimensions"
    )
})

test_that("CellVelocityPlot.H5File() slices both reductions to two dims", {
    skip_if_not_installed("hdf5r")
    path <- tempfile(fileext = ".h5ad")
    on.exit(unlink(path), add = TRUE)
    fx <- write_h5ad_fixture(path)
    h5 <- hdf5r::H5File$new(path, mode = "r")
    on.exit(h5$close_all(), add = TRUE)

    obs_df <- scplotter:::h5group_to_dataframe(h5[["obs"]])
    cv <- CellVelocityPlot.H5File(
        h5, reduction = "X_umap", v_reduction = "X_velocity", group_by = "group"
    )
    cv_ref <- plotthis::VelocityPlot(
        embedding = t(fx$emb)[, 1:2, drop = FALSE],
        v_embedding = t(fx$vel)[, 1:2, drop = FALSE],
        group_by = obs_df$group
    )
    expect_s3_class(cv, "ggplot")
    expect_equal(cv$labels$x, cv_ref$labels$x)
    expect_equal(cv$labels$y, cv_ref$labels$y)
    expect_same_plot_data(cv, cv_ref)
})

test_that("h5ad path methods slice obsm dims like the H5File methods", {
    skip_if_not_installed("hdf5r")
    path <- tempfile(fileext = ".h5ad")
    on.exit(unlink(path), add = TRUE)
    fx <- write_h5ad_fixture(path)

    h5 <- hdf5r::H5File$new(path, mode = "r")
    obs_df <- scplotter:::h5group_to_dataframe(h5[["obs"]])
    X <- scplotter:::h5group_to_matrix(h5[["X"]])
    h5$close_all()
    rownames(X) <- fx$genes

    ref_dim <- cbind(t(fx$emb), obs_df)
    rownames(ref_dim) <- fx$cells
    p <- CellDimPlot(path, group_by = "group", dims = c(2, 4))
    p_ref <- plotthis::DimPlot(ref_dim, group_by = "group", dims = c(2, 4))
    expect_same_plot_data(p, p_ref)

    cv <- CellVelocityPlot(
        path, reduction = "X_umap", v_reduction = "X_velocity", group_by = "group"
    )
    cv_ref <- plotthis::VelocityPlot(
        embedding = t(fx$emb)[, 1:2, drop = FALSE],
        v_embedding = t(fx$vel)[, 1:2, drop = FALSE],
        group_by = obs_df$group
    )
    expect_same_plot_data(cv, cv_ref)

    ref_fs <- cbind(t(fx$emb), obs_df, t(as.matrix(X["gene1", , drop = FALSE])))
    f <- FeatureStatPlot(
        path,
        features = "gene1", plot_type = "dim",
        reduction = "X_umap", dims = c(2, 4)
    )
    f_ref <- plotthis::FeatureDimPlot(ref_fs, dims = c(2, 4), features = "gene1")
    expect_same_plot_data(f, f_ref)
})

test_that("FeatureStatPlot.H5File() slices obsm dims and matches full-read plots", {
    skip_if_not_installed("hdf5r")
    path <- tempfile(fileext = ".h5ad")
    on.exit(unlink(path), add = TRUE)
    fx <- write_h5ad_fixture(path)
    h5 <- hdf5r::H5File$new(path, mode = "r")
    on.exit(h5$close_all(), add = TRUE)

    obs_df <- scplotter:::h5group_to_dataframe(h5[["obs"]])
    X <- scplotter:::h5group_to_matrix(h5[["X"]])
    rownames(X) <- fx$genes
    ref_data <- cbind(
        t(fx$emb),
        obs_df,
        t(as.matrix(X["gene1", , drop = FALSE]))
    )

    for (dims in list(1:2, c(2, 4), c(1, 3))) {
        p <- FeatureStatPlot.H5File(
            h5,
            features = "gene1", plot_type = "dim",
            reduction = "X_umap", dims = dims
        )
        p_ref <- plotthis::FeatureDimPlot(ref_data, dims = dims, features = "gene1")
        expect_s3_class(p, "ggplot")
        expect_equal(p$labels$x, as.character(dims[1]))
        expect_equal(p$labels$y, as.character(dims[2]))
        expect_same_plot_data(p, p_ref)
    }

    # non-dim plot types still shrink dims to the requested embedding columns
    for (dims in list(1:2, c(2, 4))) {
        p_violin <- FeatureStatPlot.H5File(
            h5,
            features = "gene1", plot_type = "violin",
            reduction = "X_umap", ident = "group", dims = dims
        )
        ref_violin <- scplotter:::.feature_stat_plot(
            data = ref_data, features = "gene1", plot_type = "violin",
            should_shrink = TRUE, should_pivot = TRUE, downsample = NULL,
            dims = dims, ident = "group", center_zero = FALSE
        )
        expect_s3_class(p_violin, "ggplot")
        expect_same_plot_data(p_violin, ref_violin)
    }

    # without a reduction, the metadata-only path is unchanged
    p_noreduc <- FeatureStatPlot.H5File(
        h5,
        features = "gene1", plot_type = "violin",
        reduction = NULL, ident = "group"
    )
    expect_s3_class(p_noreduc, "ggplot")

    expect_error(
        FeatureStatPlot.H5File(
            h5,
            features = "gene1", plot_type = "dim",
            reduction = "X_umap", dims = c(2, 12)
        ),
        "does not have enough dimensions"
    )
})

test_that("SpatFeaturePlot() preserves expression values after sparse subsetting", {
    skip_if_not_installed("GiottoClass", "0.5.1")
    skip_if_not_installed("GiottoData", "0.3.8")
    g <- GiottoData::loadGiottoMini("visium")
    feats <- head(GiottoClass::featIDs(g, feat_type = "rna"), 2)
    skip_if(length(feats) < 1L, "mini object has no features")

    p2 <- SpatFeaturePlot(g, features = feats)
    expect_s3_class(p2, "ggplot")

    # single-feature path: expression values align with the source matrix
    p1 <- SpatFeaturePlot(g, features = feats[1], upper_quantile = 1)
    expect_s3_class(p1, "ggplot")
    expect_gt(sum(vapply(ggplot2::ggplot_build(p1)$data, nrow, integer(1))), 0)

    plot_data <- as.data.frame(p1$layers[[1]]$data)
    expr <- GiottoClass::getExpression(
        g,
        spat_unit = "cell", feat_type = "rna",
        values = "normalized", output = "matrix"
    )
    cell_ids <- as.character(plot_data$cell_ID)
    expect_equal(
        as.numeric(plot_data[[feats[1]]]),
        as.numeric(expr[feats[1], cell_ids, drop = FALSE])
    )
})
