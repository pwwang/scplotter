#!/usr/bin/env Rscript
# Reproducible data-size scaling and task-complexity benchmark for scplotter (R1.3 & R2.2).
# Runs each timing cell in an isolated Rscript --vanilla subprocess wrapped in /usr/bin/time -v
# to measure true wall-clock elapsed time and peak RSS (MB) without cross-call contamination.
#
# Usage:
#   Rscript --vanilla run_scaling_benchmark.R <outdir>

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else "/mnt/f/E/hermes-workspace/scplotter/revision-runs/benchmarks"
fixdir <- file.path(outdir, "fixtures")
dir.create(fixdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "logs"), recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
    library(Matrix)
    library(SeuratObject)
    library(Seurat)
    library(hdf5r)
    library(jsonlite)
})

rscript_bin <- file.path(R.home("bin"), "Rscript")
time_bin <- "/usr/bin/time"

cat("=== Environment ===\n")
cat("R:", R.version.string, "\n")
cat("scplotter:", as.character(packageVersion("scplotter")), "\n")
cat("plotthis:", as.character(packageVersion("plotthis")), "\n")
cat("Seurat:", as.character(packageVersion("Seurat")), "\n")
cat("SeuratObject:", as.character(packageVersion("SeuratObject")), "\n")
cat("hdf5r:", as.character(packageVersion("hdf5r")), "\n")

# ---------------------------------------------------------------------------
# 1. Build synthetic sparse fixtures (1k, 10k, 50k, 100k cells; 2,000 genes)
# ---------------------------------------------------------------------------
sizes <- c(1000L, 10000L, 50000L, 100000L)
n_genes <- 2000L
gene_names <- paste0("G", seq_len(n_genes))
cell_types <- c("CD4 T", "CD8 T", "B cell", "Monocyte", "NK cell")
conditions <- c("Ctrl", "Stim")

write_csr_h5group <- function(parent, name, mat_gc) {
    # AnnData stores X as (n_cells x n_genes) CSR, which corresponds to
    #CSC of t(mat_gc) -> i.e. dgCMatrix mat_gc (genes x cells) has exact CSR arrays!
    stopifnot(inherits(mat_gc, "dgCMatrix"))
    grp <- parent$create_group(name)
    grp$create_dataset("data", robj = mat_gc@x)
    grp$create_dataset("indices", robj = as.integer(mat_gc@i))
    grp$create_dataset("indptr", robj = as.integer(mat_gc@p))
    # shape = c(n_cells, n_genes) in AnnData convention (h5group_to_matrix reverses it)
    grp$create_dataset("shape", robj = as.integer(c(ncol(mat_gc), nrow(mat_gc))))
    grp
}

write_categorical_h5 <- function(parent, name, vec) {
    f <- factor(vec)
    g <- parent$create_group(name)
    g$create_dataset("categories", robj = as.character(levels(f)))
    g$create_dataset("codes", robj = as.integer(as.integer(f) - 1L))
    g
}

make_fixture <- function(n_cells) {
    rds_path <- file.path(fixdir, sprintf("seurat_%d.rds", n_cells))
    h5_path <- file.path(fixdir, sprintf("adata_%d.h5ad", n_cells))
    if (file.exists(rds_path) && file.exists(h5_path)) {
        cat(sprintf("Fixture %d exists, reusing.\n", n_cells))
        return(invisible(NULL))
    }
    cat(sprintf("Building fixtures for n_cells=%d ...\n", n_cells))
    set.seed(20261228L + n_cells)
    cells <- paste0("C", seq_len(n_cells))

    # ~3% nonzero sparse counts (realistic scRNA-seq sparsity, fits easily in RAM at 100k x 2k = ~6M nnz)
    nnz <- as.integer(round(n_cells * n_genes * 0.03))
    ri <- sample.int(n_genes, nnz, replace = TRUE)
    ci <- sample.int(n_cells, nnz, replace = TRUE)
    xv <- as.numeric(sample.int(10L, nnz, replace = TRUE))
    counts <- sparseMatrix(i = ri, j = ci, x = xv, dims = c(n_genes, n_cells),
                           dimnames = list(gene_names, cells))
    counts <- as(counts, "dgCMatrix")

    # Normalized data layer (log1p of counts, preserves sparsity)
    data_mat <- counts
    data_mat@x <- log1p(data_mat@x)

    ct <- factor(sample(cell_types, n_cells, replace = TRUE), levels = cell_types)
    cond <- factor(sample(conditions, n_cells, replace = TRUE), levels = conditions)
    meta <- data.frame(
        cell_type = ct,
        condition = cond,
        score = rnorm(n_cells),
        RNA_snn_res.0.2 = factor(sample(0:2, n_cells, replace = TRUE)),
        RNA_snn_res.0.4 = factor(sample(0:4, n_cells, replace = TRUE)),
        RNA_snn_res.0.6 = factor(sample(0:6, n_cells, replace = TRUE)),
        row.names = cells
    )

    obj <- CreateSeuratObject(counts = counts, meta.data = meta)
    obj <- SetAssayData(obj, layer = "data", new.data = data_mat)

    # 10-D embedding (tests HDF5 full-matrix read overhead too!)
    umap10 <- matrix(rnorm(n_cells * 10L), nrow = n_cells, ncol = 10L,
                     dimnames = list(cells, paste0("UMAP_", seq_len(10L))))
    obj[["umap"]] <- CreateDimReducObject(embeddings = umap10, key = "UMAP_", assay = "RNA")

    saveRDS(obj, rds_path, compress = FALSE)

    # Matching .h5ad layout
    if (file.exists(h5_path)) file.remove(h5_path)
    h5 <- H5File$new(h5_path, mode = "w")
    on.exit(h5$close_all(), add = TRUE)
    write_csr_h5group(h5, "X", data_mat)
    obs <- h5$create_group("obs")
    obs$create_dataset("index", robj = cells)
    write_categorical_h5(obs, "cell_type", ct)
    write_categorical_h5(obs, "condition", cond)
    obs$create_dataset("score", robj = meta$score)
    var_g <- h5$create_group("var")
    var_g$create_dataset("index", robj = gene_names)
    hdf5r::h5attr(var_g, "_index") <- "index"
    obsm <- h5$create_group("obsm")
    # Store transposed (10 x n_cells) in HDF5 so t($read()) gives (n_cells x 10)
    obsm$create_dataset("X_umap", robj = t(umap10))
    h5$close_all()
    on.exit(NULL)
    cat(sprintf("  RDS: %.1f MB | H5AD: %.1f MB\n",
                file.info(rds_path)$size / 1024^2, file.info(h5_path)$size / 1024^2))
}

for (n in sizes) make_fixture(n)

# CCC scaled fixtures
make_ccc_fixture <- function(n_rows) {
    p <- file.path(fixdir, sprintf("ccc_%d.rds", n_rows))
    if (file.exists(p)) return(invisible(NULL))
    set.seed(1234L + n_rows)
    cts <- paste0("CT", seq_len(10L))
    df <- data.frame(
        source = sample(cts, n_rows, replace = TRUE),
        target = sample(cts, n_rows, replace = TRUE),
        ligand = paste0("L", sample.int(300L, n_rows, replace = TRUE)),
        receptor = paste0("R", sample.int(300L, n_rows, replace = TRUE)),
        lr_means = runif(n_rows, 0.05, 5.0),
        cellphone_pvals = runif(n_rows, 1e-6, 0.05),
        stringsAsFactors = FALSE
    )
    saveRDS(df, p, compress = FALSE)
}
for (nr in c(4000L, 20000L)) make_ccc_fixture(nr)

# Clonal scaled fixtures (list of G sample data.frames, total cells = n_cells)
make_clonal_fixture <- function(n_cells, n_groups = 4L) {
    p <- file.path(fixdir, sprintf("clonal_%d_g%d.rds", n_cells, n_groups))
    if (file.exists(p)) return(invisible(NULL))
    set.seed(4321L + n_cells + n_groups)
    per_g <- max(100L, as.integer(round(n_cells / n_groups)))
    pool <- paste0("CASS", sample(100000:999999, max(500L, as.integer(per_g / 2L)), replace = FALSE), "EQYF")
    vgenes <- paste0("TRBV", seq_len(20L))
    jgenes <- paste0("TRBJ", seq_len(10L))
    out <- lapply(seq_len(n_groups), function(g) {
        vg <- sample(vgenes, per_g, replace = TRUE)
        jg <- sample(jgenes, per_g, replace = TRUE)
        aa <- sample(pool, per_g, replace = TRUE)
        data.frame(
            barcode = paste0("S", g, "_", seq_len(per_g)),
            Sample = paste0("S", g),
            CTgene = paste0(vg, ".", jg),
            CTnt = "ACGTACGTACGT",
            CTaa = aa,
            CTstrict = paste0(vg, ".", jg, ".", aa),
            stringsAsFactors = FALSE
        )
    })
    names(out) <- paste0("S", seq_len(n_groups))
    saveRDS(out, p, compress = FALSE)
}
for (nc in c(1000L, 10000L, 50000L)) make_clonal_fixture(nc, 4L)
for (ng in c(8L, 16L)) make_clonal_fixture(10000L, ng)

# ---------------------------------------------------------------------------
# 2. Subprocess measurement harness (wall clock + peak RSS via /usr/bin/time)
# ---------------------------------------------------------------------------
measure_one <- function(label, n_cells, load_expr, plot_expr, render_build = TRUE) {
    tmp_r <- tempfile("bench_", fileext = ".R")
    tmp_png <- tempfile("bench_", fileext = ".png")
    tmp_time <- tempfile("time_", fileext = ".txt")
    code <- paste0(
        "suppressPackageStartupMessages({ library(scplotter); library(ggplot2); library(hdf5r) })\n",
        "t_load0 <- proc.time()[['elapsed']]\n",
        load_expr, "\n",
        "t_load <- proc.time()[['elapsed']] - t_load0\n",
        "t0 <- proc.time()[['elapsed']]\n",
        "p <- (", plot_expr, ")\n",
        if (render_build) "gb <- ggplot2::ggplot_build(p)\n" else "",
        "t_plot <- proc.time()[['elapsed']] - t0\n",
        "t_save <- NA_real_\n",
        "if (inherits(p, c('ggplot', 'patchwork'))) {\n",
        "  ts0 <- proc.time()[['elapsed']]\n",
        "  pdf(NULL); print(p); dev.off()\n",
        "  t_save <- proc.time()[['elapsed']] - ts0\n",
        "}\n",
        "cat(sprintf('METRICS load=%.4f plot=%.4f draw=%.4f class=%s\\n', t_load, t_plot, t_save, paste(class(p), collapse=',')))\n"
    )
    writeLines(code, tmp_r)
    out <- system2(
        time_bin,
        c("-v", "-o", tmp_time, rscript_bin, "--vanilla", tmp_r),
        stdout = TRUE, stderr = TRUE
    )
    rc <- attr(out, "status")
    if (is.null(rc)) rc <- 0L
    rss_kb <- NA_real_
    if (file.exists(tmp_time)) {
        tl <- readLines(tmp_time, warn = FALSE)
        m <- grep("Maximum resident set size", tl, value = TRUE)
        if (length(m) > 0) rss_kb <- as.numeric(sub(".*:\\s*", "", m[1]))
    }
    mline <- grep("^METRICS ", out, value = TRUE)
    t_load <- t_plot <- t_draw <- NA_real_
    pcls <- NA_character_
    err <- NA_character_
    if (rc == 0L && length(mline) > 0) {
        t_load <- as.numeric(sub(".*load=([0-9.NA]+).*", "\\1", mline[1]))
        t_plot <- as.numeric(sub(".*plot=([0-9.NA]+).*", "\\1", mline[1]))
        t_draw <- as.numeric(sub(".*draw=([0-9.NA]+).*", "\\1", mline[1]))
        pcls <- sub(".*class=", "", mline[1])
    } else {
        err <- substr(paste(tail(out, 6), collapse = " | "), 1, 240)
    }
    unlink(c(tmp_r, tmp_png, tmp_time))
    list(
        label = label, n = n_cells, ok = (rc == 0L && length(mline) > 0),
        load_s = t_load, plot_s = t_plot, draw_s = t_draw,
        total_plot_s = if (!is.na(t_plot) && !is.na(t_draw)) t_plot + t_draw else t_plot,
        peak_rss_mb = if (!is.na(rss_kb)) round(rss_kb / 1024, 1) else NA_real_,
        plot_class = pcls, error = err
    )
}

run_repeats <- function(label, n_cells, load_expr, plot_expr, reps = 3L, render_build = TRUE) {
    runs <- lapply(seq_len(reps), function(k) measure_one(label, n_cells, load_expr, plot_expr, render_build))
    ok_all <- all(vapply(runs, function(x) isTRUE(x$ok), logical(1)))
    if (!ok_all) {
        cat(sprintf("FAIL %-38s n=%-7d err=%s\n", label, n_cells, runs[[which(!vapply(runs, `[[`, logical(1), "ok"))[1]]]$error))
    } else {
        med_p <- median(vapply(runs, `[[`, numeric(1), "plot_s"), na.rm = TRUE)
        med_d <- median(vapply(runs, `[[`, numeric(1), "draw_s"), na.rm = TRUE)
        med_tot <- median(vapply(runs, `[[`, numeric(1), "total_plot_s"), na.rm = TRUE)
        med_rss <- median(vapply(runs, `[[`, numeric(1), "peak_rss_mb"), na.rm = TRUE)
        cat(sprintf("OK   %-38s n=%-7d plot=%6.2fs draw=%6.2fs tot=%6.2fs rss=%7.1fMB\n",
                    label, n_cells, med_p, med_d, med_tot, med_rss))
    }
    list(
        label = label, n = n_cells, reps = reps, ok = ok_all,
        plot_s_median = if (any(!is.na(vapply(runs, `[[`, numeric(1), "plot_s")))) median(vapply(runs, `[[`, numeric(1), "plot_s"), na.rm = TRUE) else NA_real_,
        draw_s_median = if (any(!is.na(vapply(runs, `[[`, numeric(1), "draw_s")))) median(vapply(runs, `[[`, numeric(1), "draw_s"), na.rm = TRUE) else NA_real_,
        total_plot_s_median = if (any(!is.na(vapply(runs, `[[`, numeric(1), "total_plot_s")))) median(vapply(runs, `[[`, numeric(1), "total_plot_s"), na.rm = TRUE) else NA_real_,
        peak_rss_mb_median = if (any(!is.na(vapply(runs, `[[`, numeric(1), "peak_rss_mb")))) median(vapply(runs, `[[`, numeric(1), "peak_rss_mb"), na.rm = TRUE) else NA_real_,
        runs = runs
    )
}

cat("\n=== 1. Scaling Benchmarks (median of 3 isolated subprocesses) ===\n")
scaling <- list()
for (n in sizes) {
    rds <- file.path(fixdir, sprintf("seurat_%d.rds", n))
    h5 <- file.path(fixdir, sprintf("adata_%d.h5ad", n))
    le_s <- sprintf("obj <- readRDS('%s')", rds)
    le_h <- sprintf("h5p <- '%s'", h5)
    reps_n <- if (n <= 50000L) 3L else 2L

    scaling[[length(scaling) + 1L]] <- run_repeats("CellDimPlot_Seurat_vector", n, le_s,
        "CellDimPlot(obj, group_by = 'cell_type', reduction = 'umap')", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("CellDimPlot_Seurat_raster", n, le_s,
        "CellDimPlot(obj, group_by = 'cell_type', reduction = 'umap', raster = TRUE)", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("CellDimPlot_Seurat_hex", n, le_s,
        "CellDimPlot(obj, group_by = 'cell_type', reduction = 'umap', hex = TRUE)", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("CellStatPlot_Seurat_bar", n, le_s,
        "CellStatPlot(obj, ident = 'cell_type', group_by = 'condition', plot_type = 'bar')", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("FeatureStatPlot_Seurat_violin", n, le_s,
        "FeatureStatPlot(obj, features = c('G1','G2','G3'), ident = 'cell_type', plot_type = 'violin', layer = 'data')", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("FeatureStatPlot_Seurat_violin_ds2k", n, le_s,
        "FeatureStatPlot(obj, features = c('G1','G2','G3'), ident = 'cell_type', plot_type = 'violin', layer = 'data', downsample = 2000)", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("FeatureStatPlot_Seurat_dot", n, le_s,
        "FeatureStatPlot(obj, features = c('G1','G2','G3'), ident = 'cell_type', plot_type = 'dot', layer = 'data')", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("ClustreePlot_Seurat", n, le_s,
        "ClustreePlot(obj, prefix = 'RNA_snn_res.')", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("CellDimPlot_H5File_vector", n, le_h,
        "CellDimPlot(h5p, group_by = 'cell_type', reduction = 'X_umap')", reps = reps_n)
    scaling[[length(scaling) + 1L]] <- run_repeats("FeatureStatPlot_H5File_violin", n, le_h,
        "FeatureStatPlot(h5p, features = c('G1','G2','G3'), ident = 'cell_type', plot_type = 'violin')", reps = reps_n)
}

# CCC scaling
for (nr in c(437L, 4000L, 20000L)) {
    le_c <- if (nr == 437L) "df <- scplotter::cellphonedb_res" else sprintf("df <- readRDS('%s')", file.path(fixdir, sprintf("ccc_%d.rds", nr)))
    scaling[[length(scaling) + 1L]] <- run_repeats("CCCPlot_agg_dot", nr, le_c,
        "CCCPlot(df, plot_type = 'dot', method = 'aggregation')", reps = 3L)
    scaling[[length(scaling) + 1L]] <- run_repeats("CCCPlot_agg_heatmap", nr, le_c,
        "CCCPlot(df, plot_type = 'heatmap', method = 'aggregation')", reps = 3L)
    if (nr <= 4000L) {
        scaling[[length(scaling) + 1L]] <- run_repeats("CCCPlot_inter_box", nr, le_c,
            "CCCPlot(df, plot_type = 'box', method = 'interaction')", reps = 3L)
    }
}

# Clonal scaling (cell count & group count)
for (nc in c(1000L, 10000L, 50000L)) {
    le_cl <- sprintf("cl <- readRDS('%s')", file.path(fixdir, sprintf("clonal_%d_g4.rds", nc)))
    scaling[[length(scaling) + 1L]] <- run_repeats("ClonalVolumePlot_g4", nc, le_cl,
        "ClonalVolumePlot(cl)", reps = 3L)
    scaling[[length(scaling) + 1L]] <- run_repeats("ClonalDiversityPlot_shannon_g4", nc, le_cl,
        "ClonalDiversityPlot(cl, method = 'shannon')", reps = 3L)
    scaling[[length(scaling) + 1L]] <- run_repeats("ClonalOverlapPlot_g4", nc, le_cl,
        "ClonalOverlapPlot(cl, method = 'morisita')", reps = 3L)
    if (nc <= 10000L) {
        scaling[[length(scaling) + 1L]] <- run_repeats("ClonalRarefactionPlot_nboot2", nc, le_cl,
            "ClonalRarefactionPlot(cl, n_boots = 2)", reps = 3L)
    }
}
for (ng in c(8L, 16L)) {
    le_cg <- sprintf("cl <- readRDS('%s')", file.path(fixdir, sprintf("clonal_10000_g%d.rds", ng)))
    scaling[[length(scaling) + 1L]] <- run_repeats(sprintf("ClonalOverlapPlot_10k_g%d", ng), ng, le_cg,
        "ClonalOverlapPlot(cl, method = 'morisita')", reps = 3L)
}

cat("\n=== 2. Graded Task-Complexity API Suite ===\n")
tasks <- list(
    list(id = "simple_celldim", tier = "simple", load = "data(pancreas_sub, package='scplotter')", expr = "CellDimPlot(pancreas_sub, group_by = 'CellType')"),
    list(id = "simple_cellstat", tier = "simple", load = "data(ifnb_sub, package='scplotter')", expr = "CellStatPlot(ifnb_sub, ident = 'seurat_annotations')"),
    list(id = "simple_ccc_dot", tier = "simple", load = "data(cellphonedb_res, package='scplotter')", expr = "CCCPlot(cellphonedb_res)"),
    list(id = "mod_featurestat_split_violin", tier = "moderate", load = "data(ifnb_sub, package='scplotter')", expr = "FeatureStatPlot(ifnb_sub, features = c('ISG15','IFIT1'), ident = 'seurat_annotations', group_by = 'stim', plot_type = 'violin', add_box = TRUE, layer = 'data')"),
    list(id = "mod_celldim_density", tier = "moderate", load = "data(pancreas_sub, package='scplotter')", expr = "CellDimPlot(pancreas_sub, group_by = 'CellType', add_density = TRUE)"),
    list(id = "mod_ccc_network", tier = "moderate", load = "data(cellphonedb_res, package='scplotter')", expr = "CCCPlot(cellphonedb_res, plot_type = 'network')"),
    list(id = "mod_ccc_chord", tier = "moderate", load = "data(cellphonedb_res, package='scplotter')", expr = "CCCPlot(cellphonedb_res, plot_type = 'chord')"),
    list(id = "mod_clustree", tier = "moderate", load = "data(ifnb_sub, package='scplotter')", expr = "ClustreePlot(ifnb_sub, prefix = 'RNA_snn_res.')"),
    list(id = "mod_clonal_residency", tier = "moderate", load = "data(contig_list, package='scRepertoire'); comb <- scRepertoire::combineTCR(contig_list, samples = names(contig_list))", expr = "ClonalResidencyPlot(comb[1:2])"),
    list(id = "mod_clonal_diversity", tier = "moderate", load = "data(contig_list, package='scRepertoire'); comb <- scRepertoire::combineTCR(contig_list, samples = names(contig_list))", expr = "ClonalDiversityPlot(comb, method = 'shannon')"),
    list(id = "mod_enrichment_dot", tier = "moderate", load = "df <- data.frame(ID=paste0('GO:',1:8), Description=paste('Term',1:8), GeneRatio='5/100', BgRatio='20/1000', pvalue=seq(1e-4, 0.04, length.out=8), p.adjust=seq(5e-4, 0.08, length.out=8), qvalue=seq(5e-4, 0.08, length.out=8), Count=8:1)", expr = "EnrichmentPlot(df, plot_type = 'dot', top_term = 5)"),
    list(id = "cpx_clonal_selector_dsl", tier = "complex", load = "data(contig_list, package='scRepertoire'); comb <- scRepertoire::combineTCR(contig_list, samples = names(contig_list))", expr = "ClonalCompositionPlot(comb, clones = 'shared() & gt(2)')"),
    list(id = "cpx_clonal_rarefaction", tier = "complex", load = "data(contig_list, package='scRepertoire'); comb <- scRepertoire::combineTCR(contig_list, samples = names(contig_list))", expr = "ClonalRarefactionPlot(comb, n_boots = 2)"),
    list(id = "cpx_ccc_linkedheatmap", tier = "complex", load = "data(cellphonedb_res, package='scplotter')", expr = "CCCPlot(cellphonedb_res, plot_type = 'linkedheatmap')"),
    list(id = "cpx_ccc_interaction_net", tier = "complex", load = "data(cellphonedb_res, package='scplotter'); sub <- cellphonedb_res[cellphonedb_res$source %in% c('Dendritic','CD14+ Monocyte'), ]", expr = "CCCPlot(sub, plot_type = 'network', method = 'interaction', node_size_by = 1)"),
    list(id = "cpx_spatial_giotto_visium", tier = "complex", load = "g <- GiottoData::loadGiottoMini('visium')", expr = "SpatDimPlot(g, group_by = 'leiden_clus', image = TRUE)"),
    list(id = "cpx_spatial_giotto_cosmx_mol", tier = "complex", load = "g <- GiottoData::loadGiottoMini('cosmx'); f <- head(GiottoClass::featIDs(g, feat_type='rna'), 2)", expr = "SpatDimPlot(g, group_by = 'molecules', features = f, nmols = 1000)"),
    list(id = "cpx_spatial_giotto_cosmx_shapes", tier = "complex", load = "g <- GiottoData::loadGiottoMini('cosmx')", expr = "SpatDimPlot(g, group_by = 'list_ID', shapes = TRUE)")
)

complexity <- lapply(tasks, function(tk) {
    res <- measure_one(tk$id, NA_integer_, tk$load, tk$expr, render_build = TRUE)
    res$tier <- tk$tier
    cat(sprintf("%-5s [%-8s] %-34s plot=%5.2fs draw=%5.2fs rss=%6.1fMB %s\n",
                if (res$ok) "OK" else "FAIL", tk$tier, tk$id,
                ifelse(is.na(res$plot_s), -1, res$plot_s),
                ifelse(is.na(res$draw_s), -1, res$draw_s),
                ifelse(is.na(res$peak_rss_mb), -1, res$peak_rss_mb),
                if (res$ok) "" else substr(res$error, 1, 100)))
    res
})

out_json <- file.path(outdir, "scaling_complexity_results.json")
writeLines(jsonlite::toJSON(list(
    timestamp_utc = format(as.POSIXct(Sys.time(), tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ"),
    environment = list(
        r_version = R.version.string,
        platform = R.version$platform,
        cpu_count = parallel::detectCores(),
        scplotter = as.character(packageVersion("scplotter")),
        plotthis = as.character(packageVersion("plotthis")),
        Seurat = as.character(packageVersion("Seurat")),
        SeuratObject = as.character(packageVersion("SeuratObject")),
        hdf5r = as.character(packageVersion("hdf5r")),
        scRepertoire = as.character(packageVersion("scRepertoire")),
        GiottoClass = as.character(packageVersion("GiottoClass"))
    ),
    scaling = scaling,
    complexity = complexity
), auto_unbox = TRUE, pretty = TRUE), out_json)

cat("\nWROTE:", out_json, "\n")
cat("COMPLEXITY_PASS:", sum(vapply(complexity, function(x) isTRUE(x$ok), logical(1))), "/", length(complexity), "\n")
cat("SCALING_PASS:", sum(vapply(scaling, function(x) isTRUE(x$ok), logical(1))), "/", length(scaling), "\n")
