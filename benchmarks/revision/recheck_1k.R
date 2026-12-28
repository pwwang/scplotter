#!/usr/bin/env Rscript
# Warm-cache recheck of the 1000-cell Seurat and h5ad timings (the first block of the
# main benchmark paid cold page-cache costs after fixture construction).
args <- commandArgs(trailingOnly = TRUE)
outdir <- args[1]
fixdir <- file.path(outdir, "fixtures")
suppressPackageStartupMessages({ library(hdf5r); library(jsonlite) })
rscript_bin <- file.path(R.home("bin"), "Rscript")
time_bin <- "/usr/bin/time"

measure_one <- function(label, n_cells, load_expr, plot_expr, render_build = TRUE) {
    tmp_r <- tempfile("bench_", fileext = ".R"); tmp_time <- tempfile("time_", fileext = ".txt")
    code <- paste0(
        "suppressPackageStartupMessages({ library(scplotter); library(ggplot2); library(hdf5r) })\n",
        "t_load0 <- proc.time()[['elapsed']]\n", load_expr, "\n",
        "t_load <- proc.time()[['elapsed']] - t_load0\n",
        "t0 <- proc.time()[['elapsed']]\n", "p <- (", plot_expr, ")\n",
        if (render_build) "gb <- ggplot2::ggplot_build(p)\n" else "",
        "t_plot <- proc.time()[['elapsed']] - t0\n",
        "t_save <- NA_real_\n",
        "if (inherits(p, c('ggplot', 'patchwork'))) {\n",
        "  ts0 <- proc.time()[['elapsed']]\n  pdf(NULL); print(p); dev.off()\n  t_save <- proc.time()[['elapsed']] - ts0\n}\n",
        "cat(sprintf('METRICS load=%.4f plot=%.4f draw=%.4f class=%s\\n', t_load, t_plot, t_save, paste(class(p), collapse=',')))\n"
    )
    writeLines(code, tmp_r)
    out <- system2(time_bin, c("-v", "-o", tmp_time, rscript_bin, "--vanilla", tmp_r), stdout = TRUE, stderr = TRUE)
    rc <- attr(out, "status"); if (is.null(rc)) rc <- 0L
    rss_kb <- NA_real_
    if (file.exists(tmp_time)) {
        tl <- readLines(tmp_time, warn = FALSE)
        m <- grep("Maximum resident set size", tl, value = TRUE)
        if (length(m) > 0) rss_kb <- as.numeric(sub(".*:\\s*", "", m[1]))
    }
    mline <- grep("^METRICS ", out, value = TRUE)
    t_load <- t_plot <- t_draw <- NA_real_; err <- NA_character_; pcls <- NA_character_
    if (rc == 0L && length(mline) > 0) {
        t_load <- as.numeric(sub(".*load=([0-9.]+).*", "\\1", mline[1]))
        t_plot <- as.numeric(sub(".*plot=([0-9.NA]+).*", "\\1", mline[1]))
        t_draw <- as.numeric(sub(".*draw=([0-9.NA]+).*", "\\1", mline[1]))
        pcls <- sub(".*class=", "", mline[1])
    } else err <- substr(paste(tail(out, 6), collapse = " | "), 1, 200)
    unlink(c(tmp_r, tmp_time))
    list(ok = (rc == 0L && length(mline) > 0), load_s = t_load, plot_s = t_plot, draw_s = t_draw,
         total_plot_s = if (!is.na(t_plot) && !is.na(t_draw)) t_plot + t_draw else t_plot,
         peak_rss_mb = if (!is.na(rss_kb)) round(rss_kb / 1024, 1) else NA_real_, error = err)
}

tasks <- list(
    list("CellDimPlot_Seurat_vector", "obj <- readRDS('FIX/seurat_1000.rds')", "CellDimPlot(obj, group_by = 'cell_type', reduction = 'umap')"),
    list("CellDimPlot_Seurat_raster", "obj <- readRDS('FIX/seurat_1000.rds')", "CellDimPlot(obj, group_by = 'cell_type', reduction = 'umap', raster = TRUE)"),
    list("CellDimPlot_Seurat_hex", "obj <- readRDS('FIX/seurat_1000.rds')", "CellDimPlot(obj, group_by = 'cell_type', reduction = 'umap', hex = TRUE)"),
    list("CellStatPlot_Seurat_bar", "obj <- readRDS('FIX/seurat_1000.rds')", "CellStatPlot(obj, ident = 'cell_type', group_by = 'condition', plot_type = 'bar')"),
    list("FeatureStatPlot_Seurat_violin", "obj <- readRDS('FIX/seurat_1000.rds')", "FeatureStatPlot(obj, features = c('G1','G2','G3'), ident = 'cell_type', plot_type = 'violin', layer = 'data')"),
    list("FeatureStatPlot_Seurat_violin_ds2k", "obj <- readRDS('FIX/seurat_1000.rds')", "FeatureStatPlot(obj, features = c('G1','G2','G3'), ident = 'cell_type', plot_type = 'violin', layer = 'data', downsample = 2000)"),
    list("FeatureStatPlot_Seurat_dot", "obj <- readRDS('FIX/seurat_1000.rds')", "FeatureStatPlot(obj, features = c('G1','G2','G3'), ident = 'cell_type', plot_type = 'dot', layer = 'data')"),
    list("ClustreePlot_Seurat", "obj <- readRDS('FIX/seurat_1000.rds')", "ClustreePlot(obj, prefix = 'RNA_snn_res.')"),
    list("CellDimPlot_H5File_vector", "h5p <- 'FIX/adata_1000.h5ad'", "CellDimPlot(h5p, group_by = 'cell_type', reduction = 'X_umap')"),
    list("FeatureStatPlot_H5File_violin", "h5p <- 'FIX/adata_1000.h5ad'", "FeatureStatPlot(h5p, features = c('G1','G2','G3'), ident = 'cell_type', plot_type = 'violin')")
)

# Warm-up pass first (throwaway) so page cache and lazily loaded namespaces are hot
invisible(measure_one("warmup", 1000, sub("FIX", fixdir, tasks[[1]][[2]]), tasks[[1]][[3]]))

res <- list()
for (tk in tasks) {
    runs <- lapply(1:3, function(k) measure_one(tk[[1]], 1000, sub("FIX", fixdir, tk[[2]]), tk[[3]]))
    ok <- all(vapply(runs, `[[`, logical(1), "ok"))
    med <- function(fld) median(vapply(runs, `[[`, numeric(1), fld), na.rm = TRUE)
    res[[length(res) + 1]] <- list(label = tk[[1]], n = 1000L, reps = 3L, ok = ok,
        plot_s_median = med("plot_s"), draw_s_median = med("draw_s"),
        total_plot_s_median = med("total_plot_s"), peak_rss_mb_median = med("peak_rss_mb"), runs = runs)
    cat(sprintf("%-38s ok=%s tot=%5.2fs plot=%5.2fs draw=%5.2fs rss=%6.1fMB\n",
                tk[[1]], ok, res[[length(res)]]$total_plot_s_median,
                res[[length(res)]]$plot_s_median, res[[length(res)]]$draw_s_median,
                res[[length(res)]]$peak_rss_mb_median))
}
writeLines(toJSON(list(timestamp_utc = format(as.POSIXct(Sys.time(), tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ"),
    note = "Warm-cache recheck of 1000-cell tasks after a discard warm-up run", scaling = res),
    auto_unbox = TRUE, pretty = TRUE), file.path(outdir, "scaling_1k_recheck.json"))
