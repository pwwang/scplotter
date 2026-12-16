# Pure generator helpers for the property tests. No side effects, no library() calls.

prop_clonal_df <- function(sizes, sample_name, prefix = "clon") {
    sizes <- as.integer(sizes)
    stopifnot(all(sizes >= 0L))
    ids <- paste0(prefix, seq_along(sizes))
    block <- function(i) {
        n <- sizes[i]
        if (n == 0L) {
            return(NULL)
        }
        data.frame(
            barcode = paste0(sample_name, "_", ids[i], "_", seq_len(n)),
            sample = sample_name,
            Sample = sample_name,
            CTaa = ids[i],
            CTgene = ids[i],
            CTnt = ids[i],
            CTstrict = ids[i],
            stringsAsFactors = FALSE
        )
    }
    do.call(rbind, lapply(seq_along(sizes), block))
}

prop_clonal_list <- function(sizes_matrix, sample_names = NULL, prefix = "clon") {
    sizes_matrix <- as.matrix(sizes_matrix)
    if (is.null(sample_names)) {
        sample_names <- paste0("S", seq_len(ncol(sizes_matrix)))
    }
    out <- lapply(seq_len(ncol(sizes_matrix)), function(j) {
        prop_clonal_df(sizes_matrix[, j], sample_names[j], prefix = prefix)
    })
    names(out) <- sample_names
    out
}

prop_gini_mean_diff <- function(x) {
    n <- length(x)
    if (n == 0L || sum(x) == 0) {
        return(NA_real_)
    }
    sum(abs(outer(x, x, "-"))) / (2 * n^2 * mean(x))
}

prop_wide_clones <- function(n_clones, groups = c("A", "B"), max_count = 8L) {
    ids <- paste0("C", seq_len(n_clones))
    df <- data.frame(
        CloneID = ids,
        stringsAsFactors = FALSE
    )
    for (g in groups) {
        df[[g]] <- sample.int(max_count, n_clones, replace = TRUE)
    }
    df
}

prop_size_data_long <- function(wide, groups = c("A", "B"), id = "CloneID") {
    rows <- list()
    for (g in groups) {
        vals <- wide[[g]]
        keep <- vals > 0
        if (any(keep)) {
            rows[[g]] <- data.frame(
                CloneID = wide[[id]][keep],
                group = g,
                count = vals[keep],
                fraction = vals[keep] / sum(vals),
                stringsAsFactors = FALSE
            )
        }
    }
    out <- do.call(rbind, rows)
    out$group <- factor(out$group, levels = groups)
    out
}

prop_enrichr_df <- function(n_terms, genes_per_term = 3L, odds = 1e6) {
    terms <- paste0("Term", seq_len(n_terms))
    genes <- lapply(seq_len(n_terms), function(i) {
        paste0("G", i, "_", seq_len(genes_per_term), collapse = ";")
    })
    data.frame(
        Term = terms,
        Overlap = "2/10",
        P.value = seq(0.01, 0.05, length.out = n_terms),
        Adjusted.P.value = seq(0.02, 0.06, length.out = n_terms),
        Odds.Ratio = rep(odds, n_terms),
        Combined.Score = seq(10, 20, length.out = n_terms),
        Genes = unlist(genes),
        stringsAsFactors = FALSE,
        row.names = NULL
    )
}

prop_cp_df <- function(n_terms, sig = 0.01, group = NULL) {
    desc <- paste0("Pathway", seq_len(n_terms))
    df <- data.frame(
        Description = desc,
        GeneRatio = "5/50",
        BgRatio = "100/1000",
        pvalue = rep(sig, n_terms),
        p.adjust = rep(sig, n_terms),
        qvalue = rep(sig, n_terms),
        Count = seq_len(n_terms),
        geneID = paste0("G", seq_len(n_terms), "/GX"),
        stringsAsFactors = FALSE
    )
    if (!is.null(group)) {
        df$Group <- group
    }
    df
}

prop_dummy_ggplot <- function() {
    df <- data.frame(x = 1:3, y = 1:3)
    ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
        ggplot2::scale_x_continuous() +
        ggplot2::scale_y_continuous() +
        ggplot2::scale_color_manual(values = "black") +
        ggplot2::scale_fill_manual(values = "black") +
        ggplot2::scale_size_continuous() +
        ggplot2::scale_alpha_continuous()
}
