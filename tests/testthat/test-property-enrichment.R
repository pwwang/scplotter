test_that("EnrichmentPlot enrichr input falls back to inferring n_input from Genes", {
    set.seed(20261216)
    n_cases <- sample(5:12, 1)
    for (ci in seq_len(n_cases)) {
        n_terms <- sample(2:5, 1)
        genes_per_term <- sample(2:4, 1)
        d <- prop_enrichr_df(n_terms, genes_per_term = genes_per_term, odds = 1e6)
        captured <- NULL
        local_mocked_bindings(
            BarPlot = function(data, ...) {
                captured <<- list(data = data, ...)
                "bar"
            },
            .package = "scplotter"
        )
        res <- EnrichmentPlot(d, plot_type = "bar", top_term = n_terms, metric = "p.adjust")
        expect_equal(res, "bar")
        expect_false(is.null(captured))
        expect_equal(nrow(captured$data), n_terms)
        expect_setequal(as.character(captured$data$Description), d$Term)
        expect_false("Genes" %in% colnames(captured$data))
        expect_true(all(grepl("/", captured$data$geneID, fixed = TRUE)))
        expect_false(any(grepl(";", captured$data$geneID, fixed = TRUE)))
    }
})

test_that("EnrichmentPlot top_term keeps exactly top_term rows even when significance ties", {
    set.seed(20261216)
    n_cases <- sample(10:20, 1)
    for (ci in seq_len(n_cases)) {
        n_terms <- sample(6:15, 1)
        k <- sample(1:(n_terms - 1), 1)
        sig <- sample(c(0.001, 0.01, 0.05), 1)
        d <- prop_cp_df(n_terms, sig = sig)
        captured <- NULL
        local_mocked_bindings(
            BarPlot = function(data, ...) {
                captured <<- list(data = data, ...)
                "bar"
            },
            .package = "scplotter"
        )
        res <- EnrichmentPlot(d, plot_type = "bar", top_term = k, metric = "p.adjust")
        expect_equal(res, "bar")
        expect_equal(nrow(captured$data), k)
        expect_equal(length(unique(as.character(captured$data$Description))), k)
        expect_equal(nrow(captured$data), nrow(unique(captured$data)))
    }
})
