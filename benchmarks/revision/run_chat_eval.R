#!/usr/bin/env Rscript
# Live SCPlotterChat evaluation (R1.2 & R2.2 task-complexity)
# Loads OPENROUTER_API_KEY from ~/github/scplotter/.env without printing it.

args <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else "/mnt/f/E/hermes-workspace/scplotter/revision-runs/chat-eval"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "plots"), recursive = TRUE, showWarnings = FALSE)

# Load .env cleanly
env_file <- path.expand("~/github/scplotter/.env")
if (file.exists(env_file)) {
    for (ln in readLines(env_file, warn = FALSE)) {
        ln <- trimws(ln)
        if (!nzchar(ln) || startsWith(ln, "#") || !grepl("=", ln)) next
        k <- sub("=.*$", "", ln)
        v <- sub("^[^=]*=", "", ln)
        v <- gsub("^['\"]|['\"]$", "", v)
        do.call(Sys.setenv, setNames(list(v), k))
    }
}
api_key <- Sys.getenv("OPENROUTER_API_KEY")
if (!nzchar(api_key)) stop("OPENROUTER_API_KEY not set")

suppressPackageStartupMessages({
    library(scplotter)
    library(tidyprompt)
    library(ggplot2)
    library(jsonlite)
})

data(cellphonedb_res, package = "scplotter")
data(pancreas_sub, package = "scplotter")
data(ifnb_sub, package = "scplotter")

model_candidates <- c("~deepseek/deepseek-v4-flash-latest", "deepseek/deepseek-chat", "openai/gpt-4o-mini")
chosen_model <- NULL
provider <- NULL

for (m in model_candidates) {
    cat("Probing OpenRouter model:", m, "\n")
    p <- tidyprompt::llm_provider_openrouter(
        parameters = list(model = m, stream = FALSE),
        verbose = FALSE,
        url = "https://openrouter.ai/api/v1/chat/completions",
        api_key = api_key
    )
    ok <- tryCatch({
        res <- tidyprompt::send_prompt("Reply with OK", llm_provider = p, verbose = FALSE)
        is.character(res) && nzchar(res)
    }, error = function(e) {
        cat("  model probe failed:", conditionMessage(e), "\n")
        FALSE
    })
    if (isTRUE(ok)) {
        chosen_model <- m
        provider <- p
        break
    }
}
if (is.null(chosen_model)) stop("No OpenRouter model responded")
cat("CHOSEN_MODEL:", chosen_model, "\n")

run_turn <- function(chat, id, category, prompt, reset_before = FALSE, save_plot = TRUE) {
    if (reset_before) {
        chat$clear_history()
        chat$set_data(NULL)
    }
    t0 <- proc.time()[["elapsed"]]
    out_txt <- character()
    err_msg <- NA_character_
    ok <- FALSE
    plot_file <- NA_character_
    p_obj <- NULL
    con <- textConnection("out_txt", "w", local = TRUE)
    sink(con)
    on.exit({
        if (sink.number() > 0) sink()
        close(con)
    }, add = TRUE)
    res <- tryCatch({
        p_obj <- chat$ask(prompt, verbose = FALSE)
        ok <- TRUE
        NULL
    }, error = function(e) {
        err_msg <<- conditionMessage(e)
        NULL
    })
    if (sink.number() > 0) sink()
    close(con)
    on.exit(NULL)
    elapsed <- proc.time()[["elapsed"]] - t0

    if (isTRUE(ok) && save_plot && !is.null(p_obj)) {
        pf <- file.path(outdir, "plots", paste0(id, ".png"))
        tryCatch({
            ggsave(pf, p_obj, width = 8, height = 6, dpi = 120)
            plot_file <- pf
        }, error = function(e) {
            err_msg <<- paste0("PLOT_SAVE_ERR: ", conditionMessage(e))
        })
    }

    hist_vec <- chat$get_history()
    last_hist <- if (!is.null(hist_vec) && length(hist_vec) > 0) tail(hist_vec, 1) else NA_character_

    rec <- list(
        id = id,
        category = category,
        model = chosen_model,
        prompt = prompt,
        reset_before = reset_before,
        ok = ok,
        elapsed_s = round(elapsed, 2),
        error = err_msg,
        console = paste(out_txt, collapse = "\n"),
        last_history_entry = last_hist,
        plot_class = if (!is.null(p_obj)) paste(class(p_obj), collapse = ",") else NA_character_,
        plot_file = plot_file
    )
    cat(sprintf("[%s] ok=%s t=%.2fs err=%s\n", id, ok, elapsed, if (is.na(err_msg)) "" else substr(err_msg, 1, 140)))
    cat("  stdout:", gsub("\n", " | ", substr(rec$console, 1, 240)), "\n")
    rec
}

chat <- SCPlotterChat$new(provider = provider, verbose = FALSE)
results <- list()

# 1. R1.2 EXACT REVIEWER PROMPT (cold session, no hints)
results[[length(results) + 1]] <- run_turn(
    chat, "r1_2_exact_cold", "R1.2_compound_prompt",
    "Generate a cell-cell communication plot for the cellphonedb_res data but focus only on CD4+, dendritic, and cytotoxic T cells.",
    reset_before = TRUE
)

# 2. R1.2 EXPLICIT-LABEL VERSION (cold session, exact cellphonedb_res labels)
results[[length(results) + 1]] <- run_turn(
    chat, "r1_2_explicit_labels", "R1.2_compound_explicit",
    paste0(
        "Generate a cell-cell communication dot plot for the cellphonedb_res data, ",
        "keeping only rows where both source and target are in ",
        "c('CD4+/CD25 T Reg', 'CD4+/CD45RA+/CD25- Naive T', 'CD4+/CD45RO+ Memory', ",
        "'Dendritic', 'CD8+ Cytotoxic T', 'CD8+/CD45RA+ Naive Cytotoxic')."
    ),
    reset_before = TRUE
)

# 3. R1.2 TWO-TURN SEQUENTIAL FOLLOW-UP (matching Figure 4 pattern + refine)
results[[length(results) + 1]] <- run_turn(
    chat, "r1_2_seq_1_dot", "R2.2_multiturn_chain",
    "Generate a cell-cell communication plot for the cellphonedb_res data.",
    reset_before = TRUE
)
results[[length(results) + 1]] <- run_turn(
    chat, "r1_2_seq_2_network", "R2.2_multiturn_chain",
    "Try a different plot type, specifically a network plot."
)
results[[length(results) + 1]] <- run_turn(
    chat, "r1_2_seq_3_palette", "R2.2_multiturn_chain",
    "Use the Tableau palette and add a title 'Cell-Cell Communication'."
)
results[[length(results) + 1]] <- run_turn(
    chat, "r1_2_seq_4_interaction_box", "R2.2_multiturn_chain",
    "Visualize the distribution of the cell-cell interaction score using box plots."
)

# 4. R2.2 GRADED TASK COMPLEXITY (simple -> moderate -> complex)
results[[length(results) + 1]] <- run_turn(
    chat, "cx_simple_umap", "R2.2_simple",
    "Plot a UMAP of pancreas_sub colored by CellType.",
    reset_before = TRUE
)
results[[length(results) + 1]] <- run_turn(
    chat, "cx_moderate_violin", "R2.2_moderate",
    "Show violin plots of genes Ins1 and Gcg across CellType in pancreas_sub with box plots overlaid.",
    reset_before = TRUE
)
results[[length(results) + 1]] <- run_turn(
    chat, "cx_moderate_cellstat", "R2.2_moderate",
    "Plot the cell proportion bar plot of Phase across CellType in pancreas_sub.",
    reset_before = TRUE
)
results[[length(results) + 1]] <- run_turn(
    chat, "cx_complex_crossmodal_chain", "R2.2_complex_multitool",
    "First plot a UMAP of ifnb_sub colored by seurat_annotations split by stim, and then plot the cell composition bar plot of seurat_annotations by stim in one combined figure.",
    reset_before = TRUE
)
results[[length(results) + 1]] <- run_turn(
    chat, "cx_complex_clustree", "R2.2_complex",
    "Show a clustree plot for ifnb_sub using prefix 'RNA_snn_res.'.",
    reset_before = TRUE
)
results[[length(results) + 1]] <- run_turn(
    chat, "cx_meta_listtools", "R2.2_meta",
    "What visualization tools are available?",
    reset_before = TRUE,
    save_plot = FALSE
)

summary_path <- file.path(outdir, "chat_eval_results.json")
writeLines(jsonlite::toJSON(list(
    timestamp_utc = format(as.POSIXct(Sys.time(), tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ"),
    scplotter_version = as.character(packageVersion("scplotter")),
    tidyprompt_version = as.character(packageVersion("tidyprompt")),
    model = chosen_model,
    n_total = length(results),
    n_ok = sum(vapply(results, function(x) isTRUE(x$ok), logical(1))),
    results = results
), auto_unbox = TRUE, pretty = TRUE), summary_path)

cat("\nWROTE:", summary_path, "\n")
cat("SUMMARY:", sum(vapply(results, function(x) isTRUE(x$ok), logical(1))), "/", length(results), "ok\n")
