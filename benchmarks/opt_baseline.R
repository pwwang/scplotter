#!/usr/bin/env Rscript
# Performance baseline probe for scplotter (task t_1af1406c, R translation of
# benchmarks/opt_baseline.py in the Python packages of the immunopipe tree).
#
# Read-only measurement harness: it installs the package into a temporary
# library and measures, but never modifies package sources.
#
# Measurements
# ------------
# 1. cold_load: wall time of a fresh `Rscript --vanilla` process that runs
#    `loadNamespace(pkg)`, interleaved with a no-op process (interpreter
#    startup), median of --runs (default 5). `delta` = load - startup is the
#    package-load cost proper.
# 2. pure_call (when PROBE_KIND == "pure_call"): first call of a representative
#    pure exported callable vs the median of --repeats (default 9) subsequent
#    calls on the same input, in one process. first_over_repeat measures the
#    headroom a per-session memo of a pure function could recover.
#    PROBE_KIND == "import_only" means no stable exported pure callable was
#    identified for this package; only cold_load is recorded.
#
# Reproduce (from the repo root):
#   /home/pwwang/miniconda3/bin/Rscript --vanilla benchmarks/opt_baseline.R --json -
#   /home/pwwang/miniconda3/bin/Rscript --vanilla benchmarks/opt_baseline.R --json benchmarks/baseline.json

PKG <- "scplotter"
PROBE_KIND <- "import_only"
PROBE_DESC <- "no stable exported pure callable identified (exports are plot functions over Seurat objects)"
PROBE_EXPR <- NULL

args <- commandArgs(trailingOnly = TRUE)
opt <- list(json = "-", runs = 5L, repeats = 9L)
i <- 1L
while (i <= length(args)) {
  a <- args[[i]]
  if (a == "--json") { opt$json <- args[[i + 1L]]; i <- i + 2L }
  else if (a == "--runs") { opt$runs <- as.integer(args[[i + 1L]]); i <- i + 2L }
  else if (a == "--repeats") { opt$repeats <- as.integer(args[[i + 1L]]); i <- i + 2L }
  else stop("unknown argument: ", a)
}

repo <- normalizePath(getwd())
stopifnot(file.exists(file.path(repo, "DESCRIPTION")))
rscript <- file.path(R.home("bin"), "Rscript")
rbin <- file.path(R.home("bin"), "R")

tmp_lib <- tempfile("opt_lib_")
dir.create(tmp_lib)
inst_log <- tempfile("opt_install_", fileext = ".log")
rc <- system2(rbin, c("CMD", "INSTALL", "--no-docs", "--no-html", "--no-multiarch",
                      "-l", tmp_lib, repo),
              stdout = inst_log, stderr = inst_log)
if (rc != 0L) {
  stop("R CMD INSTALL failed (rc=", rc, "):\n", paste(tail(readLines(inst_log), 30), collapse = "\n"))
}

one_proc <- function(code) {
  t0 <- proc.time()[["elapsed"]]
  system2(rscript, c("--vanilla", "-e", shQuote(code)), stdout = FALSE, stderr = FALSE)
  proc.time()[["elapsed"]] - t0
}

load_code <- sprintf(".libPaths(c(%s, .libPaths())); invisible(loadNamespace(%s))",
                     shQuote(tmp_lib), shQuote(PKG))
startup <- numeric(opt$runs)
loads <- numeric(opt$runs)
for (r in seq_len(opt$runs)) {
  startup[r] <- one_proc("invisible(NULL)")
  loads[r] <- one_proc(load_code)
}

result <- list(
  schema_version = 1L,
  package = PKG,
  task = "t_1af1406c",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  git = list(base_ref = "origin/master", working_branch = "opt/aggressive-optimization"),
  environment = list(
    r_version = R.version.string,
    platform = R.version$platform,
    cpu_count = parallel::detectCores(),
    rscript = rscript
  ),
  cold_load = list(
    command = sprintf("Rscript --vanilla -e '.libPaths(c(<templib>, .libPaths())); invisible(loadNamespace(\"%s\"))'", PKG),
    runs = opt$runs,
    startup_seconds = list(median = median(startup), min = min(startup), max = max(startup), runs = startup),
    load_seconds = list(median = median(loads), min = min(loads), max = max(loads), runs = loads),
    delta_seconds = median(loads) - median(startup)
  )
)

if (identical(PROBE_KIND, "pure_call")) {
  probe_code <- sprintf(paste0(
    ".libPaths(c(%s, .libPaths())); suppressPackageStartupMessages(library(%s)); ",
    "f <- function() %s; ",
    "t0 <- proc.time()[['elapsed']]; invisible(f()); first <- proc.time()[['elapsed']] - t0; ",
    "ts <- numeric(%d); for (k in seq_len(%d)) { t0 <- proc.time()[['elapsed']]; invisible(f()); ts[k] <- proc.time()[['elapsed']] - t0 }; ",
    "cat(sprintf('FIRST %%0.6f\\n', first)); cat(sprintf('REPEATS %%s\\n', paste(sprintf('%%0.6f', ts), collapse = ',')))"),
    shQuote(tmp_lib), PKG, PROBE_EXPR, opt$repeats, opt$repeats)
  out <- system2(rscript, c("--vanilla", "-e", shQuote(probe_code)), stdout = TRUE, stderr = FALSE)
  first <- as.numeric(sub("^FIRST ", "", grep("^FIRST ", out, value = TRUE)[1]))
  reps <- as.numeric(strsplit(sub("^REPEATS ", "", grep("^REPEATS ", out, value = TRUE)[1]), ",")[[1]])
  result$pure_call <- list(
    description = PROBE_DESC,
    expr = PROBE_EXPR,
    first_seconds = first,
    repeat_median_seconds = median(reps),
    repeat_min_seconds = min(reps),
    repeat_max_seconds = max(reps),
    repeats = reps,
    first_over_repeat = if (median(reps) > 0) first / median(reps) else NA_real_
  )
} else {
  result$pure_call <- list(
    description = PROBE_DESC,
    probe_kind = "import_only",
    note = "no stable exported pure callable identified for this package; only cold_load is recorded"
  )
}

fmt <- NULL
if (requireNamespace("jsonlite", quietly = TRUE)) {
  fmt <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA, pretty = TRUE)
}
if (is.null(fmt)) {
  # minimal JSON fallback (numbers/strings/unnamed arrays only)
  enc <- function(v) {
    if (is.list(v)) {
      nm <- names(v)
      items <- vapply(seq_along(v), function(k) enc(v[[k]]), "")
      if (!is.null(nm) && all(nzchar(nm))) {
        paste0("{", paste(sprintf("\"%s\": %s", nm, items), collapse = ", "), "}")
      } else paste0("[", paste(items, collapse = ", "), "]")
    } else if (length(v) > 1L) paste0("[", paste(vapply(v, enc, ""), collapse = ", "), "]")
    else if (is.logical(v)) tolower(as.character(v))
    else if (is.numeric(v)) if (is.na(v)) "null" else format(v, digits = 15, scientific = FALSE)
    else paste0("\"", gsub("\\", "\\\\", gsub("\"", "\\\"", as.character(v), fixed = TRUE), fixed = TRUE), "\"")
  }
  fmt <- function(x) enc(x)
}
json <- fmt(result)
cat(json, "\n", sep = "")
if (opt$json != "-") {
  writeLines(json, opt$json)
}
