options(
  warn = 1,
  timeout = 3600,
  Ncpus = max(1L, parallel::detectCores())
)

# Transient CRAN CDN 5xx responses were observed during the first build; retry
# each network install instead of aborting on the first failure.
retry <- function(what, fun, tries = 5L, wait = 20L) {
  for (i in seq_len(tries)) {
    ok <- tryCatch(
      {
        fun()
        TRUE
      },
      error = function(e) {
        message(sprintf("attempt %d/%d failed for %s: %s", i, tries, what, conditionMessage(e)))
        FALSE
      }
    )
    if (ok) {
      return(invisible(TRUE))
    }
    if (i < tries) {
      Sys.sleep(wait)
    }
  }
  stop(sprintf("failed after %d attempts: %s", tries, what), call. = FALSE)
}

retry("CRAN base tools", function() {
  install.packages(c("remotes", "BiocManager"), repos = "https://cran.rstudio.com")
})
# cloud.r-project.org currently answers 301 -> 503 for CRAN source tarballs
# from this network; use the RStudio/Posit mirror instead.
repos <- BiocManager::repositories()
repos["CRAN"] <- "https://cran.rstudio.com"
options(repos = repos)

# Pinned like CI: newer BH breaks BiocParallel; evmix is archived on CRAN
retry("BH 1.90.0-1", function() {
  remotes::install_url(
    "https://cran.r-project.org/src/contrib/Archive/BH/BH_1.90.0-1.tar.gz",
    upgrade = "never"
  )
})
# Prefer codeload tarballs over remotes::install_github: unauthenticated GitHub
# API rate limit (60/h per IP) is exhausted by the seven GitHub installs.
retry("evmix", function() {
  remotes::install_url(
    "https://github.com/cran/evmix/archive/881298df047b65719f2c8d60499ea736a63ef255.tar.gz",
    upgrade = "never"
  )
})

# DESCRIPTION Remotes in dependency order (GiottoUtils -> GiottoClass,
# immApex -> scRepertoire)
github_tarballs <- c(
  plotthis = "https://github.com/pwwang/plotthis/archive/HEAD.tar.gz",
  GiottoUtils = "https://github.com/giotto-suite/GiottoUtils/archive/HEAD.tar.gz",
  GiottoClass = "https://github.com/giotto-suite/GiottoClass/archive/HEAD.tar.gz",
  GiottoData = "https://github.com/giotto-suite/GiottoData/archive/HEAD.tar.gz",
  tidyprompt = "https://github.com/KennispuntTwente/tidyprompt/archive/HEAD.tar.gz",
  immApex = "https://github.com/BorchLab/immApex/archive/refs/tags/1.4.0.tar.gz",
  scRepertoire = "https://github.com/BorchLab/scRepertoire/archive/refs/tags/v2.7.3.tar.gz"
)
for (pkg in names(github_tarballs)) {
  retry(pkg, function() remotes::install_url(github_tarballs[[pkg]], upgrade = "never"))
}

# Everything left: scplotter Imports plus all Suggests (CRAN + Bioconductor)
retry("scplotter dependencies", function() {
  remotes::install_deps("/src", dependencies = TRUE, upgrade = "never")
})

# A transient download error inside install_deps can leave packages missing
# without an error; repeat until every DESCRIPTION dependency loads.
for (i in 1:4) {
  d <- read.dcf("/src/DESCRIPTION")
  dep_fields <- intersect(c("Depends", "Imports", "Suggests"), colnames(d))
  deps <- trimws(sub("\\s*\\(.*", "", unlist(strsplit(paste(d[1, dep_fields], collapse = ","), ","))))
  deps <- setdiff(deps, c("R", ""))
  missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
  if (!length(missing)) {
    break
  }
  message("still missing (attempt ", i, "): ", paste(missing, collapse = ", "))
  Sys.sleep(30)
  try(remotes::install_deps("/src", dependencies = TRUE, upgrade = "never"), silent = TRUE)
}
if (length(missing)) {
  stop("missing dependencies: ", paste(missing, collapse = ", "), call. = FALSE)
}
