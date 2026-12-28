#' @importFrom methods slot slotNames
NULL

#' @keywords internal
#' @importFrom utils getFromNamespace
check_columns <- getFromNamespace("check_columns", "plotthis")

#' @keywords internal
#' @importFrom utils getFromNamespace
# Alias of plotthis's function; its tidygraph:: usage trips "checking
# dependencies in R code", hence tidygraph in Suggests
combine_plots <- getFromNamespace("combine_plots", "plotthis")

#' Check that an optional package is installed
#'
#' @param pkg Package name.
#' @param context Optional description of why the package is needed.
#' @param bioc Logical; if `TRUE`, recommend `BiocManager::install()`.
#' @param extra Optional install command string overriding the default hint.
#' @return `TRUE` invisibly if the package is available; otherwise stops with
#'   an actionable installation message.
#' @keywords internal
require_pkg <- function(pkg, context = NULL, bioc = FALSE, extra = NULL) {
    if (requireNamespace(pkg, quietly = TRUE)) {
        return(invisible(TRUE))
    }
    install_cmd <- if (!is.null(extra)) {
        extra
    } else if (isTRUE(bioc)) {
        sprintf('BiocManager::install("%s")', pkg)
    } else {
        sprintf('install.packages("%s")', pkg)
    }
    msg <- sprintf("Package '%s' is required", pkg)
    if (!is.null(context) && nzchar(context)) {
        msg <- paste0(msg, " ", context)
    }
    stop(
        sprintf("%s, but it is not installed. Install it with:\n  %s", msg, install_cmd),
        call. = FALSE
    )
}

#' Try to read a H5Group as a data.frame
#' @keywords internal
#' @param x H5Group object
#' @return A data.frame if successful
h5group_to_dataframe <- function(x) {
    if (!inherits(x, "H5Group")) {
        stop("Input must be an H5Group object.")
    }

    keys <- names(x)
    metadf <- stats::setNames(
        lapply(keys, function(k) {
            # correct categorical data
            if (inherits(x[[k]], "H5Group") && setequal(names(x[[k]]), c("categories", "codes"))) {
                # Make it more robust?
                # https://github.com/mojaveazure/seurat-disk/blob/877d4e18ab38c686f5db54f8cd290274ccdbe295/R/Convert.R#L308
                codes <- x[[k]][['codes']]$read()
                categories <- x[[k]][['categories']]$read()
                factor(categories[codes + 1], levels = categories)
            } else if (inherits(x[[k]], "H5Group")) {
                stop("Complex data structure detected in metadata (obs) column:", k)
            } else {
                x[[k]]$read()
            }
        }),
        keys
    )

    as.data.frame(metadf)
}

#' Try to read a H5Group as a matrix
#' @keywords internal
#' @param x H5Group object
#' @return A sparseMatrix if successful
h5group_to_matrix <- function(x) {
    if (!inherits(x, "H5Group")) {
        stop("Input must be an H5Group object.")
    }

    if (!'data' %in% names(x) || !'indices' %in% names(x) || !'indptr' %in% names(x)) {
        stop("H5Group does not contain the required structure (data, indices, indptr) for a matrix.")
    }
    if ('shape' %in% names(x)) {
        shape <- x[['shape']]$read()
    } else {
        require_pkg("hdf5r", context = "to read H5AD matrix attributes")
        if ('shape' %in% hdf5r::h5attr_names(x)) {
            shape <- hdf5r::h5attr(x, 'shape')
        } else {
            stop("H5Group does not contain the 'shape' information.")
        }
    }

    if (length(shape) != 2) {
        stop("Shape must be a vector of length 2 for a matrix.")
    }

    data <- x[['data']]$read()
    indices <- x[['indices']]$read()
    indptr <- x[['indptr']]$read()

    # Construct sparse matrix (dgCMatrix is default)
    require_pkg("Matrix", context = "to read sparse matrices from H5AD files")
    Matrix::sparseMatrix(
        i = indices + 1,  # Convert to 1-based indexing
        p = indptr,  # Convert to 1-based indexing
        x = data,
        dims = rev(shape)
    )
}

#' Subset function with automatic layer repair for Seurat v5 objects
#'
#' This function handles corrupted layers in Seurat v5 assays that can cause
#' "incorrect number of dimensions" errors during subsetting.
#'
#' Strategy:
#' 1. Evaluate subset normally
#' 2. Check for corrupted layers proactively
#' 3. Repair any corrupted layers before subsetting
#' 4. Perform the subset operation
#' 5. If subset still fails, re-throw the error
#'
#' Example: subset_seurat(obj, EFS %in% c("EFS_L", "EFS_S"), nCount_RNA > 1000)
#' @param object Seurat object to subset
#' @param ... Arguments passed to `subset()`
#' @return Subsetted Seurat object with repaired layers if needed
#' @keywords internal
subset_seurat <- function(object, ...) {
  # Try subsetting first
  result <- tryCatch({
    subset(object, ...)
  }, error = function(e) {
    if (grepl("incorrect number of dimensions", e$message)) {
      warning("Subsetting failed due to corrupted layers. Attempting to repair...", call. = FALSE)

      # Scan and repair assays with multiple layers
      for (assay_name in names(object@assays)) {
        assay <- object@assays[[assay_name]]

        # Check if it's a v5 assay with layers
        if (inherits(assay, "Assay5") && length(assay@layers) > 1) {
          cat(sprintf("Scanning assay '%s' with %d layers...\n", assay_name, length(assay@layers)))

          # Identify intact and corrupted layers
          intact_layers <- list()
          corrupted_layers <- character()

          for (layer_name in names(assay@layers)) {
            layer <- assay@layers[[layer_name]]
            if (is.matrix(layer) || inherits(layer, "dgCMatrix")) {
              intact_layers[[layer_name]] <- layer
            } else {
              corrupted_layers <- c(corrupted_layers, layer_name)
            }
          }

          # If all layers are corrupted, remove the assay
          if (length(intact_layers) == 0) {
            warning(sprintf("All layers in assay '%s' are corrupted. Removing assay.", assay_name), call. = FALSE)
            object@assays[[assay_name]] <- NULL
          } else {
            # Restore corrupted layers based on intact ones
            if (length(corrupted_layers) > 0) {
              # Get dimensions from first intact layer
              template_layer <- intact_layers[[1]]
              n_features <- nrow(template_layer)
              n_cells <- ncol(template_layer)

              for (layer_name in corrupted_layers) {
                corrupted_data <- assay@layers[[layer_name]]

                # Check if it's a 1D vector with correct number of features
                if (is.vector(corrupted_data) && length(corrupted_data) == n_features) {
                  # Restore as single-column sparse matrix
                  warning(sprintf("Restoring corrupted layer '%s' in assay '%s' (1D vector -> sparse matrix)",
                                layer_name, assay_name), call. = FALSE)
                  require_pkg("Matrix", context = "to repair corrupted Seurat v5 layers")
                  object@assays[[assay_name]]@layers[[layer_name]] <-
                    Matrix::Matrix(corrupted_data, nrow = n_features, ncol = 1, sparse = TRUE)
                } else {
                  # Cannot restore, remove it
                  warning(sprintf("Cannot restore layer '%s' in assay '%s' (incompatible dimensions). Removing.",
                                layer_name, assay_name), call. = FALSE)
                  object@assays[[assay_name]]@layers[[layer_name]] <- NULL
                }
              }
            }
          }
        }
      }

      # Try subsetting again after repairs
      subset(object, ...)
    } else {
      # Re-throw other errors
      stop(e)
    }
  })

  return(result)
}

#' Call a function with a list of arguments
#'
#' Different from `do.call`, this is a faster version, especially when there are
#' big objects in the list.
#'
#' @inheritParams base::do.call
#' @return The result of the function call
#' @keywords internal
do_call <- utils::getFromNamespace("do_call", "plotthis")

#' Set default dimension reduction for Seurat object
#'
#' @details
#' `DefaultDimReduc<-` was just introduced in Seurat v5.4.0
#' See: https://github.com/satijalab/seurat-object/pull/268
#' and https://github.com/satijalab/seurat-object/releases/tag/v5.4.0
#' This function is a fallback for older Seurat versions that do not have this setter function.
#' It will simply save the default dimension reduction name in the Seurat object's misc slot under `DefaultDimReduc`.
#' When the setter function is available, it will use that instead.
#'
#' @param object Seurat object to modify
#' @param value Name of the default dimension reduction to set
#' @return Modified Seurat object with updated default dimension reduction
#' @keywords internal
`default_dimreduc<-` <- function(object, value) {
    if (exists("DefaultDimReduc<-", where = asNamespace("SeuratObject"), mode = "function")) {
        # Use the official setter if available
        fn <- get("DefaultDimReduc<-", envir = asNamespace("SeuratObject"))
        object <- fn(object = object, value = value)
    } else {
        # Fallback: store in misc slot
        object@misc$DefaultDimReduc <- value
    }
    return(object)
}

#' Get default dimension reduction for Seurat object
#'
#' @details
#' `DefaultDimReduc` was just introduced in Seurat v5.4.0.
#' This function will first check if we have `DefaultDimReduc` value in the misc slot (set by our fallback setter),
#' and if not, it will try to call the official `DefaultDimReduc` getter function. If that also fails, it will return NULL.
#'
#' @param object Seurat object to query
#' @return Name of the default dimension reduction, or NULL if not set
#' @keywords internal
`default_dimreduc` <- function(object) {
    # If we have SeuratObject >= 5.4.0, we can use the official getter
    if (exists("DefaultDimReduc<-", where = asNamespace("SeuratObject"), mode = "function")) {
        fn <- get("DefaultDimReduc", envir = asNamespace("SeuratObject"))
        return(fn(object))
    }
    # Fallback: check misc slot
    if (!is.null(object@misc$DefaultDimReduc)) {
        return(object@misc$DefaultDimReduc)
    }
    # Try to call official getter, may return NULL if not set
    return(SeuratObject::DefaultDimReduc(object))
}
