
#' Utility functions for clone selectors
#'
#' @rdname clone_selector_utils
#' @inheritParams CloneSelectors
#' @description These utility functions are used internally by the clone selectors to handle
#' different environments and return the results in the desired format.
#' @importFrom rlang caller_env env_has env_get sym
#' @importFrom dplyr filter left_join mutate summarise arrange
#' @importFrom tidyr pivot_wider
#' @importFrom rlang parse_expr
#' @importFrom dplyr across
#' @param envtype The type of environment to use. It can be "tidy" for dplyr verbs, "scplotter" for scplotter functions, or "unknown" if the context cannot be determined.
#' @param out The output data frame to be processed.
#' @param x The name to be backtick-quoted
#' @keywords internal
.get_envtype <- function() {
    # Returns:
    # - "tidy" if the function is called in a tidyverse context (e.g. dplyr verbs)
    # - "scplotter" if the function is called in a scplotter function context
    # - "unknown" if the context cannot be determined
    env <- caller_env(n = 2)
    if (env_has(env, ".data") && env_has(env, ".__tidyeval_data_mask__.")) {
        "tidy"
    } else if (env_has(env, "data") && is.data.frame(env$data)) {
        "scplotter"
    } else {
        "unknown"
    }
}

#' @rdname clone_selector_utils
#' @keywords internal
.get_data <- function(envtype) {
    # Get the data from the environment if not provided
    if (envtype == "tidy") {
        return(across(everything()))
    } else if (envtype == "scplotter") {
        env <- caller_env(n = 2)
        if (env_has(env, "data") && is.data.frame(env$data)) {
            return(env_get(env, "data"))
        }
    }
    stop("No data not found in caller environment. Please provide it to the 'data' argument.")
}

#' @rdname clone_selector_utils
#' @keywords internal
.return_what <- function(out, id, output) {
    if (identical(output, "id") || identical(output, "ids")) {
        if (!id %in% colnames(out)) {
            stop(paste0("The id column '", id, "' is not found in the data."))
        }
        ifelse(out$.indicator, as.character(out[[id]]), NA_character_)
    } else if (identical(output, "logical") || identical(output, "bool") || identical(output, "boolean") || identical(output, "indicator")) {
        # The logical output is total: rows without a match (e.g. excluded by
        # `within`) are reported as FALSE rather than NA (INV-3).
        !is.na(out$.indicator) & out$.indicator
    } else { # data, df, data.frame
        out %>%
            filter(!!sym(".indicator")) %>%
            select(-!!sym(".indicator"))
    }
}

#' @rdname clone_selector_utils
#' @keywords internal
.top_long <- function(n, group_by, data, order, id, within, output_within, output) {
    if (!is.null(within)) {
        data2 <- data %>% filter(!!parse_expr(within))
    } else {
        data2 <- data
    }
    # data from clonal_size_data()
    if ("count" %in% colnames(data2) && "fraction" %in% colnames(data2)) {
        data2 <- data2 %>%
            dplyr::group_by(!!!syms(unique(c(id, group_by))), .drop = FALSE) %>%
            summarise(.n = sum(!!sym("count")), .groups = "drop")
    } else {
        data2 <- data2 %>%
            dplyr::group_by(!!!syms(unique(c(id, group_by))), .drop = FALSE) %>%
            summarise(.n = n(), .groups = "drop")
    }

    order <- order %||% "-.n"
    data2 <- data2 %>% arrange(!!parse_expr(order))

    if (!is.null(group_by)) {
        data2 <- data2 %>% dplyr::group_by(!!!syms(group_by))
    }
    # to gain the ids
    out <- data2 %>% mutate(.indicator = row_number() <= n)
    # to attach indicator to the original data
    out <- data %>% left_join(out, by = unique(c(id, group_by)))
    if (isTRUE(output_within)) {
        output_within <- within
    }
    if (!is.null(output_within) && !isFALSE(output_within)) {
        out <- out %>% mutate(.indicator = !!sym(".indicator") & !!parse_expr(output_within))
    }
    .return_what(out, id, output)
}

#' @rdname clone_selector_utils
#' @keywords internal
.top_wide <- function(n, group_by, data, order, id, output_within, output) {
    # Track the original row positions so that row-aligned outputs ("id" and
    # "logical") can be restored to the input order after `order` rearranges
    # the rows for selection (INV-5).
    data$.orig_row <- seq_len(nrow(data))
    if (!is.null(group_by)) {
        data <- data %>% dplyr::group_by(!!!syms(group_by))
    }

    if (!is.null(order)) {
        data <- data %>% arrange(!!parse_expr(order))
    }

    out <- data %>% mutate(.indicator = row_number() <= n)
    if (!is.null(output_within) && !isFALSE(output_within)) {
        out <- out %>% mutate(.indicator = !!sym(".indicator") & !!parse_expr(output_within))
    }
    if (isTRUE(output %in% c("id", "ids", "logical", "bool", "boolean", "indicator"))) {
        out <- out %>% arrange(!!sym(".orig_row"))
    }
    out <- out %>% select(-".orig_row")
    .return_what(out, id, output)
}


#' @rdname clone_selector_utils
#' @keywords internal
.sel_long <- function(expr, group_by, data, id, top, order, within, output_within, output) {
    if (!is.null(within)) {
        data2 <- data %>% filter(!!parse_expr(within))
    } else {
        data2 <- data
    }
    # data from clonal_size_data()
    if ("count" %in% colnames(data2) && "fraction" %in% colnames(data2)) {
        data2 <- data2 %>%
            dplyr::group_by(!!!syms(unique(c(id, group_by))), .drop = FALSE) %>%
            summarise(.n = sum(!!sym("count")), .groups = "drop")
    } else {
        data2 <- data2 %>%
            dplyr::group_by(!!!syms(unique(c(id, group_by))), .drop = FALSE) %>%
            summarise(.n = n(), .groups = "drop")
    }
    if (!is.null(group_by)) {
        data2 <- tidyr::pivot_wider(
            data2,
            # id_cols = unique(c(id, group_by[-1])),
            names_from = !!sym(group_by[1]),
            values_from = !!sym(".n"),
            values_fill = 0
        )
        if (length(group_by) > 1) {
            data2 <- dplyr::group_by(data2, !!!syms(group_by[-1]))
        }
    }

    out <- data2 %>% mutate(.indicator = !!parse_expr(expr))
    if (!is.null(top)) {
        if (is.null(order)) {
            out <- out %>% mutate(
                .indicator.index = ifelse(!!sym(".indicator"), cumsum(!!sym(".indicator")), Inf),
                .indicator = !!sym(".indicator") & !!sym(".indicator.index") <= top
            ) %>% select(-".indicator.index")
        } else {
            out2 <- out %>% arrange(!!parse_expr(order)) %>% mutate(
                .indicator.index = ifelse(!!sym(".indicator"), cumsum(!!sym(".indicator")), Inf),
                .indicator = !!sym(".indicator") & !!sym(".indicator.index") <= top
            )
            out <- out %>%
                left_join(
                    select(out2, !!!syms(unique(c(id, group_by[-1], ".indicator")))),
                    by = unique(c(id, group_by[-1])),
                    suffix = c(".x", "")
                ) %>%
                select(-".indicator.x")
        }
    }
    out <- data %>% left_join(out, by = unique(c(id, group_by[-1])))
    if (isTRUE(output_within)) {
        output_within <- within
    }
    if (!is.null(output_within) && !isFALSE(output_within)) {
        out <- out %>% mutate(.indicator = !!sym(".indicator") & !!parse_expr(output_within))
    }
    .return_what(out, id, output)
}

#' @rdname clone_selector_utils
#' @keywords internal
.sel_wide <- function(expr, group_by, data, id, top, order, output_within, output) {
    if (!is.null(group_by)) {
        data <- data %>% dplyr::group_by(!!!syms(group_by))
    }

    out <- data %>% mutate(.indicator = !!parse_expr(expr))
    if (!is.null(top)) {
        if (is.null(order)) {
            out <- out %>% mutate(
                .indicator.index = ifelse(!!sym(".indicator"), cumsum(!!sym(".indicator")), Inf),
                .indicator = !!sym(".indicator") & !!sym(".indicator.index") <= top
            ) %>% select(-".indicator.index")
        } else {
            out2 <- out %>% arrange(!!parse_expr(order)) %>% mutate(
                .indicator.index = ifelse(!!sym(".indicator"), cumsum(!!sym(".indicator")), Inf),
                .indicator = !!sym(".indicator") & !!sym(".indicator.index") <= top
            )
            out <- out %>%
                left_join(out2[, unique(c(id, group_by, ".indicator"))], by = unique(c(id, group_by)), suffix = c(".x", "")) %>%
                select(-".indicator.x")
        }
    }
    if (!is.null(output_within) && !isFALSE(output_within)) {
        out <- out %>% mutate(.indicator = !!sym(".indicator") & !!parse_expr(output_within))
    }
    .return_what(out, id, output)
}

#' @rdname clone_selector_utils
#' @keywords internal
.bquote <- function(x) {
    if (is.character(x)) {
        if (!suppressWarnings(is.na(as.numeric(x)))) {
            return(x) # if x is a number, return it as is
        }
        if (grepl("`", x)) {
            return(x) # already quoted
        } else {
            return(paste0("`", x, "`")) # backtick-quote the name
        }
    } else {
        return(x)
    }
}

#' @rdname clone_selector_utils
#' @keywords internal
.to_chr <- function(val, expr, allow_bool = FALSE) {
    ok <- tryCatch(
        is.character(val) || is.null(val) || (allow_bool && (isTRUE(val) || isFALSE(val))),
        error = function(e) FALSE
    )
    if (!ok) expr_name(expr) else val
}

#' @rdname clone_selector_utils
#' @keywords internal
.selector_setup <- function(
    orig_data, data, in_form, output, group_by, id, within, output_within,
    envtype, pframe, check_group_by = FALSE, factor_group = FALSE
) {
    if (!is.null(orig_data)) {
        stopifnot("`in_form` must be provided when `data` is provided explictly." = !is.null(in_form))
        in_form <- match.arg(in_form, c("wide", "long"))
        stopifnot("`output` must be provided when `data` is provided explictly." = !is.null(output))
    } else {
        in_form <- in_form %||% ifelse(envtype == "tidy", "long", "wide")
        output <- output %||% ifelse(envtype == "tidy", "id", "data")
    }
    if (envtype == "scplotter" && is.null(group_by)) {
        group_by <- unique(c(pframe$facet_by, pframe$split_by))
    }
    id <- id %||% ifelse(envtype == "tidy", "CTaa", "CloneID")
    if (check_group_by) {
        stopifnot("`group_by` must be provided when `in_form` is 'long'." = !is.null(group_by) || in_form == "wide")
    }
    stopifnot("`within` can only be used with `long` format data." = is.null(within) || in_form == "long")
    stopifnot("`output_within = TRUE` can only be used when `within` is specified." = !isTRUE(output_within) || !is.null(within))
    if (factor_group && in_form == "long" && length(group_by) == 1) {
        data[[group_by]] <- as.factor(data[[group_by]])
    }
    list(data = data, in_form = in_form, output = output, group_by = group_by, id = id)
}

#' Programmatic clone selection for TCR/BCR repertoire analysis
#'
#' @name CloneSelectors
#' @description
#' Clone selectors provide a programmatic, expression-based system for filtering
#' and selecting T cell and B cell clones from immune repertoire data. They are
#' the foundation of clone-level analysis in \pkg{scplotter}, enabling flexible
#' clone selection without manual specification of clone IDs.
#'
#' Clone selectors operate on data frames containing clone abundance information
#' (clone IDs paired with group-level counts or fractions). They evaluate
#' selection criteria — such as abundance thresholds, group comparisons, or
#' shared presence across conditions — and return either the selected clone IDs,
#' a logical indicator vector, or a filtered data frame. The system is
#' context-aware: it automatically detects whether it is being called from
#' within a \pkg{dplyr} pipeline, a \pkg{scplotter} function, or standalone
#' code, and adjusts its default behavior accordingly.
#'
#' The following selector functions are available:
#' \itemize{
#'   \item \code{top()} — select the \code{n} largest clones by abundance
#'   \item \code{sel()} — select clones matching a custom logical expression
#'   \item \code{uniq()} — select clones unique to a specified group
#'   \item \code{shared()} — select clones present in all specified groups
#'   \item \code{gt()}, \code{ge()}, \code{lt()}, \code{le()}, \code{eq()}, \code{ne()} — comparison-based selection
#'   \item \code{and()}, \code{or()} — combine multiple selector results
#' }
#'
#' @section Usage contexts:
#'
#' Clone selectors adapt their behavior based on the calling environment:
#' \itemize{
#'   \item \strong{In a dplyr pipeline} (e.g., \code{mutate(data, Top5 = top(5))}):
#'     Returns a character vector of clone IDs (the same length as the input data),
#'     with \code{NA} for non-selected rows. This is ideal for adding a selection
#'     column to a data frame. For functions requiring \code{group1}, \code{group2},
#'     etc., provide \code{group_by} to identify the grouping column — its values
#'     become the group names referenced in the selector. Additional grouping
#'     columns can be passed via \code{c(group1, group2, ...)} to perform selection
#'     within each combination of grouping values.
#'   \item \strong{In a scplotter function} (e.g., \code{ClonalStatPlot}):
#'     Returns a filtered data frame containing only the selected clones.
#'     Groupings default to \code{facet_by} and \code{split_by} from the parent
#'     frame. This is the mode used when clone selectors are passed as expression
#'     strings (e.g., \code{clones = "top(10)"}).
#'   \item \strong{Standalone}: All arguments should be provided explicitly
#'     (\code{group_by}, \code{output}, \code{data}) to control behavior and
#'     return type.
#' }
#'
#' @section Output formats:
#'
#' The \code{output} parameter controls what the selector returns:
#' \itemize{
#'   \item \code{"id"} / \code{"ids"}: A character vector of clone IDs for selected
#'     clones, with \code{NA} for non-selected rows. Same length as the input data.
#'     Default in dplyr pipeline context.
#'   \item \code{"logical"} / \code{"bool"} / \code{"boolean"} / \code{"indicator"}:
#'     A logical vector (\code{TRUE}/\code{FALSE}) indicating selection status.
#'     Same information as \code{"id"} but in Boolean form.
#'   \item \code{"data"} / \code{"df"} / \code{"data.frame"}: A subsetted data
#'     frame containing only the rows for selected clones. Default in scplotter
#'     function context.
#' }
#'
#' @section Compound expressions:
#'
#' Multiple selector results can be combined using \code{and()} and \code{or()}:
#' \itemize{
#'   \item \code{and(x, y, ...)}: Returns clones selected by ALL input selectors
#'     (intersection). All input vectors must have the same length and output type
#'     (all \code{"id"} or all \code{"logical"}).
#'   \item \code{or(x, y, ...)}: Returns clones selected by ANY input selector
#'     (union). All input vectors must have the same length and output type.
#' }
#' For example, \code{or(top(3), eq(group1, group2, group_by = "group"))} selects
#' clones that are either in the top 3 OR have equal abundance in group1 and group2.
#'
#' @param n The number of top clones to select or the threshold size.
#' @param expr The expression (in characters) to filter the clones
#' (e.g. "group1 > group2" to select clones where group1 is larger than group2).
#' @param group1 The first group to compare.
#' @param group2 The second group to compare.
#' @param ... More groups to compare.
#' @param include_zeros Whether to include clones with zero size in the comparison.
#' If TRUE, in a comparison (s1 > s2) for a clone to be selected, both s1 and s2 must be greater than 0.
#' If FALSE, only the first group must be greater than the second group.
#' @param group_by The column names in the meta data to group the cells.
#' By default, it is assumed `facet_by` and `split_by` to be in the parent frame if used in scplotter functions.
#' When used in dplyr verbs, it should be a character vector of the grouping columns, where the first column is used to
#' extract the values (count) for `group1`, `group2`, and `...` and the rest are used to keep the groupings.
#' @param top The number of top clones to select based on the expression.
#' If specified, it will select the top N clones that meet the criteria defined by `expr` and ordered by `order`.
#' If `order` is not specified, it will select the top N clones based on the order they appear in the data after filtering by `expr`.
#' @param order The order of the clones to select. It can be an expression to order the clones by a specific column. Only used in `top()`.
#' @param in_form The format of the input data. It can be "long" or "wide".
#' If "long", the data should be in a long format with a column for the clone IDs and a column for the size.
#' If "wide", the data should be in a wide format with columns for the clone IDs and the size for each group.
#' When used in dplyr verbs, it should be "long" by default.
#' If used in scplotter functions, it should be "wide" by default.#'
#' @param data The data frame containing clone information. Default is NULL. If NULL,
#' when used in scplotter functions, it will get data from parent.frame.
#' A typical `data` should have a column named `CloneID` and other columns for the groupings.
#' Supposingly it should be a grouped data frame with the grouping columns.
#' Under each grouping column, the value should be the size of the clone.
#' By default, the data is assumed to be in the parent frame.
#' When used in dplyr verbs, it should be the parent data frame passed to the dplyr verb.
#' @param id The column name that contains the clone ID. Default is "CTaa".
#' @param within An expression passed to subset the data before applying the selection criteria.
#' Only works for `long` format. It is useful when you want to select clones based on the criteria within a specific subset of the data.
#' Note that this subsetting is only applied to determine the selection of clones, not to the final output.
#' So if a cell belongs to a clone that is selected based on the subsetted data, it will be included in the final output, even
#' if it does not meet the `within` criteria. If you want the clones returned to also meet the `within` criteria,
#' you can set `output_within` to TRUE, which will return the clones that meet both the selection criteria and the `within` criteria.
#' @param output_within An expression passed to subset the data after applying the selection criteria.
#' Can work with both `long` and `wide` format.
#' It is useful when you want to return clones that meet both the selection criteria and this criteria.
#' If set to TRUE (only works when `within` is specified), the `within` criteria will be applied to filter the final output to include only the clones that meet both the selection criteria and the `within` criteria.
#' If FALSE or NULL (default), the `within` criteria will only be applied to determine the selection of clones, not to the final output.
#' @param output There are three options for the output: "id" (or "ids"), "logical" (or "bool", "boolean", "indicator"), and "data" (or "df", "data.frame").
#' * "id" (or "ids"): return a vector with the same length as the input data, with the selected clones' CTaa values (clone IDs) and NA for others. It is useful for adding a new column to the data frame.
#' * "logical" (or "bool", "boolean", "indicator"): return a logical vector indicating whether each clone is selected or not. Same as `id` but with TRUE for selected clones and FALSE for others.
#' * "data" (or "df", "data.frame"): return a subset of the data frame with only the selected clones. This is useful for filtering the data frame to only include the clones that meet the criteria. It is used internally in some other scplotter functions, such as `ClonalStatPlot`, to select clones. The groupings are also applied, and defaulting to `facet_by` and `split_by` in the parent frame.
#' By default, it is NULL, which will return "id" when used in dplyr verbs and "data" when used in scplotter functions.
#' @param x The first vector to compare in logical operations (and/or).
#' @param y The second vector to compare in logical operations (and/or).
#' @param ... Additional vectors to compare in logical operations (and/or).
#' @return A vector of CTaas or a data frame with the selected clones based on the criteria.
#' @importFrom rlang parse_expr syms sym caller_env env_has env_get enquo expr_name
#' @importFrom dplyr summarise filter reframe pull mutate select across everything row_number left_join
#' @note
#' \itemize{
#'   \item Clone selectors are designed to work with data produced by
#'     \code{\link[scRepertoire:combineTCR]{scRepertoire::combineTCR()}} or
#'     \code{\link[scRepertoire:combineBCR]{scRepertoire::combineBCR()}}, where each
#'     row represents a cell and clone IDs are stored in a column (default \code{"CTaa"}).
#'   \item The \code{within} and \code{output_within} arguments enable powerful
#'     subset-then-select patterns. Use \code{within} to restrict the selection
#'     pool (e.g., select top clones only among CD8+ T cells), and use
#'     \code{output_within} to additionally filter the returned results.
#'   \item When using selectors as expression strings in scplotter functions
#'     (e.g., \code{clones = "top(10, group_by = 'Sample')"}), the expression is
#'     parsed and evaluated in the function's data context — not in the global
#'     environment. Group names should be quoted within the string.
#'   \item Selector functions detect their calling context via
#'     \code{\link[rlang:caller_env]{rlang::caller_env()}}. When calling selectors
#'     from within nested wrapper functions, the context detection may fail; pass
#'     \code{data}, \code{in_form}, and \code{output} explicitly in such cases.
#' }
#' @seealso
#' \itemize{
#'   \item \code{\link{ClonalStatPlot}} for the primary consumer of clone selectors
#'     in expression-string form
#'   \item \code{\link{ClonalCompositionPlot}}, \code{\link{ClonalDiversityPlot}},
#'     \code{\link{ClonalGeneUsagePlot}} for other clonal analysis functions
#'   \item \code{\link[scRepertoire:combineTCR]{scRepertoire::combineTCR()}} and
#'     \code{\link[scRepertoire:combineBCR]{scRepertoire::combineBCR()}} for
#'     producing compatible input data
#' }
#' @rdname clone_selectors
#' @examples
#' set.seed(8525)
#' data <- data.frame(
#'     CTaa = c("AA1", "AA2", "AA3", "AA4", "AA5", "AA6", "AA7", "AA8", "AA9", "AA10"),
#'     group1 = c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9),
#'     group2 = c(7, 3, 8, 2, 1, 5, 9, 4, 6, 0),
#'     groups = c("A", "A", "A", "A", "B", "B", "B", "B", "B", "B")
#' )
#' data <- data[order(data$group1 + data$group2, decreasing = TRUE), ]
#' top(3)
#' top(3, group_by = "groups")
#' sel(group1 == 0 | group2 == 0)
#' uniq(group1, group2)
#' shared(group1, group2)
#' gt(group1, group2)
#' lt(group1, group2)
#' le(group1, group2)
#' lt(group1, group2, include_zeros = FALSE)
#' eq(group1, group2)
#' ne(group1, group2)
#'
#' # Use them in a dplyr pipeline
#' data <- tidyr::pivot_longer(data,
#'     cols = c("group1", "group2"),
#'     names_to = "group", values_to = "value"
#' )
#' data <- tidyr::uncount(data, !!rlang::sym("value"))
#' data$subset <- sample(c("S1", "S2"), nrow(data), replace = TRUE)
#' # Take a glimpse of the data
#' data[sample(1:nrow(data), 10), ]
#'
#' unique(dplyr::mutate(data, Top3 = top(3))$Top3)
#' # Note that AA9 also reported in S2, even though the comparison is only applied within S1
#' dplyr::distinct(
#'     dplyr::mutate(data, Top3 = top(3, within = subset == "S1")),
#'     CTaa, subset, Top3
#' )
#' # Note that AA9 is now excluded
#' dplyr::distinct(
#'     dplyr::mutate(data, Top3 = top(3, within = subset == "S1", output_within = TRUE)),
#'     CTaa, subset, Top3
#' )
#' # We can also exclude S1 clones even when the comparison is applied within S1
#' dplyr::distinct(
#'     dplyr::mutate(data, Top3 = top(3, within = subset == "S1", output_within = subset == "S2")),
#'     CTaa, subset, Top3
#' )
#' unique(dplyr::mutate(data, Top3 = top(3, group_by = "groups"))$Top3)
#' unique(dplyr::mutate(data, Unique = sel(group1 == 0 | group2 == 0, group_by = "group"))$Unique)
#' unique(dplyr::mutate(data, UniqueInG1 = uniq(group1, group2, group_by = "group"))$UniqueInG1)
#' unique(dplyr::mutate(data, Shared = shared(group1, group2, group_by = "group"))$Shared)
#' unique(dplyr::mutate(data, Greater = gt(group1, group2, group_by = "group"))$Greater)
#' unique(dplyr::mutate(data, Less = lt(group1, group2, group_by = "group"))$Less)
#' unique(dplyr::mutate(data, LessEqual = le(group1, group2, group_by = "group"))$LessEqual)
#' unique(dplyr::mutate(data, GreaterEqual = ge(group1, group2, group_by = "group"))$GreaterEqual)
#' unique(dplyr::mutate(data, Equal = eq(group1, group2, group_by = "group"))$Equal)
#' unique(dplyr::mutate(data, NotEqual = ne(group1, group2, group_by = "group"))$NotEqual)
#' # Compond expressions
#' unique(
#'     dplyr::mutate(data,
#'         Top3OrEqual = or(top(3), eq(group1, group2, group_by = "group"))
#'     )$Top3OrEqual
#' )
#'
#' unique(
#'     dplyr::mutate(data,
#'         SharedAndGreater = and(
#'             shared(group1, group2, group_by = "group"),
#'             gt(group1, group2, group_by = "group")
#'         )
#'     )$SharedAndGreater
#' )
#' dplyr::mutate(data,
#'     SharedAndGreater = and(
#'         shared(group1, group2, group_by = "group", output = "logical"),
#'         gt(group1, group2, group_by = "group", output = "logical")
#'     )
#' )$SharedAndGreater
NULL

#' @rdname clone_selectors
#' @export
top <- function(n, group_by = NULL, data = NULL, order = NULL, id = NULL, in_form = NULL, within = NULL, output_within = NULL, output = NULL) {
    group_by <- .to_chr(group_by, substitute(group_by))
    order <- .to_chr(order, substitute(order))
    id <- .to_chr(id, substitute(id))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame())
    in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    if (in_form == "long") {
        stopifnot("`id` must be provided when `in_form` is 'long'." = !is.null(id))
        .top_long(n, group_by, data, order, id, within, output_within, output)
    } else {
        .top_wide(n, group_by, data, order, id, output_within, output)
    }
}


#' @rdname clone_selectors
#' @export
sel <- function(
    expr,
    group_by = NULL,
    data = NULL,
    id = NULL,
    in_form = NULL,
    top = NULL,
    order = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    expr <- .to_chr(expr, substitute(expr))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame())
    in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    if (in_form == "long") {
        stopifnot("`id` must be provided when `in_form` is 'long'." = !is.null(id))
        .sel_long(expr, group_by, data, id, top, order, within, output_within, output)
    } else {
        .sel_wide(expr, group_by, data, id, top, order, output_within, output)
    }
}

#' @rdname clone_selectors
#' @export
uniq <- function(
    group1,
    group2,
    ...,
    group_by = NULL,
    data = NULL,
    id = NULL,
    in_form = NULL,
    top = NULL,
    order = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    group1 <- .to_chr(group1, substitute(group1))
    group2 <- .to_chr(group2, substitute(group2))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    other_groups <- as.character(substitute(list(...)))[-1]
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    expr <- paste0(.bquote(group1), " > 0 & ", .bquote(group2), " == 0")
    for (g in other_groups) {
        expr <- paste0(expr, " & ", .bquote(g), " == 0")
    }
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame(), check_group_by = TRUE, factor_group = TRUE)
    data <- ctx$data; in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    order <- order %||% paste0("desc(", paste(sapply(c(group1, group2, other_groups), .bquote), collapse = " + "), ")")
    sel(expr, group_by, data, id = id, in_form = in_form, top = top, order = order, within = within, output_within = output_within, output = output)
}

#' @rdname clone_selectors
#' @export
shared <- function(
    group1,
    group2,
    ...,
    group_by = NULL,
    data = NULL,
    id = NULL,
    in_form = NULL,
    top = NULL,
    order = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    group1 <- .to_chr(group1, substitute(group1))
    group2 <- .to_chr(group2, substitute(group2))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    other_groups <- as.character(substitute(list(...)))[-1]
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    expr <- paste0(.bquote(group1), " > 0 & ", .bquote(group2), " > 0")
    for (g in other_groups) {
        expr <- paste0(expr, " & ", .bquote(g), " > 0")
    }
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame(), check_group_by = TRUE, factor_group = TRUE)
    data <- ctx$data; in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    order <- order %||% paste0("desc(", paste(sapply(c(group1, group2, other_groups), .bquote), collapse = " + "), ")")
    sel(expr, group_by, data, id = id, in_form = in_form, top = top, order = order, within = within, output_within = output_within, output = output)
}

#' @rdname clone_selectors
#' @export
gt <- function(
    group1,
    group2,
    include_zeros = TRUE,
    group_by = NULL,
    data = NULL,
    id = NULL,
    in_form = NULL,
    top = NULL,
    order = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    group1 <- .to_chr(group1, substitute(group1))
    group2 <- .to_chr(group2, substitute(group2))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    expr <- paste0(.bquote(group1), " > ", .bquote(group2))
    if (!include_zeros) {
        expr <- paste0(.bquote(group2), " > 0 & ", expr)
    }
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame(), check_group_by = TRUE, factor_group = TRUE)
    data <- ctx$data; in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    order <- order %||% paste0("desc(", .bquote(group1), " - ", .bquote(group2), ")")
    sel(expr, group_by, data, id = id, in_form = in_form, top = top, order = order, within = within, output_within = output_within, output = output)
}

#' @rdname clone_selectors
#' @export
ge <- function(
    group1,
    group2,
    include_zeros = TRUE,
    group_by = NULL,
    data = NULL,
    id = NULL,
    in_form = NULL,
    top = NULL,
    order = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    group1 <- .to_chr(group1, substitute(group1))
    group2 <- .to_chr(group2, substitute(group2))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    expr <- paste0(.bquote(group1), " >= ", .bquote(group2))
    if (!include_zeros) {
        expr <- paste0(.bquote(group2), " > 0 & ", expr)
    }
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame(), check_group_by = TRUE, factor_group = TRUE)
    data <- ctx$data; in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    order <- order %||% paste0("desc(", .bquote(group1), " - ", .bquote(group2), ")")
    sel(expr, group_by, data, id = id, in_form = in_form, top = top, order = order, within = within, output_within = output_within, output = output)
}

#' @rdname clone_selectors
#' @export
lt <- function(
    group1,
    group2,
    include_zeros = TRUE,
    group_by = NULL,
    data = NULL,
    id = NULL,
    in_form = NULL,
    top = NULL,
    order = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    group1 <- .to_chr(group1, substitute(group1))
    group2 <- .to_chr(group2, substitute(group2))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    expr <- paste0(.bquote(group1), " < ", .bquote(group2))
    if (!include_zeros) {
        expr <- paste0(.bquote(group1), " > 0 & ", expr)
    }
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame(), check_group_by = TRUE, factor_group = TRUE)
    data <- ctx$data; in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    order <- order %||% paste0(.bquote(group1), " - ", .bquote(group2))
    sel(expr, group_by, data, id = id, in_form = in_form, top = top, order = order, within = within, output_within = output_within, output = output)
}

#' @rdname clone_selectors
#' @export
le <- function(
    group1,
    group2,
    include_zeros = TRUE,
    group_by = NULL,
    data = NULL,
    id = NULL,
    in_form = NULL,
    top = NULL,
    order = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    group1 <- .to_chr(group1, substitute(group1))
    group2 <- .to_chr(group2, substitute(group2))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    expr <- paste0(.bquote(group1), " <= ", .bquote(group2))
    if (!include_zeros) {
        expr <- paste0(.bquote(group1), " > 0 & ", expr)
    }
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame(), check_group_by = TRUE, factor_group = TRUE)
    data <- ctx$data; in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    order <- order %||% paste0(.bquote(group1), " - ", .bquote(group2))
    sel(expr, group_by, data, id = id, in_form = in_form, top = top, order = order, within = within, output_within = output_within, output = output)
}

#' @rdname clone_selectors
#' @export
eq <- function(
    group1,
    group2,
    group_by = NULL,
    data = NULL,
    id = NULL,
    top = NULL,
    order = NULL,
    in_form = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    group1 <- .to_chr(group1, substitute(group1))
    group2 <- .to_chr(group2, substitute(group2))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    expr <- paste0(.bquote(group1), " == ", .bquote(group2))
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame(), check_group_by = TRUE, factor_group = TRUE)
    data <- ctx$data; in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    order <- order %||% paste0("desc(", .bquote(group1), " + ", .bquote(group2), ")")
    sel(expr, group_by, data, id = id, in_form = in_form, top = top, order = order, within = within, output_within = output_within, output = output)
}

#' @rdname clone_selectors
#' @export
ne <- function(
    group1,
    group2,
    include_zeros = TRUE,
    group_by = NULL,
    data = NULL,
    id = NULL,
    in_form = NULL,
    top = NULL,
    order = NULL,
    within = NULL,
    output_within = NULL,
    output = NULL
) {
    group1 <- .to_chr(group1, substitute(group1))
    group2 <- .to_chr(group2, substitute(group2))
    group_by <- .to_chr(group_by, substitute(group_by))
    id <- .to_chr(id, substitute(id))
    order <- .to_chr(order, substitute(order))
    within <- .to_chr(within, substitute(within))
    output_within <- .to_chr(output_within, substitute(output_within), allow_bool = TRUE)
    envtype <- .get_envtype()
    orig_data <- data
    if (is.null(data)) data <- .get_data(envtype)
    expr <- paste0(.bquote(group1), " != ", .bquote(group2))
    if (!include_zeros) {
        expr <- paste0(.bquote(group1), " > 0 & ", .bquote(group2), " > 0 & ", expr)
    }
    ctx <- .selector_setup(orig_data, data, in_form, output, group_by, id, within, output_within, envtype, parent.frame(), check_group_by = TRUE, factor_group = TRUE)
    data <- ctx$data; in_form <- ctx$in_form; output <- ctx$output; group_by <- ctx$group_by; id <- ctx$id
    order <- order %||% paste0("desc(abs(", .bquote(group1), " - ", .bquote(group2), "))")
    sel(expr, group_by, data, id = id, in_form = in_form, top = top, order = order, within = within, output_within = output_within, output = output)
}

#' @rdname clone_selectors
#' @export
and <- function(x, y, ...) {
    type_of <- function(o) {
        # Logical vectors (including those containing NA) must be dispatched to
        # the logical branch so `&` implements Kleene three-valued logic (INV-1).
        if (is.logical(o)) {
            "logical"
        } else if (is.character(o)) {
            "id"
        } else {
            stop("[and] Unsupported output type. The output of the elements must be either 'id' or 'logical'.")
        }
    }
    length_x <- length(x)
    if (length(y) != length_x) {
        stop("[and] The length of all elements must be the same. The first element has length ", length_x, " but the second element has length ", length(y), ".")
    }
    type_x <- type_of(x)
    if (type_of(y) != type_x) {
        stop("[and] The output types of all elements must be the same. The first element has output type '", type_x, "' but the second element has output type '", type_of(y), "'.")
    }
    if (type_x == "logical") {
        mask <- x & y
    } else {
        mask <- is.na(x) | is.na(y)
    }
    for (arg in list(...)) {
        if (length(arg) != length_x) {
            stop("[and] The length of all elements must be the same. The first element has length ", length_x, " but one of the other elements has length ", length(arg), ".")
        }
        if (type_of(arg) != type_x) {
            stop("[and] The output types of all elements must be the same. The first element has output type '", type_x, "' but one of the other elements has output type '", type_of(arg), "'.")
        }
        if (type_x == "logical") {
            mask <- mask & arg
        } else {
            mask <- mask | is.na(arg)
        }
    }

    if (type_x == "logical") {
        return(mask)
    } else {
        x[mask] <- NA
        return(x)
    }
}

#' @rdname clone_selectors
#' @export
or <- function(x, y, ...) {
    type_of <- function(o) {
        # Logical vectors (including those containing NA) must be dispatched to
        # the logical branch so `|` implements Kleene three-valued logic (INV-1).
        if (is.logical(o)) {
            "logical"
        } else if (is.character(o)) {
            "id"
        } else {
            stop("[or] Unsupported output type. The output of the elements must be either 'id' or 'logical'.")
        }
    }
    length_x <- length(x)
    if (length(y) != length_x) {
        stop("[or] The length of all elements must be the same. The first element has length ", length_x, " but the second element has length ", length(y), ".")
    }
    type_x <- type_of(x)
    if (type_of(y) != type_x) {
        stop("[or] The output types of all elements must be the same. The first element has output type '", type_x, "' but the second element has output type '", type_of(y), "'.")
    }
    if (type_x == "logical") {
        out <- x | y
    } else {
        out <- dplyr::coalesce(x, y)
    }
    for (arg in list(...)) {
        if (length(arg) != length_x) {
            stop("[or] The length of all elements must be the same. The first element has length ", length_x, " but one of the other elements has length ", length(arg), ".")
        }
        if (type_of(arg) != type_x) {
            stop("[or] The output types of all elements must be the same. The first element has output type '", type_x, "' but one of the other elements has output type '", type_of(arg), "'.")
        }
        if (type_x == "logical") {
            out <- out | arg
        } else {
            out <- dplyr::coalesce(out, arg)
        }
    }

    return(out)
}
