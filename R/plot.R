#' @include class-LOOResult.R
NULL

# Plotting ------------------------------------------------------------------

#' Plot a LOOResult
#'
#' Visualizes per-sample influence scores, highlighting flagged samples. The
#' plotted score is the metric that was used for flagging (stored in the
#' flags, see \code{\link{flag_influential}}); if no flags have been
#' computed, \code{max_std_shift} is plotted.
#'
#' @param object,x A \code{\linkS4class{LOOResult}}.
#' @param type One of "shift" (per-sample score barplot, flagged in red) or
#'   "scree" (ranked influence scores).
#' @param y Unused.
#' @param ... Passed to the ggplot2 layer that draws the data
#'   (\code{geom_col()} for \code{type = "shift"}, \code{geom_point()} for
#'   \code{type = "scree"}), e.g. \code{alpha} or \code{size}.
#' @return A ggplot object.
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 12)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' res <- flag_influential(res, method = "topk", k = 2)
#' autoplot(res, type = "shift")
#' res2 <- flag_influential(res, metric = "n_sig_flips", method = "topk", k = 2)
#' autoplot(res2, type = "scree")
#' @name autoplot.LOOResult
#' @export
autoplot.LOOResult <- function(object, type = c("shift", "scree"), ...) {
    type <- match.arg(type)
    inf <- object@influence[!object@influence$error, , drop = FALSE]
    if (nrow(inf) == 0) stop("No influence metrics to plot.", call. = FALSE)
    fl <- object@flags
    metric <- if (nrow(fl) > 0L) fl$metric[1L] else "max_std_shift"
    if (!metric %in% colnames(inf))
        stop("Unknown metric '", metric, "' stored in the flags.", call. = FALSE)
    flagged <- if (nrow(fl) > 0) fl$sample[fl$flagged] else character(0)
    inf$score <- inf[[metric]]
    ylab <- if (identical(metric, "max_std_shift")) "max |standardized shift|"
            else metric

    if (type == "shift") {
        inf$flag <- inf$sample %in% flagged
        ggplot2::ggplot(inf, ggplot2::aes(
                x = stats::reorder(.data$sample, -.data$score),
                y = .data$score, fill = .data$flag)) +
            ggplot2::geom_col(...) +
            ggplot2::scale_fill_manual(values = c(`FALSE` = "grey60",
                                                  `TRUE` = "firebrick"),
                                       guide = "none") +
            ggplot2::labs(x = "Left-out sample", y = ylab,
                          title = "Per-sample influence score") +
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45,
                                                                hjust = 1))
    } else {
        s <- sort(inf$score, decreasing = TRUE)
        ggplot2::ggplot(data.frame(rank = seq_along(s), score = s),
                        ggplot2::aes(x = .data$rank, y = .data$score)) +
            ggplot2::geom_point(...) +
            ggplot2::labs(x = "Rank", y = ylab,
                          title = "Ranked influence scores")
    }
}

#' @rdname autoplot.LOOResult
#' @export
setMethod("plot", c(x = "LOOResult", y = "missing"),
          function(x, y, ...) autoplot(x, ...))
