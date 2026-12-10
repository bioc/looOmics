#' @include class-LOOResult.R
NULL

# Accessors, coercion, printing ---------------------------------------------

#' Standard methods for LOOResult objects
#'
#' The methods provide compact display, per-term shift summaries, and access
#' to the full-sample coefficient table.
#'
#' @param object A \code{\linkS4class{LOOResult}}.
#' @param ... Unused.
#' @name LOOResult-methods
#' @rdname LOOResult-methods
#' @return \code{show()} prints a summary and returns invisibly; \code{summary()}
#'   returns a data.frame of per-term shift summaries; \code{coef()} returns
#'   the full-sample coefficient data.frame.
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 8)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' show(res)
#' summary(res)
#' head(coef(res))
NULL

#' @rdname LOOResult-methods
#' @export
setMethod("show", "LOOResult", function(object) {
  cat("LOOResult (engine: ", object@engine, ")\n", sep = "")
  cat("  features:", object@diagnostics$n_features,
      "| samples:", object@diagnostics$n_samples,
      "| terms:", paste(object@diagnostics$terms, collapse = ", "), "\n")
  cat("  terms used for influence scores:",
      paste(object@diagnostics$influence_terms, collapse = ", "), "\n")
  if (nrow(object@failures) > 0)
    cat("  failed LOO refits:", nrow(object@failures), "\n")
  fl <- object@flags
  if (nrow(fl) > 0) {
    cat("  flagged influential samples: ", sum(fl$flagged), "/",
        nrow(fl), " (", fl$method[1], " on ", fl$metric[1], ")\n", sep = "")
  } else cat("  flags: not computed (see flag_influential())\n")
  pr <- object@profiles
  if (length(pr) > 0) {
    cat("  profiles: computed (see profiles())\n")
  } else {
    cat("  profiles: not computed (see profile_flags())\n")
  }
  invisible(NULL)
})

#' @rdname LOOResult-methods
#' @export
setMethod("summary", "LOOResult", function(object, ...) {
  s <- object@shifts[!object@shifts$error, , drop = FALSE]
  keep <- object@diagnostics$influence_terms
  if (!is.null(keep)) s <- s[s$term %in% keep, , drop = FALSE]
  agg <- if (nrow(s) == 0L) {
    data.frame(term = character(), abs_std_shift.median = numeric(),
               abs_std_shift.max = numeric(), stringsAsFactors = FALSE)
  } else {
    stats::aggregate(cbind(abs_std_shift = abs(s$std_shift)) ~ term,
                     data = s, na.action = stats::na.pass,
                     FUN = function(z)
                       c(median = stats::median(z, na.rm = TRUE),
                         max = max(z, na.rm = TRUE)))
  }
  structure(agg, class = c("summary.LOOResult", "data.frame"))
})

#' @export
print.summary.LOOResult <- function(x, ...) {
  if (nrow(x) == 0L) {
    cat("No successful LOO fits.\n")
  } else {
    cat("Per-term shift summary (|standardized shift|):\n")
    print.data.frame(x, row.names = FALSE)
  }
  invisible(x)
}

#' @rdname LOOResult-methods
#' @export
setMethod("coef", "LOOResult", function(object, ...) object@coefficients)

#' Accessors for LOOResult objects
#'
#' Extract the main result tables of a \code{\linkS4class{LOOResult}} as
#' \code{\link[S4Vectors]{DataFrame}} objects, so that they can be used with
#' other Bioconductor tools without reaching into slots.
#'
#' \describe{
#'   \item{\code{flags()}}{Per-sample flags produced by
#'     \code{\link{flag_influential}} (columns \code{sample}, \code{score},
#'     \code{metric}, \code{method}, \code{flagged}); zero rows if flags have
#'     not been computed.}
#'   \item{\code{shifts()}}{Long table with one row per feature, model term
#'     and left-out sample. Columns: \code{feature}, \code{term},
#'     \code{sample} (the left-out sample); \code{beta_full} (coefficient
#'     estimated from all samples); \code{se_loo} (standard error from the
#'     leave-one-out refit, \emph{not} the full-sample standard error, which
#'     is in \code{coef()}); \code{delta} (\code{beta_full} minus the
#'     leave-one-out estimate); \code{std_shift} (\code{delta / se_loo});
#'     \code{p_full}, \code{q_full}, \code{rank_full} (p-value, BH q-value
#'     and within-term rank from the full-sample fit); \code{p_loo},
#'     \code{q_loo}, \code{rank_loo} (the same from the leave-one-out fit);
#'     \code{rank_change} (\code{rank_loo - rank_full}); \code{sig_flip}
#'     (whether the q-value crossed 0.05); and \code{error} (whether the
#'     refit failed).}
#'   \item{\code{influenceScores()}}{Per-sample pooled influence scores
#'     (\code{max_std_shift}, \code{median_abs_delta}, \code{n_sig_flips},
#'     \code{n_features_shifted}).}
#'   \item{\code{failures()}}{Samples whose leave-one-out refit failed, with
#'     the error message.}
#' }
#'
#' @param object A \code{\linkS4class{LOOResult}}.
#' @return A \code{\link[S4Vectors]{DataFrame}}.
#' @name LOOResult-accessors
#' @rdname LOOResult-accessors
#' @aliases flags shifts influenceScores failures
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 8)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' res <- flag_influential(res, method = "topk", k = 2)
#' flags(res)
#' influenceScores(res)
#' head(shifts(res))
#' failures(res)
NULL

#' @rdname LOOResult-accessors
#' @export
setGeneric("flags", function(object) standardGeneric("flags"))

#' @rdname LOOResult-accessors
#' @export
setGeneric("shifts", function(object) standardGeneric("shifts"))

#' @rdname LOOResult-accessors
#' @export
setGeneric("influenceScores", function(object) standardGeneric("influenceScores"))

#' @rdname LOOResult-accessors
#' @export
setGeneric("failures", function(object) standardGeneric("failures"))

#' @rdname LOOResult-accessors
#' @export
setMethod("flags", "LOOResult", function(object) {
  S4Vectors::DataFrame(object@flags, check.names = FALSE)
})

#' @rdname LOOResult-accessors
#' @export
setMethod("shifts", "LOOResult", function(object) {
  S4Vectors::DataFrame(object@shifts, check.names = FALSE)
})

#' @rdname LOOResult-accessors
#' @export
setMethod("influenceScores", "LOOResult", function(object) {
  S4Vectors::DataFrame(object@influence, check.names = FALSE)
})

#' @rdname LOOResult-accessors
#' @export
setMethod("failures", "LOOResult", function(object) {
  S4Vectors::DataFrame(object@failures, check.names = FALSE)
})

#' Tidy a LOOResult into a tibble
#'
#' @param x A \code{\linkS4class{LOOResult}}.
#' @param what One of "shifts" (default), "influence", or "flags".
#' @param ... Unused.
#' @return A tibble containing the requested shifts, influence scores, or flags.
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 12)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' head(tidy(res, what = "influence"))
#' @export
tidy.LOOResult <- function(x, what = c("shifts", "influence", "flags"), ...) {
  what <- match.arg(what)
  out <- switch(what,
                shifts = x@shifts, influence = x@influence, flags = x@flags)
  tibble::as_tibble(out)
}

#' @export
as.data.frame.LOOResult <- function(x, ...) x@shifts

#' Get the flag profile from a LOOResult
#'
#' @param object A \code{\linkS4class{LOOResult}}.
#' @return The \code{FlagProfile} produced by \code{profile_flags()}, or
#'   \code{NULL} if metadata profiling has not been run.
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 12)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' res <- flag_influential(res, method = "topk", k = 3)
#' res <- profile_flags(res, multivariable = FALSE)
#' profiles(res)
#' @export
profiles <- function(object) object@profiles$profile

#' Per-term influence scores
#'
#' Returns the per-sample influence aggregates computed separately for each
#' model term that enters the pooled influence scores (by default every
#' non-intercept term; see the \code{terms} argument of
#' \code{\link{loo_sensitivity}}). The pooled \code{\link{influenceScores}}
#' combine these terms; this accessor shows which model terms drive a
#' sample's score.
#'
#' @param object A \code{\linkS4class{LOOResult}}.
#' @return A data.frame with columns term, sample, max_std_shift, n_sig_flips.
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 12)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' head(influence_by_term(res))
#' @export
influence_by_term <- function(object) object@diagnostics$influence_by_term

#' Attach per-sample influence scores to a SummarizedExperiment
#'
#' Adds the pooled influence scores (and the flag status, if
#' \code{\link{flag_influential}} has been run) of a
#' \code{\linkS4class{LOOResult}} to the \code{colData} of the input object,
#' so that influence can be used for plotting, subsetting and modelling with
#' other Bioconductor tools.
#'
#' @param x The \code{\link[SummarizedExperiment]{SummarizedExperiment}} that
#'   was analysed (sample names must match those in \code{res}).
#' @param res A \code{\linkS4class{LOOResult}}.
#' @param prefix Prefix for the new \code{colData} column names. Default
#'   \code{"loo_"}.
#'
#' @return \code{x} with extra \code{colData} columns \code{<prefix>max_std_shift},
#'   \code{<prefix>median_abs_delta}, \code{<prefix>n_sig_flips},
#'   \code{<prefix>n_features_shifted} and, if flags are available,
#'   \code{<prefix>flagged}. Samples without a result (failed refits) get
#'   \code{NA}.
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 12)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' res <- flag_influential(res, method = "topk", k = 2)
#' se <- addInfluence(se, res)
#' SummarizedExperiment::colData(se)
#' @export
addInfluence <- function(x, res, prefix = "loo_") {
  if (!is(x, "SummarizedExperiment"))
    stop("'x' must be a SummarizedExperiment.", call. = FALSE)
  if (!is(res, "LOOResult"))
    stop("'res' must be a LOOResult.", call. = FALSE)
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix))
    stop("'prefix' must be a single string.", call. = FALSE)
  if (is.null(colnames(x)) || !all(colnames(x) %in% res@influence$sample))
    stop("Sample names of 'x' do not match the samples in 'res'.",
         call. = FALSE)
  inf <- res@influence
  idx <- match(colnames(x), inf$sample)
  cd <- SummarizedExperiment::colData(x)
  for (nm in c("max_std_shift", "median_abs_delta", "n_sig_flips",
               "n_features_shifted"))
    cd[[paste0(prefix, nm)]] <- inf[[nm]][idx]
  if (nrow(res@flags) > 0L)
    cd[[paste0(prefix, "flagged")]] <-
    res@flags$flagged[match(colnames(x), res@flags$sample)]
  SummarizedExperiment::colData(x) <- cd
  x
}