#' Simulate a small example dataset with a planted influential sample
#'
#' Generates a \code{SummarizedExperiment} with Gaussian "expression" values,
#' a two-level \code{condition} effect on the first features, a two-level
#' \code{batch} covariate, a numeric \code{depth} covariate, and (optionally)
#' one sample in group B that is shifted strongly on those features. It is
#' intended for examples, tests and teaching, not as a realistic data
#' generator.
#'
#' @param n_features Number of features (rows). Default 50.
#' @param n_samples Number of samples (columns); must be an even number of at
#'   least 6. Default 12.
#' @param effect Size of the true condition effect added to the first
#'   \code{n_shifted} features in group B. Default 1.5.
#' @param n_shifted Number of features carrying the condition effect (and the
#'   planted shift). Default 5.
#' @param influential Logical; plant one influential sample (the first sample
#'   of group B)? Default \code{TRUE}.
#' @param shift Size of the planted shift on the first \code{n_shifted}
#'   features of the influential sample. Default 8.
#' @param seed Integer seed. The caller's random-number stream is left
#'   untouched.
#'
#' @return A \code{\link[SummarizedExperiment]{SummarizedExperiment}} with one
#'   assay named \code{"expr"} (features in rows, samples in columns) and
#'   \code{colData} columns \code{condition}, \code{batch} and \code{depth}.
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 8)
#' se
#' SummarizedExperiment::colData(se)
#' @export
simulate_loo_data <- function(n_features = 50L, n_samples = 12L, effect = 1.5,
                              n_shifted = 5L, influential = TRUE, shift = 8,
                              seed = 1L) {
    if (length(n_samples) != 1L || is.na(n_samples) || n_samples < 6 ||
        n_samples %% 2 != 0)
        stop("'n_samples' must be an even number of at least 6.", call. = FALSE)
    if (length(n_features) != 1L || is.na(n_features) || n_features < 1)
        stop("'n_features' must be a positive integer.", call. = FALSE)
    n_shifted <- min(as.integer(n_shifted), as.integer(n_features))
    samples <- sprintf("S%02d", seq_len(n_samples))
    condition <- factor(rep(c("A", "B"), each = n_samples / 2))
    batch <- factor(rep(c("kit1", "kit2"), times = n_samples / 2))
    sim <- withr::with_seed(as.integer(seed), {
        mat <- matrix(stats::rnorm(n_features * n_samples), n_features,
                      n_samples)
        depth <- stats::rnorm(n_samples, 1e6, 1e5)
        list(mat = mat, depth = depth)
    })
    mat <- sim$mat
    dimnames(mat) <- list(paste0("g", seq_len(n_features)), samples)
    idx <- seq_len(n_shifted)
    mat[idx, condition == "B"] <- mat[idx, condition == "B"] + effect
    if (isTRUE(influential))
        mat[idx, samples[n_samples / 2 + 1L]] <-
            mat[idx, samples[n_samples / 2 + 1L]] + shift
    cd <- S4Vectors::DataFrame(condition = condition, batch = batch,
                               depth = sim$depth, row.names = samples)
    SummarizedExperiment::SummarizedExperiment(
        assays = list(expr = mat), colData = cd)
}
