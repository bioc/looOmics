#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot

#' @importFrom generics tidy
#' @export
generics::tidy
#' @name reexports
#' @rdname reexports
#' @return The re-exported functions return what the original
#'   \code{generics::tidy()} and \code{ggplot2::autoplot()} generics return;
#'   for \code{\linkS4class{LOOResult}} objects see \code{\link{tidy.LOOResult}}
#'   (a tibble) and \code{\link{autoplot.LOOResult}} (a ggplot object).
#' @examples
#' se <- simulate_loo_data(n_features = 20, n_samples = 8)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' head(tidy(res, what = "influence"))
NULL