# Internal helpers ----------------------------------------------------------

requireNamespace_or_stop <- function(pkg, fn) {
    if (!requireNamespace(pkg, quietly = TRUE))
        stop("Package '", pkg, "' is required for ", fn,
             ". Install it from CRAN or Bioconductor, as appropriate.",
             call. = FALSE)
    invisible(TRUE)
}

# Single pseudocount mechanism: apply_transform() adds it. CLR centers each
# sample (column) across features.
apply_transform <- function(x, transform, pseudocount = 1) {
    switch(transform,
        none = x,
        log2 = {
            if (any(x < 0))
                stop("log2 transform requires non-negative values.",
                     call. = FALSE)
            log2(x + pseudocount)
        },
        clr = {
            if (any(x < 0))
                stop("clr transform requires non-negative values.",
                     call. = FALSE)
            log_x <- log(x + pseudocount)
            sweep(log_x, 2, colMeans(log_x), FUN = "-")
        },
        stop("Unknown transform '", transform, "' (use none/log2/clr).",
             call. = FALSE))
}

# The working SummarizedExperiment handed to engines carries the model
# formula, engine and transform in metadata()$looOmics.
.loo_meta <- function(input) {
    S4Vectors::metadata(input)$looOmics
}

.model_formula <- function(input) {
    .loo_meta(input)$formula
}

.input_transform <- function(input) {
    tr <- .loo_meta(input)$transform
    if (is.null(tr)) "none" else tr
}

# Choose the model terms that enter the pooled influence metrics. The
# intercept is excluded by default so behaviour is identical across engines
# (the DESeq2 engine never returns an intercept).
.select_terms <- function(terms, ft) {
    if (is.null(terms)) {
        out <- setdiff(ft, "(Intercept)")
        if (length(out) == 0L)
            stop("The model has no non-intercept terms; supply 'terms' ",
                 "explicitly.", call. = FALSE)
        return(out)
    }
    if (!is.character(terms) || length(terms) == 0L || anyNA(terms))
        stop("'terms' must be a non-empty character vector of model ",
             "coefficient names.", call. = FALSE)
    bad <- setdiff(terms, ft)
    if (length(bad))
        stop("Unknown term(s) in 'terms': ", paste(bad, collapse = ", "),
             ". Available terms: ", paste(ft, collapse = ", "), ".",
             call. = FALSE)
    unique(terms)
}
