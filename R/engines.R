# Engine dispatch -----------------------------------------------------------

.builtin_engines <- c("lm", "glm", "limma", "voom", "deseq2")

#' Fit a model with a looOmics engine
#'
#' Dispatches to a built-in or user-registered fitting engine. Most users
#' should call \code{\link{loo_sensitivity}}, which invokes this generic for
#' the full-sample and leave-one-out fits. It is exported so that custom
#' engines (see \code{\link{register_engine}}) can be developed and tested.
#'
#' @param input A \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   whose first assay holds the (already transformed) values, features in rows
#'   and samples in columns.
#' @param design Numeric model matrix with samples in rows, in the same order
#'   as the columns of \code{input}.
#' @param engine Engine id: one of the names returned by
#'   \code{\link{list_engines}}.
#' @param contrast Optional contrast specification passed to the engine.
#' @param ... Additional engine-specific arguments (for example
#'   \code{family} for the \code{glm} engine or \code{cooksCutoff} for the
#'   \code{deseq2} engine).
#'
#' @return A list containing feature-by-term matrices named \code{betas},
#'   \code{se}, and \code{p}, plus \code{colnames} for the model terms.
#' @examples
#' se <- simulate_loo_data(n_features = 10, n_samples = 8)
#' design <- stats::model.matrix(~ condition,
#'                               data = as.data.frame(SummarizedExperiment::colData(se)))
#' fit <- run_engine(se, design, engine = "lm")
#' dim(fit$betas)
#' @export
setGeneric("run_engine",
           function(input, design, engine = "lm", contrast = NULL, ...)
               standardGeneric("run_engine"))

#' @rdname run_engine
#' @export
setMethod("run_engine", c(input = "SummarizedExperiment"),
          function(input, design, engine = "lm", contrast = NULL, ...) {
    if (!is.character(engine) || length(engine) != 1L || is.na(engine))
        stop("'engine' must be a single string.", call. = FALSE)
    if (exists(engine, envir = .engine_registry, inherits = FALSE))
        return(.engine_registry[[engine]](input, design, contrast, ...))
    fun <- switch(engine,
        lm = run_engine_lm,
        glm = run_engine_glm,
        limma = run_engine_limma,
        voom = run_engine_voom,
        deseq2 = run_engine_deseq2,
        stop("Unknown engine '", engine,
             "'. See ?list_engines and ?register_engine.", call. = FALSE))
    fun(input, design, contrast, ...)
})

# Engines -------------------------------------------------------------------
# Every engine returns list(betas, se, p) as feature x term matrices with
# rownames = features, colnames = model terms.

# --- lm engine: per-feature OLS via crossprod (fast, no formula overhead) ---

run_engine_lm <- function(input, design, contrast = NULL, ...) {
    y <- t(assay(input))  # samples x features
    p <- ncol(design)
    n <- nrow(design)
    XtX <- crossprod(design)
    if (qr(design)$rank < p)
        stop("Design matrix is rank deficient.", call. = FALSE)
    XtX_inv <- solve(XtX)
    betas <- t(XtX_inv %*% crossprod(design, y))   # features x p
    resid <- y - design %*% t(betas)
    dof <- n - p
    if (dof <= 0L)
        stop("The design has no residual degrees of freedom; reduce the ",
             "number of model terms or provide more samples.", call. = FALSE)
    sigma2 <- colSums(resid^2) / dof               # per-feature
    vif <- diag(XtX_inv)                           # diag of (X'X)^{-1}
    se <- sqrt(outer(sigma2, vif))                 # features x p
    tstat <- betas / se
    pvals <- 2 * pt(-abs(tstat), df = dof)
    dimnames(betas) <- dimnames(se) <- dimnames(pvals) <-
        list(rownames(input), colnames(design))
    list(betas = betas, se = se, p = pvals, colnames = colnames(design))
}

# --- glm engine: per-feature glm via stats::glm.fit (gaussian default) -----

run_engine_glm <- function(input, design, contrast = NULL,
                           family = gaussian(), ...) {
    fam <- family
    fam_name <- fam$family
    estimate_disp <- fam_name == "gaussian" || grepl("^quasi", fam_name)
    y <- t(assay(input))
    g <- ncol(y)
    p <- ncol(design)
    betas <- se <- pvals <- matrix(NA_real_, g, p,
                                   dimnames = list(rownames(input),
                                                   colnames(design)))
    for (j in seq_len(g)) {
        fit <- tryCatch(
            stats::glm.fit(x = design, y = y[, j], family = fam),
            error = function(e) NULL)
        if (is.null(fit) || !isTRUE(fit$converged) ||
            is.null(fit$qr) || fit$rank < p || fit$df.residual <= 0L ||
            anyNA(fit$coefficients)) next
        betas[j, ] <- fit$coefficients
        # cov.unscaled = (X'WX)^{-1} from the final IRLS QR. Restore the
        # original coefficient order after QR pivoting, as summary.glm does.
        cov_unsc <- tryCatch({
            rmat <- qr.R(fit$qr)[seq_len(p), seq_len(p), drop = FALSE]
            cov_pivot <- chol2inv(rmat)
            cov <- matrix(0, p, p)
            piv <- fit$qr$pivot[seq_len(p)]
            cov[piv, piv] <- cov_pivot
            cov
        }, error = function(e) NULL)
        if (is.null(cov_unsc) || any(!is.finite(diag(cov_unsc)))) next
        # Families with a free dispersion parameter (gaussian, quasi-*)
        # estimate it from the weighted residual sum of squares and use
        # t-based inference; binomial / Poisson fix dispersion at 1 and use
        # z-based inference.
        disp <- if (estimate_disp)
            sum(fit$weights * fit$residuals^2) / fit$df.residual else 1
        se[j, ] <- sqrt(diag(cov_unsc) * disp)
        tstat <- betas[j, ] / se[j, ]
        pvals[j, ] <- if (estimate_disp)
            2 * stats::pt(-abs(tstat), df = fit$df.residual) else
                2 * stats::pnorm(-abs(tstat))
    }
    list(betas = betas, se = se, p = pvals, colnames = colnames(design))
}

# --- limma engines (require the Suggested package limma) -------------------

.limma_summary <- function(fit, design, contrast, ...) {
    if (!is.null(contrast)) {
        con <- limma::makeContrasts(contrasts = contrast, levels = design)
        fit <- limma::contrasts.fit(fit, con)
    }
    fit <- limma::eBayes(fit, ...)
    list(betas = fit$coefficients,
         se = sqrt(fit$s2.post) * fit$stdev.unscaled,
         p = fit$p.value,
         colnames = colnames(fit$coefficients))
}

run_engine_limma <- function(input, design, contrast = NULL, ...) {
    requireNamespace_or_stop("limma", "the limma engine")
    fit <- limma::lmFit(assay(input), design)
    .limma_summary(fit, design, contrast, ...)
}

# limma-voom for raw counts: observation-level precision weights are
# re-estimated with voom() for every full and leave-one-out fit. Library sizes
# are the column sums of the counts (no TMM normalisation factors).
run_engine_voom <- function(input, design, contrast = NULL, ...) {
    requireNamespace_or_stop("limma", "the voom engine")
    if (!identical(.input_transform(input), "none"))
        stop("The voom engine requires untransformed raw counts; use ",
             "transform = \"none\".", call. = FALSE)
    counts <- assay(input)
    if (any(!is.finite(counts)) || any(counts < 0))
        stop("The voom engine requires finite, non-negative counts.",
             call. = FALSE)
    v <- limma::voom(counts, design, plot = FALSE)
    fit <- limma::lmFit(v, design)
    .limma_summary(fit, design, contrast, ...)
}

# --- DESeq2 engine ---------------------------------------------------------
# DESeq2 is formula-driven: the engine uses the model formula stored in
# metadata(input)$looOmics (set by loo_sensitivity()) rather than the
# precomputed design matrix, so DESeq2 receives raw integer counts and the
# original metadata. Every full-sample and leave-one-out call constructs a
# fresh DESeqDataSet, so size factors and dispersions are re-estimated for
# every fit.
#
# cooksCutoff = FALSE by default: with DESeq2's default Cook's-distance
# filtering, results() sets p-values to NA for genes with an outlying sample,
# which would hide exactly the samples this package is meant to detect.
run_engine_deseq2 <- function(input, design, contrast = NULL,
                              cooksCutoff = FALSE, ...) {
    requireNamespace_or_stop("DESeq2", "the DESeq2 engine")
    if (!identical(.input_transform(input), "none"))
        stop("DESeq2 requires untransformed raw counts; use ",
             "transform = \"none\".", call. = FALSE)
    counts <- assay(input)
    if (any(!is.finite(counts)) || any(counts < 0) ||
        any(abs(counts - round(counts)) > 1e-8))
        stop("DESeq2 requires finite, non-negative integer raw counts; ",
             "values are never rounded automatically.", call. = FALSE)
    if (any(counts > .Machine$integer.max))
        stop("DESeq2 count values exceed R's supported integer range.",
             call. = FALSE)
    storage.mode(counts) <- "integer"
    fml_txt <- .model_formula(input)
    if (is.null(fml_txt) || !nzchar(fml_txt))
        stop("The DESeq2 engine requires the model formula stored in ",
             "metadata(input)$looOmics; call it through loo_sensitivity().",
             call. = FALSE)
    cd <- as.data.frame(SummarizedExperiment::colData(input), optional = TRUE)
    for (nm in names(cd)) {
        if (is.character(cd[[nm]])) cd[[nm]] <- factor(cd[[nm]])
    }
    dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = counts, colData = cd,
        design = stats::as.formula(fml_txt))
    dds <- DESeq2::DESeq(dds, quiet = TRUE, ...)

    feats <- rownames(input)
    .mat <- function(v, nm) matrix(v, nrow = length(feats),
                                   dimnames = list(feats, nm))

    if (!is.null(contrast)) {
        res <- DESeq2::results(dds, contrast = contrast,
                               cooksCutoff = cooksCutoff)
        out <- list(betas = .mat(res$log2FoldChange, "contrast"),
                    se = .mat(res$lfcSE, "contrast"),
                    p = .mat(res$pvalue, "contrast"))
        out$colnames <- "contrast"
        return(out)
    }

    # Term-wise results: map model-matrix column names (e.g. "conditionB")
    # to DESeq2 result names (e.g. "condition_B_vs_A") or contrast vectors.
    terms <- colnames(design)[colnames(design) != "(Intercept)"]
    resn <- DESeq2::resultsNames(dds)
    betas <- se <- p <- matrix(NA_real_, length(feats), length(terms),
                               dimnames = list(feats, terms))
    for (tm in terms) {
        nm <- .deseq_result_name(tm, cd, resn)
        got <- if (length(nm) == 1L && nm %in% resn) {
            DESeq2::results(dds, name = nm, cooksCutoff = cooksCutoff)
        } else {
            con <- .deseq_contrast(tm, cd)
            if (is.null(con))
                stop("Could not map model-matrix term '", tm,
                     "' to a DESeq2 coefficient or contrast. The deseq2 ",
                     "engine supports main-effect designs only (interaction ",
                     "terms are not supported); use a main-effect design or ",
                     "supply an explicit contrast.", call. = FALSE)
            DESeq2::results(dds, contrast = con, cooksCutoff = cooksCutoff)
        }
        betas[, tm] <- got$log2FoldChange
        se[, tm] <- got$lfcSE
        p[, tm] <- got$pvalue
    }
    list(betas = betas, se = se, p = p, colnames = terms)
}

# Map a model.matrix term like "conditionB" to a DESeq2 resultsName like
# "condition_B_vs_A" (factor terms) or the variable name (numeric terms).
.deseq_result_name <- function(term, col_data, resn) {
    if (term %in% names(col_data) && is.numeric(col_data[[term]]))
        return(term)
    for (v in names(col_data)) {
        vals <- col_data[[v]]
        if (is.factor(vals) || is.character(vals)) {
            levs <- levels(factor(vals))
            for (l in levs) {
                if (term == paste0(v, l)) {
                    # DESeq2 names factor coefficients
                    # "<variable>_<level>_vs_<reference>", where the
                    # reference is the FIRST factor level.
                    ref <- levs[1L]
                    cand <- paste0(v, "_", l, "_vs_", ref)
                    if (!identical(l, ref) && cand %in% resn) return(cand)
                }
            }
        }
    }
    term
}

# Fallback contrast vector c(variable, numerator, denominator)
.deseq_contrast <- function(term, col_data) {
    for (v in names(col_data)) {
        vals <- col_data[[v]]
        if (is.factor(vals) || is.character(vals)) {
            levs <- levels(factor(vals))
            for (l in levs) {
                if (term == paste0(v, l)) {
                    ref <- levs[1L]
                    if (!identical(l, ref)) return(c(v, l, ref))
                }
            }
        }
    }
    NULL
}

# Engine registry for custom engines ----------------------------------------

.engine_registry <- new.env(parent = emptyenv())

#' Register, remove and list fitting engines
#'
#' \code{register_engine()} adds a custom fitting engine that can then be used
#' with \code{loo_sensitivity(engine = ...)}. \code{unregister_engine()}
#' removes a custom engine again, and \code{list_engines()} lists all
#' available engines.
#'
#' @param name Engine id used in \code{loo_sensitivity(engine = ...)}. Must not
#'   be the name of a built-in engine.
#' @param fit_fun A function \code{function(input, design, contrast, ...)}
#'   returning a list with feature-by-term matrices \code{betas}, \code{se} and
#'   \code{p}. \code{input} is a
#'   \code{\link[SummarizedExperiment]{SummarizedExperiment}}; use
#'   \code{assay(input)} to obtain the (transformed) values and
#'   \code{SummarizedExperiment::colData(input)} for the sample metadata.
#'
#' @return \code{register_engine()} and \code{unregister_engine()} invisibly
#'   return the engine name. \code{list_engines()} returns a character vector
#'   with the names of the built-in engines followed by any registered custom
#'   engines.
#' @examples
#' example_fit <- function(input, design, contrast = NULL, ...) {
#'     features <- rownames(input)
#'     terms <- colnames(design)
#'     estimates <- matrix(0, length(features), length(terms),
#'                         dimnames = list(features, terms))
#'     list(betas = estimates, se = estimates + 1, p = estimates + 0.5,
#'          colnames = terms)
#' }
#' register_engine("example_engine", example_fit)
#' list_engines()
#' se <- simulate_loo_data(n_features = 10, n_samples = 8)
#' res <- loo_sensitivity(se, ~ condition, engine = "example_engine",
#'                        parallel = FALSE)
#' res
#' unregister_engine("example_engine")
#' list_engines()
#' @name engine-registry
#' @rdname engine-registry
#' @export
register_engine <- function(name, fit_fun) {
    if (!is.character(name) || length(name) != 1L || is.na(name) ||
        !nzchar(name))
        stop("'name' must be a single non-empty string.", call. = FALSE)
    if (name %in% .builtin_engines)
        stop("'", name, "' is a built-in engine and cannot be replaced.",
             call. = FALSE)
    if (!is.function(fit_fun))
        stop("'fit_fun' must be a function.", call. = FALSE)
    .engine_registry[[name]] <- fit_fun
    invisible(name)
}

#' @rdname engine-registry
#' @export
unregister_engine <- function(name) {
    if (!is.character(name) || length(name) != 1L || is.na(name) ||
        !exists(name, envir = .engine_registry, inherits = FALSE))
        stop("'", as.character(name)[1L],
             "' is not a registered custom engine.", call. = FALSE)
    rm(list = name, envir = .engine_registry)
    invisible(name)
}

#' @rdname engine-registry
#' @export
list_engines <- function() {
    c(.builtin_engines, sort(ls(.engine_registry)))
}
