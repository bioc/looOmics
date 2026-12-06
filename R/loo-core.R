# Core driver ---------------------------------------------------------------

#' Sample-wise leave-one-out sensitivity analysis for omics models
#'
#' For each sample i, refits the model on the remaining n-1 samples and
#' records coefficient shifts for every feature and model term, then computes
#' influence metrics per sample.
#'
#' The input is a \code{\link[SummarizedExperiment]{SummarizedExperiment}} (or
#' any subclass, such as a \code{TreeSummarizedExperiment}). Other containers
#' can be converted with existing tools: a matrix with
#' \code{SummarizedExperiment(assays = list(counts = m), colData = cd)}, an
#' \code{ExpressionSet} with \code{as(eset, "SummarizedExperiment")}, and a
#' \code{phyloseq} object with \code{mia::convertFromPhyloseq()}.
#'
#' The column \code{std_shift} in the shift table is the standardized deletion
#' shift \eqn{(\beta - \beta_{(i)}) / se_{(i)}}, where \eqn{\beta} is the
#' full-sample estimate and \eqn{\beta_{(i)}} and \eqn{se_{(i)}} are the
#' estimate and standard error obtained after omitting sample i. It is
#' \emph{not} the classical DFBETAS of Belsley, Kuh and Welsch
#' (\code{stats::dfbetas()}), which scales by \eqn{s_{(i)}
#' \sqrt{[(X'X)^{-1}]_{jj}}} computed from the full design; the two differ by a
#' design-dependent factor even for ordinary linear models. \code{std_shift}
#' is comparable across engines and terms, and is a sensitivity measure for
#' detecting influential samples, not an automatic bad-sample detector: an
#' influential sample may reflect genuine biological heterogeneity.
#'
#' The pooled per-sample scores (\code{max_std_shift}, \code{n_sig_flips},
#' \code{n_features_shifted}), and therefore \code{\link{flag_influential}}
#' and the default plot, are computed over the model terms selected by
#' \code{terms}. By default this is every non-intercept term, for every
#' engine; the intercept depends on the parametrization and is rarely of
#' interest. The shift table itself contains all terms returned by the engine.
#'
#' @section Limitations:
#' \itemize{
#'   \item Samples with missing values in the model variables are not
#'     dropped silently: the function stops with an informative error, so
#'     remove or impute them first.
#'   \item Blocking factors, random effects and \code{limma::duplicateCorrelation()}
#'     are not supported. The \code{block} argument is rejected with an
#'     error; include a blocking factor as a fixed effect in \code{formula}
#'     if that is appropriate for the design.
#'   \item The \code{deseq2} engine supports main-effect designs only;
#'     interaction terms such as \code{~ condition * group} fail because their
#'     coefficients cannot be mapped to a single DESeq2 result.
#'   \item The \code{deseq2} engine sets \code{cooksCutoff = FALSE} in
#'     \code{DESeq2::results()} by default. With DESeq2's default Cook's
#'     distance filtering, p-values of genes with an outlying sample are set to
#'     \code{NA} in the full fit, which would hide the very samples this
#'     package looks for. Pass \code{cooksCutoff} to change this.
#'   \item Runtime and memory scale with the number of samples times the cost
#'     of one fit, and the shift table has one row per feature, term and
#'     sample. Filter low-information features first and use
#'     \code{future::plan()} for parallel execution on large datasets.
#' }
#'
#' @param x A \code{\link[SummarizedExperiment]{SummarizedExperiment}}
#'   (including \code{TreeSummarizedExperiment}) with features in rows and
#'   samples in columns.
#' @param formula Model formula evaluated in \code{colData(x)}; the left-hand
#'   side is implicit (each feature is the response).
#' @param engine Engine id: \code{"lm"} (default), \code{"glm"},
#'   \code{"limma"}, \code{"voom"}, \code{"deseq2"}, or a name registered via
#'   \code{\link{register_engine}}. See \code{\link{list_engines}}. Raw counts
#'   should be analysed with \code{"deseq2"} or \code{"voom"}; normalized
#'   log-scale values with \code{"limma"} or \code{"lm"}.
#' @param assay_name Name or index of the assay to analyse. Default
#'   \code{NULL} uses the first assay.
#' @param transform Transformation applied to the assay before fitting:
#'   \code{"none"} (default), \code{"log2"}, or \code{"clr"}. The
#'   \code{deseq2} and \code{voom} engines require \code{"none"}.
#' @param pseudocount Pseudocount added by the \code{"log2"} and \code{"clr"}
#'   transforms. Default 1.
#' @param terms Character vector of model coefficient names (column names of
#'   the design matrix, e.g. \code{"conditionB"}) that enter the pooled
#'   influence scores, flags and per-term table. Default \code{NULL} selects
#'   all non-intercept terms.
#' @param shift_cutoff Positive number. A feature counts towards
#'   \code{n_features_shifted} when its absolute standardized shift exceeds
#'   this cutoff. Default 1; a size-adjusted alternative is
#'   \code{2 / sqrt(n)} for n samples.
#' @param parallel Logical, default \code{TRUE}. If \code{FALSE}, runs
#'   sequentially via \code{lapply} (useful for debugging). The parallel
#'   strategy itself is owned by the user via \code{future::plan()}.
#' @param seed Integer or \code{TRUE}, passed to
#'   \code{future.apply::future_lapply(future.seed =)}.
#' @param ... Passed to the engine (e.g. \code{family} for the \code{glm}
#'   engine, \code{cooksCutoff} or \code{fitType} for \code{deseq2}, or
#'   \code{trend} and \code{robust} for \code{limma}/\code{voom}).
#'
#' @return A \code{\linkS4class{LOOResult}} with full-sample coefficients,
#'   LOO betas/SEs, the long shift table, and per-sample influence scores.
#' @examples
#' se <- simulate_loo_data(n_features = 100, n_samples = 12)
#' res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
#' flag_influential(res)
#' @export
loo_sensitivity <- function(x, formula, engine = "lm", assay_name = NULL,
                            transform = c("none", "log2", "clr"),
                            pseudocount = 1, terms = NULL, shift_cutoff = 1,
                            parallel = TRUE, seed = TRUE, ...) {
    cl <- match.call()
    t_start <- Sys.time()
    transform <- match.arg(transform)
    engine_args <- list(...)

    # ---- argument checks --------------------------------------------------
    if (!is(x, "SummarizedExperiment"))
        stop("'x' must be a SummarizedExperiment (or a subclass such as ",
             "TreeSummarizedExperiment). Convert matrices with ",
             "SummarizedExperiment::SummarizedExperiment(assays = list(counts = m), ",
             "colData = cd), ExpressionSet objects with ",
             "as(eset, \"SummarizedExperiment\"), and phyloseq objects with ",
             "mia::convertFromPhyloseq().", call. = FALSE)
    if (missing(formula) || !inherits(formula, "formula"))
        stop("'formula' must be a model formula, e.g. ~ condition.",
             call. = FALSE)
    if ("block" %in% names(engine_args))
        stop("'block' is not supported: looOmics does not model blocking or ",
             "repeated-measures structure. Include the blocking factor as a ",
             "fixed effect in 'formula' if appropriate.", call. = FALSE)
    if (!is.character(engine) || length(engine) != 1L || is.na(engine))
        stop("'engine' must be a single string; see list_engines().",
             call. = FALSE)
    if (length(shift_cutoff) != 1L || !is.numeric(shift_cutoff) ||
        is.na(shift_cutoff) || shift_cutoff <= 0)
        stop("'shift_cutoff' must be one positive number.", call. = FALSE)
    if (length(pseudocount) != 1L || !is.numeric(pseudocount) ||
        is.na(pseudocount) || pseudocount < 0)
        stop("'pseudocount' must be one non-negative number.", call. = FALSE)

    if (is.null(colnames(x))) colnames(x) <- paste0("S", seq_len(ncol(x)))
    if (is.null(rownames(x))) rownames(x) <- paste0("feat", seq_len(nrow(x)))
    if (anyDuplicated(colnames(x)))
        stop("Sample names (colnames) must be unique.", call. = FALSE)

    mat <- as.matrix(assay(x, if (is.null(assay_name)) 1L else assay_name))
    if (!is.numeric(mat) || is.complex(mat))
        stop("The assay must contain real numeric values.", call. = FALSE)
    if (any(!is.finite(mat)))
        stop("The assay must contain only finite values; handle missing or ",
             "infinite values before analysis.", call. = FALSE)

    f <- if (length(formula) == 2L) formula else formula[-2]
    cd <- as.data.frame(SummarizedExperiment::colData(x), optional = TRUE)
    rownames(cd) <- colnames(mat)

    model_vars <- all.vars(f)
    absent <- setdiff(model_vars, names(cd))
    if (length(absent))
        stop("Model variable(s) not found in colData(x): ",
             paste(absent, collapse = ", "), ".", call. = FALSE)
    has_na <- vapply(model_vars, function(v) anyNA(cd[[v]]), logical(1))
    if (any(has_na)) {
        bad <- model_vars[has_na]
        n_bad <- sum(!stats::complete.cases(cd[, bad, drop = FALSE]))
        stop("Missing values in model variable(s) ",
             paste(bad, collapse = ", "), " (", n_bad, " sample(s) affected). ",
             "model.matrix() would silently drop these samples and the ",
             "design would no longer match the assay; remove or impute them ",
             "first, e.g. x[, complete.cases(as.data.frame(colData(x))[, c(",
             paste0("\"", bad, "\"", collapse = ", "), ")])].", call. = FALSE)
    }

    mat <- apply_transform(mat, transform, pseudocount = pseudocount)
    design <- stats::model.matrix(f, data = cd)
    if (nrow(design) != ncol(mat))
        stop("The design matrix does not match the number of samples.",
             call. = FALSE)

    # ---- working SummarizedExperiment handed to the engines ---------------
    work <- SummarizedExperiment::SummarizedExperiment(
        assays = list(abundance = mat),
        rowData = SummarizedExperiment::rowData(x),
        colData = SummarizedExperiment::colData(x))
    S4Vectors::metadata(work) <- list(looOmics = list(
        formula = paste(deparse(f), collapse = " "),
        engine = engine, transform = transform))

    # ---- full-sample fit --------------------------------------------------
    full <- do.call(run_engine, c(list(input = work, design = design,
                                       engine = engine), engine_args))
    full <- normalize_engine_fit(full, rownames(work), colnames(design))

    n <- ncol(work)
    samples <- colnames(work)
    ft <- full$colnames
    feats <- rownames(work)
    inf_terms <- .select_terms(terms, ft)

    fit_one <- function(i) {
        tryCatch({
            sub <- work[, -i]
            dsub <- design[-i, , drop = FALSE]
            if (qr(dsub)$rank < ncol(dsub))
                stop("rank-deficient design after dropping sample ", samples[i])
            fit_args <- c(list(input = sub, design = dsub, engine = engine),
                          engine_args)
            normalize_engine_fit(do.call(run_engine, fit_args), feats, ft)
        }, error = function(e) list(error = conditionMessage(e)))
    }

    loo_fits <- if (parallel) {
        future.apply::future_lapply(seq_len(n), fit_one, future.seed = seed)
    } else {
        lapply(seq_len(n), fit_one)
    }

    is_err <- vapply(loo_fits, function(f) !is.null(f$error), logical(1))
    failures <- data.frame(
        sample = samples[is_err],
        error = vapply(loo_fits[is_err], function(f) f$error, character(1)),
        stringsAsFactors = FALSE)
    ok_idx <- which(!is_err)

    # rows = feature:term
    key <- expand.grid(feature = feats, term = ft, KEEP.OUT.ATTRS = FALSE,
                       stringsAsFactors = FALSE)[, c("feature", "term")]
    key_label <- paste(key$feature, key$term, sep = "::")

    loo_betas <- loo_se <- matrix(NA_real_, nrow(key), n)
    dimnames(loo_betas) <- dimnames(loo_se) <- list(key_label, samples)
    for (i in ok_idx) {
        fi <- loo_fits[[i]]
        loo_betas[, i] <- as.vector(fi$betas[feats, ft, drop = FALSE])
        loo_se[, i] <- as.vector(fi$se[feats, ft, drop = FALSE])
    }

    full_betas <- full$betas[feats, ft, drop = FALSE]
    full_se <- full$se[feats, ft, drop = FALSE]
    full_p <- full$p[feats, ft, drop = FALSE]

    coefficients <- data.frame(
        feature = key$feature, term = key$term,
        beta = as.vector(full_betas), se = as.vector(full_se),
        p = as.vector(full_p), stringsAsFactors = FALSE)

    # ---- influence metrics (computed eagerly; see influence.R) ------------
    shifts <- build_shifts(key, key_label, samples, full_betas, full_p,
                           loo_betas, loo_se, loo_fits, ok_idx, feats, ft,
                           q_threshold = 0.05)
    influence <- build_influence(shifts, samples, inf_terms, shift_cutoff)
    influence_by_term <- build_influence_by_term(shifts, samples, inf_terms)

    methods::new("LOOResult",
        call = cl, engine = engine,
        engine_info = list(engine = engine, terms = ft),
        coefficients = coefficients,
        loo_betas = loo_betas, loo_se = loo_se,
        shifts = shifts, influence = influence, failures = failures,
        diagnostics = list(
            n_samples = n, n_features = length(feats), terms = ft,
            influence_terms = inf_terms, shift_cutoff = shift_cutoff,
            transform = transform, parallel = parallel, seed = seed,
            future_plan = paste(class(future::plan()), collapse = "/"),
            runtime = as.numeric(difftime(Sys.time(), t_start,
                                          units = "secs")),
            runtime_units = "secs", timestamp = Sys.time(),
            col_data = cd, formula = deparse(f), model_variables = model_vars,
            influence_by_term = influence_by_term),
        input_hash = digest::digest(list(mat, cd)))
}

# Ensure engine outputs carry feature/term dimnames (custom engines may omit them)
normalize_engine_fit <- function(fit, feats, ft) {
    if (is.null(fit$error)) {
        for (m in c("betas", "se", "p")) {
            mat <- fit[[m]]
            if (is.null(rownames(mat))) rownames(mat) <- feats
            if (is.null(colnames(mat))) colnames(mat) <- ft
            fit[[m]] <- mat
        }
        if (is.null(fit$colnames)) fit$colnames <- ft
    }
    fit
}
