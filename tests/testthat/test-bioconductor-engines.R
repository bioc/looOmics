make_count_se <- function(n = 12L, g = 80L, seed = 12) {
  set.seed(seed)
  cd <- data.frame(condition = factor(rep(c("A", "B"), each = n / 2),
                                      levels = c("A", "B")))
  rownames(cd) <- paste0("S", seq_len(n))
  counts <- matrix(rnbinom(g * n, mu = 80, size = 10), g, n,
                   dimnames = list(paste0("g", seq_len(g)), rownames(cd)))
  list(counts = counts, cd = cd,
       se = SummarizedExperiment::SummarizedExperiment(
         assays = list(counts = counts),
         colData = S4Vectors::DataFrame(cd)))
}

test_that("DESeq2 requires raw integer counts", {
  skip_if_not_installed("DESeq2")
  d <- make_count_se()
  bad <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = d$counts + 0.5),
    colData = S4Vectors::DataFrame(d$cd))
  expect_error(
    loo_sensitivity(bad, ~ condition, engine = "deseq2", parallel = FALSE),
    "non-negative integer raw counts")
  expect_error(
    loo_sensitivity(d$se, ~ condition, engine = "deseq2",
                    transform = "log2", parallel = FALSE),
    "untransformed raw counts")
  res <- loo_sensitivity(d$se, ~ condition, engine = "deseq2",
                         parallel = FALSE)
  expect_s4_class(res, "LOOResult")
  expect_true("conditionB" %in% res@diagnostics$terms)
  # intercept handling is identical across engines: never in pooled scores
  expect_equal(res@diagnostics$influence_terms, "conditionB")
})

test_that("DESeq2 default does not drop p-values of outlier genes", {
  skip_if_not_installed("DESeq2")
  d <- make_count_se(n = 12L, g = 60L, seed = 5)
  counts <- d$counts
  counts[1:10, 7] <- counts[1:10, 7] * 20L + 500L
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts), colData = S4Vectors::DataFrame(d$cd))
  res <- loo_sensitivity(se, ~ condition, engine = "deseq2",
                         fitType = "mean", parallel = FALSE)
  full_p <- res@coefficients$p[res@coefficients$term == "conditionB"]
  expect_false(anyNA(full_p[1:10]))
})

test_that("DESeq2 coefficient names map to non-reference factor levels", {
  cd <- data.frame(group = factor(c("A", "B", "C"),
                                  levels = c("A", "B", "C")))
  expect_equal(looOmics:::.deseq_result_name(
    "groupB", cd, "group_B_vs_A"), "group_B_vs_A")
  expect_equal(looOmics:::.deseq_contrast("groupC", cd),
               c("group", "C", "A"))
})

test_that("limma engine returns coefficient matrices when available", {
  skip_if_not_installed("limma")
  set.seed(13)
  cd <- data.frame(condition = factor(rep(c("A", "B"), each = 6)))
  rownames(cd) <- paste0("S", seq_len(nrow(cd)))
  x <- matrix(rnorm(60L * 12L), 60L, 12L,
              dimnames = list(paste0("g", seq_len(60L)), rownames(cd)))
  x[1:10, cd$condition == "B"] <- x[1:10, cd$condition == "B"] + 1
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(logcounts = x), colData = S4Vectors::DataFrame(cd))
  res <- loo_sensitivity(se, ~ condition, engine = "limma",
                         parallel = FALSE)
  expect_s4_class(res, "LOOResult")
  expect_true(all(c("feature", "term", "beta", "p") %in%
                    names(res@coefficients)))
  # engine arguments reach eBayes()
  res_t <- loo_sensitivity(se, ~ condition, engine = "limma", trend = TRUE,
                           parallel = FALSE)
  expect_s4_class(res_t, "LOOResult")
})

test_that("limma ignores nothing: block is an error, not a silent no-op", {
  skip_if_not_installed("limma")
  d <- make_sim_data()
  expect_error(
    loo_sensitivity(make_se(d), ~ condition, engine = "limma",
                    block = d$col_data$batch, parallel = FALSE),
    "'block' is not supported")
})

test_that("voom engine runs on raw counts and rejects transforms", {
  skip_if_not_installed("limma")
  d <- make_count_se(n = 12L, g = 60L, seed = 3)
  res <- loo_sensitivity(d$se, ~ condition, engine = "voom",
                         parallel = FALSE)
  expect_s4_class(res, "LOOResult")
  expect_equal(nrow(res@failures), 0)
  expect_true("conditionB" %in% res@diagnostics$terms)
  expect_error(
    loo_sensitivity(d$se, ~ condition, engine = "voom",
                    transform = "log2", parallel = FALSE),
    "untransformed raw counts")
})