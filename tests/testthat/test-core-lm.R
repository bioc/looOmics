test_that("LOO betas match a manual lm loop exactly", {
  d <- make_sim_data()
  res <- loo_sensitivity(make_se(d), ~ condition, parallel = FALSE)
  # Manual oracle for feature g1, term conditionB, left-out S01
  i <- 1; g <- "g1"
  dat <- data.frame(y = d$assay[g, -i],
                    cond = droplevels(d$col_data$condition[-i]))
  manual <- coef(lm(y ~ cond, data = dat))
  got <- res@loo_betas[paste(g, "conditionB", sep = "::"), "S01"]
  expect_equal(unname(manual[["condB"]]), unname(got), tolerance = 1e-10)
  
  # Across all samples for one feature
  manual_all <- vapply(seq_len(12), function(i) {
    dat <- data.frame(y = d$assay[g, -i],
                      cond = droplevels(d$col_data$condition[-i]))
    unname(coef(lm(y ~ cond, data = dat))["condB"])
  }, numeric(1))
  expect_equal(unname(manual_all), unname(res@loo_betas[paste(g, "conditionB", sep = "::"), ]),
               tolerance = 1e-10)
})

test_that("full-sample coefficients match lm directly", {
  d <- make_sim_data()
  res <- loo_sensitivity(make_se(d), ~ condition, parallel = FALSE)
  dat <- data.frame(y = d$assay["g1", ], cond = d$col_data$condition)
  fit <- lm(y ~ cond, data = dat)
  cf <- coef(summary(fit))
  row <- res@coefficients[res@coefficients$feature == "g1" &
                            res@coefficients$term == "conditionB", ]
  expect_equal(row$beta, unname(cf["condB", "Estimate"]), tolerance = 1e-10)
})

test_that("planted influential sample S07 tops the influence score", {
  res <- make_sim_res()
  top <- res@influence$sample[which.max(res@influence$max_std_shift)]
  expect_equal(top, "S07")
})

test_that("unknown engine errors informatively", {
  d <- make_sim_data()
  expect_error(loo_sensitivity(make_se(d), ~ condition, engine = "nope"),
               "Unknown engine")
})

test_that("glm engine matches manual LOO glm fits", {
  d <- make_sim_data()
  res <- loo_sensitivity(make_se(d), ~ condition, engine = "glm", parallel = FALSE)
  i <- 3; g <- "g2"
  dat <- data.frame(y = d$assay[g, -i],
                    cond = droplevels(d$col_data$condition[-i]))
  manual <- coef(glm(y ~ cond, data = dat))
  got <- res@loo_betas[paste(g, "conditionB", sep = "::"), "S03"]
  expect_equal(unname(manual[["condB"]]), unname(got), tolerance = 1e-8)
})

test_that("custom engine registration works", {
  my_engine <- function(input, design, contrast = NULL, ...) {
    # trivial random engine used to exercise the registry
    g <- nrow(input)
    p <- ncol(design)
    m <- matrix(rnorm(g * p), g, p, dimnames = list(rownames(input),
                                                    colnames(design)))
    list(betas = m, se = abs(m) + 1, p = matrix(0.1, g, p))
  }
  register_engine("toy", my_engine)
  on.exit(unregister_engine("toy"), add = TRUE)
  expect_true("toy" %in% list_engines())
  d <- make_sim_data()
  res <- loo_sensitivity(make_se(d), ~ condition, engine = "toy", parallel = FALSE)
  expect_equal(res@engine, "toy")
  expect_equal(nrow(res@coefficients), 30 * 2)
})

test_that("glm engine is family-aware: gaussian uses t-based inference", {
  d <- make_sim_data()
  res_glm <- loo_sensitivity(make_se(d), ~ condition, engine = "glm", parallel = FALSE)
  res_lm <- loo_sensitivity(make_se(d), ~ condition, parallel = FALSE)
  # Gaussian glm p-values must match the lm engine (t-based, estimated dispersion)
  expect_equal(res_glm@coefficients$p, res_lm@coefficients$p, tolerance = 1e-8)
  expect_equal(res_glm@coefficients$se, res_lm@coefficients$se, tolerance = 1e-8)
})

test_that("glm engine: binomial uses fixed dispersion and z-based inference", {
  set.seed(7)
  # The binomial family models binary 0/1 outcomes (or counts with
  # weights) - not fractional values, which would trigger
  # "non-integer #successes" warnings. Simulate true binary responses
  # with a group-dependent success probability.
  grp <- factor(rep(c("A", "B"), each = 4))
  cd <- data.frame(condition = grp, row.names = sprintf("S%02d", 1:8))
  p <- ifelse(grp == "B", 0.85, 0.25)
  a <- matrix(rbinom(5 * 8, size = 1, prob = p), 5, 8,
              dimnames = list(paste0("b", 1:5), rownames(cd)))
  se <- make_se(list(assay = a, col_data = cd))
  res <- loo_sensitivity(se, ~ condition, engine = "glm",
                         family = binomial(), parallel = FALSE)
  # compare full-sample fit against stats::glm directly
  dat <- data.frame(y = a["b1", ], cond = cd$condition)
  m <- summary(glm(y ~ cond, data = dat, family = binomial()))
  row <- res@coefficients[res@coefficients$feature == "b1" &
                            res@coefficients$term == "conditionB", ]
  expect_equal(row$beta, unname(m$coefficients["condB", "Estimate"]),
               tolerance = 1e-6)
  expect_equal(row$p, unname(m$coefficients["condB", "Pr(>|z|)"]),
               tolerance = 1e-4)
})

test_that("engine registry validates names and can be cleaned up", {
  fit <- function(input, design, contrast = NULL, ...) NULL
  expect_error(register_engine("lm", fit), "built-in")
  expect_error(register_engine("x", "not a function"), "function")
  expect_error(unregister_engine("never_registered"), "not a registered")
  register_engine("tmp_engine", fit)
  expect_true("tmp_engine" %in% list_engines())
  expect_identical(unregister_engine("tmp_engine"), "tmp_engine")
  expect_false("tmp_engine" %in% list_engines())
  expect_true(all(c("lm", "glm", "limma", "voom", "deseq2") %in%
                  list_engines()))
})

test_that("non-SummarizedExperiment input gets an informative error", {
  d <- make_sim_data()
  expect_error(loo_sensitivity(d$assay, ~ condition), "SummarizedExperiment")
})

test_that("missing values in model covariates are rejected up front", {
  d <- make_sim_data()
  d$col_data$condition[3] <- NA
  expect_error(loo_sensitivity(make_se(d), ~ condition, parallel = FALSE),
               "Missing values in model variable")
  d <- make_sim_data()
  expect_error(loo_sensitivity(make_se(d), ~ not_a_column, parallel = FALSE),
               "not found in colData")
  # NA in a variable that is NOT in the model is fine
  d$col_data$depth[2] <- NA
  expect_s4_class(loo_sensitivity(make_se(d), ~ condition, parallel = FALSE),
                  "LOOResult")
})

test_that("non-finite assay values are rejected", {
  d <- make_sim_data()
  d$assay[1, 1] <- NA
  expect_error(loo_sensitivity(make_se(d), ~ condition, parallel = FALSE),
               "finite")
  d$assay[1, 1] <- Inf
  expect_error(loo_sensitivity(make_se(d), ~ condition, parallel = FALSE),
               "finite")
})

test_that("block is rejected rather than silently ignored", {
  d <- make_sim_data()
  expect_error(loo_sensitivity(make_se(d), ~ condition, block = d$col_data$batch,
                               parallel = FALSE),
               "'block' is not supported")
})

test_that("assay_name selects the assay and TreeSummarizedExperiment works", {
  d <- make_sim_data()
  se <- make_se(d, assay_name = "logcounts")
  r1 <- loo_sensitivity(se, ~ condition, assay_name = "logcounts",
                        parallel = FALSE)
  r2 <- loo_sensitivity(make_se(d), ~ condition, parallel = FALSE)
  expect_equal(r1@coefficients, r2@coefficients)
  skip_if_not_installed("TreeSummarizedExperiment")
  tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
    assays = list(counts = d$assay),
    colData = S4Vectors::DataFrame(d$col_data))
  r3 <- loo_sensitivity(tse, ~ condition, parallel = FALSE)
  expect_equal(r3@coefficients, r2@coefficients)
})

test_that("transforms work and are validated", {
  d <- make_sim_data()
  d$assay <- abs(d$assay)
  r <- loo_sensitivity(make_se(d), ~ condition, transform = "log2",
                       parallel = FALSE)
  manual <- loo_sensitivity(
    make_se(list(assay = log2(d$assay + 1), col_data = d$col_data)),
    ~ condition, parallel = FALSE)
  expect_equal(r@coefficients, manual@coefficients)
  expect_error(loo_sensitivity(make_se(d), ~ condition, transform = "bogus"),
               "should be one of")
  expect_error(looOmics:::apply_transform(d$assay, "bogus"),
               "Unknown transform")
})

test_that("CLR centers each sample across features and keeps orientation", {
  a <- matrix(c(10, 100, 1000, 20, 200, 2000), nrow = 3,
              dimnames = list(c("f1", "f2", "f3"), c("s1", "s2")))
  out <- looOmics:::apply_transform(a, "clr")
  expect_identical(dim(out), dim(a))
  expect_equal(colMeans(out), c(s1 = 0, s2 = 0))
  logs <- log(a + 1)
  expect_equal(out["f1", "s1"], logs["f1", "s1"] - mean(logs[, "s1"]))
})

test_that("pseudocount is applied exactly once", {
  a <- matrix(c(0, 4, 0, 4), nrow = 2,
              dimnames = list(c("f1", "f2"), c("s1", "s2")))
  out <- looOmics:::apply_transform(a, "clr", pseudocount = 1)
  expect_equal(out["f1", "s1"], 0 - mean(c(0, log(5))))
})

test_that("runtime diagnostic is an elapsed time, not a timestamp", {
  res <- make_sim_res()
  expect_true(is.numeric(res@diagnostics$runtime))
  expect_true(res@diagnostics$runtime >= 0)
  expect_s3_class(res@diagnostics$timestamp, "POSIXct")
})
