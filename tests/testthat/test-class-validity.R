test_that("LOOResult validity catches betas/se mismatch", {
  res <- make_sim_res()
  bad <- res
  bad@loo_se <- bad@loo_se[, 1:6, drop = FALSE]
  expect_error(validObject(bad), "identical dimensions")
  # same number of columns but a different number of rows must also fail
  bad2 <- res
  bad2@loo_se <- bad2@loo_se[1:10, , drop = FALSE]
  expect_error(validObject(bad2), "identical dimensions")
})

test_that("show and summary methods run", {
  res <- make_sim_res()
  expect_invisible(show(res))
  s <- summary(res)
  expect_s3_class(s, "summary.LOOResult")
  expect_true(all(c("term", "abs_std_shift") %in% names(s)))
  expect_equal(colnames(s$abs_std_shift), c("median", "max"))
  # the intercept is not part of the summary by default
  expect_false("(Intercept)" %in% s$term)
  expect_invisible(print(s))
})
