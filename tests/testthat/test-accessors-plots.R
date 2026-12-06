test_that("coef, tidy, as.data.frame accessors", {
    res <- make_sim_res()
    cf <- coef(res)
    expect_equal(nrow(cf), 30 * 2)
    expect_equal(colnames(cf), c("feature", "term", "beta", "se", "p"))

    tb <- tidy(res, what = "shifts")
    expect_s3_class(tb, "tbl_df")
    expect_equal(nrow(tb), nrow(res@shifts))

    df <- as.data.frame(res)
    expect_equal(nrow(df), nrow(res@shifts))
})

test_that("exported accessors return DataFrames", {
    res <- flag_influential(make_sim_res(), method = "topk", k = 2)
    expect_s4_class(flags(res), "DFrame")
    expect_equal(nrow(flags(res)), 12)
    expect_equal(sum(flags(res)$flagged), 2)
    expect_s4_class(shifts(res), "DFrame")
    expect_equal(nrow(shifts(res)), nrow(res@shifts))
    expect_s4_class(influenceScores(res), "DFrame")
    expect_true("max_std_shift" %in% colnames(influenceScores(res)))
    expect_s4_class(failures(res), "DFrame")
    expect_equal(nrow(failures(res)), 0)
    # flags() on a result without flags is empty rather than an error
    expect_equal(nrow(flags(make_sim_res())), 0)
})

test_that("addInfluence attaches scores to colData", {
    d <- make_sim_data()
    se <- make_se(d)
    res <- loo_sensitivity(se, ~ condition, parallel = FALSE)
    se2 <- addInfluence(se, res)
    cd <- SummarizedExperiment::colData(se2)
    expect_true(all(c("loo_max_std_shift", "loo_n_sig_flips") %in% colnames(cd)))
    expect_false("loo_flagged" %in% colnames(cd))
    expect_equal(unname(cd$loo_max_std_shift), res@influence$max_std_shift)
    res <- flag_influential(res, method = "topk", k = 1)
    se3 <- addInfluence(se, res, prefix = "inf_")
    expect_equal(sum(SummarizedExperiment::colData(se3)$inf_flagged), 1)
    expect_error(addInfluence(se[, 1:5], res), NA)
    expect_error(addInfluence(d$assay, res), "SummarizedExperiment")
    expect_error(addInfluence(se, "nope"), "LOOResult")
})

test_that("autoplot returns ggplot for each type", {
    res <- flag_influential(make_sim_res())
    p1 <- autoplot(res, type = "shift")
    p2 <- autoplot(res, type = "scree")
    expect_s3_class(p1, "ggplot")
    expect_s3_class(p2, "ggplot")
    expect_error(autoplot(res, type = "bogus"), "'arg' should be")
    expect_s3_class(plot(res), "ggplot")
})

test_that("autoplot plots the metric used for flagging and forwards ...", {
    res <- make_sim_res()
    res_n <- flag_influential(res, metric = "n_sig_flips", method = "topk", k = 2)
    p <- autoplot(res_n, type = "shift")
    expect_equal(p$labels$y, "n_sig_flips")
    expect_equal(range(p$data$score),
                 range(res@influence$n_sig_flips, na.rm = TRUE))
    p_default <- autoplot(res)
    expect_match(p_default$labels$y, "standardized shift")
    expect_s3_class(autoplot(res_n, type = "scree", size = 3), "ggplot")
    expect_s3_class(autoplot(res_n, type = "shift", alpha = 0.5), "ggplot")
})
