test_that("backend and k are function arguments with isolated defaults", {
  for (fn in list(mpaqt_index, mpaqt_prequant, mpaqt_postquant,
                  mpaqt_quant, mpaqt_quant_bulk, mpaqt_quant_sc)) {
    expect_identical(formals(fn)$backend, "cpp")
  }
  for (fn in list(mpaqt_postquant, mpaqt_quant, mpaqt_quant_bulk, mpaqt_quant_sc)) {
    expect_identical(formals(fn)$k, 1L)
  }
  expect_true(.mpaqt_use_cpp())
  expect_false(.mpaqt_use_cpp("R"))
  expect_identical(.mpaqt_k(5), 5L)
  expect_true(.mpaqt_use_cpp())
  expect_identical(.mpaqt_k(1L), 1L)
})
test_that("invalid refit periods and backends fail before input processing", {
  for (bad in list(0, -1L, 0.5, NA, NA_integer_, Inf, 1e12, TRUE, "5", c(1,2), NULL)) {
    expect_error(mpaqt_postquant(NULL, k = bad), "positive integer")
  }
  for (bad in list("", "C++", "r", NULL, NA, c("R", "cpp"))) {
    expect_error(mpaqt_postquant(NULL, backend = bad), "backend must")
  }
})

test_that("the descriptive refit interval is accepted without changing the k interface", {
  for (fn in list(mpaqt_postquant, mpaqt_quant, mpaqt_quant_bulk, mpaqt_quant_sc)) {
    expect_true("prior_update_interval" %in% names(formals(fn)))
    expect_error(fn(index = NULL, k = 1L, prior_update_interval = 5L), "only one")
    expect_error(fn(index = NULL, prior_update_interval = 0L), "positive integer")
  }
})
