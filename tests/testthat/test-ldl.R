test_that("calcLDL.NIH follows the published equation", {
  # Each term worked out separately: TC 200, HDL 50, TG 100, then TC 200, HDL 40, TG 500 (all mg/dL)
  expect_equal(calcLDL.NIH(200, 50, 100), 210.9705 - 51.4933 - (11.6822 + 7.0093 - 0.6211) - 9.44, tolerance = 1e-5)
  expect_equal(calcLDL.NIH(200, 40, 500), 210.9705 - 41.1946 - (58.4112 + 37.3832 - 15.5280) - 9.44, tolerance = 1e-5)
})

test_that("calcLDL.NIH is vectorized, with one value used for all", {
  expect_equal(calcLDL.NIH(200, c(50, 40), c(100, 500)), c(calcLDL.NIH(200, 50, 100), calcLDL.NIH(200, 40, 500)))
  # whole numbers stored as integers give the same
  expect_equal(calcLDL.NIH(200L, 40L, 500L), calcLDL.NIH(200, 40, 500))
  expect_identical(calcLDL.NIH(numeric(), numeric(), numeric()), numeric())
})

test_that("calcLDL.NIH is NA outside the equation's limits", {
  expect_false(is.na(calcLDL.NIH(200, 40, 800)))
  expect_identical(calcLDL.NIH(200, 40, 801), NA_real_)
  expect_true(all(is.na(calcLDL.NIH(c(NA, 200, 200, 0, 200, 200, 40), c(40, NA, 40, 40, 0, 40, 40), c(100, 100, NA, 100, 100, 0, 100)))))
  # an LDL that would be negative
  expect_identical(calcLDL.NIH(60, 50, 700), NA_real_)
})

test_that("calcLDL.Friedewald follows the published equation, within its limits", {
  expect_equal(calcLDL.Friedewald(200, c(50, 40), c(100, 300)), c(130, 100))
  expect_equal(calcLDL.Friedewald(200L, 50L, 100L), 130)
  expect_false(is.na(calcLDL.Friedewald(200, 40, 399)))
  expect_identical(calcLDL.Friedewald(200, 40, 400), NA_real_)
  expect_true(all(is.na(calcLDL.Friedewald(c(NA, 200, 200, 0, 200, 200, 60), c(40, NA, 40, 40, 0, 40, 40), c(100, 100, NA, 100, 100, 0, 100)))))
  expect_identical(calcLDL.Friedewald(numeric(), numeric(), numeric()), numeric())
})

test_that("an infinite input gives NA", {
  expect_identical(calcLDL.NIH(Inf, 50, 100), NA_real_)
  expect_identical(calcLDL.Friedewald(Inf, 50, 100), NA_real_)
})
