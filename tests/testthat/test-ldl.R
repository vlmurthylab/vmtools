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

test_that("the limits are exactly those documented", {
  # low results that are still positive, a low HDL, and triglycerides at each side of the limits
  expect_equal(calcLDL.NIH(60, 40, 30), 60 / 0.948 - 40 / 0.971 - (30 / 8.56 + 30 * 20 / 2140 - 30^2 / 16100) - 9.44)
  expect_equal(calcLDL.Friedewald(60, 40, 30), 14)
  expect_identical(calcLDL.NIH(50, 45, 100), NA_real_)
  expect_false(is.na(calcLDL.NIH(200, 10, 100)))
  expect_identical(is.na(calcLDL.NIH(250, 40, c(799.9, 800, 800.1))), c(FALSE, FALSE, TRUE))
  expect_identical(is.na(calcLDL.Friedewald(250, 40, c(399.9, 400, 400.1))), c(FALSE, TRUE, TRUE))
})

# CDC publishes LDL by both equations for NHANES participants, with the lipid panel each was calculated from
# (public data, downloaded each time; LBDLDL is Friedewald, LBDLDLN NIH equation 2, whole numbers).
test_that("both match the LDL cholesterol CDC published for NHANES 2017-March 2020", {
  skip_on_cran()
  skip_if_not_installed("foreign")
  read <- function(name) {
    file <- tempfile(fileext = ".xpt")
    on.exit(unlink(file))
    url <- paste0("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/", name, ".xpt")
    ok <- tryCatch(suppressWarnings(utils::download.file(url, file, mode = "wb", quiet = TRUE)) == 0, error = function(e) FALSE)
    if (!ok) skip("NHANES couldn't be downloaded")
    foreign::read.xport(file)
  }
  d <- merge(merge(read("P_TRIGLY"), read("P_HDL"), by = "SEQN"), read("P_TCHOL"), by = "SEQN")
  expect_gt(sum(!is.na(d$LBDLDLN)), 4000)
  expect_gt(sum(d$LBXTR >= 400 & !is.na(d$LBDLDLN), na.rm = TRUE), 20)
  expect_equal(round(calcLDL.NIH(d$LBXTC, d$LBDHDD, d$LBXTR)), d$LBDLDLN)
  expect_equal(round(calcLDL.Friedewald(d$LBXTC, d$LBDHDD, d$LBXTR)), d$LBDLDL)
  # LBDLDLM is the original Martin-Hopkins with a finer table, of 360 cells: with 180, the same to 2.5 mg/dL
  original <- calcLDL.MH(d$LBXTC, d$LBDHDD, d$LBXTR)
  expect_identical(is.na(original), is.na(d$LBDLDLM))
  expect_lt(max(abs(original - d$LBDLDLM), na.rm = TRUE), 2.5)
  expect_lt(abs(stats::median(original - d$LBDLDLM, na.rm = TRUE)), 0.2)
  # the 2026 paper found the simplified one a median 0.5 lower
  difference <- stats::median(calcLDL.MH.MARS(d$LBXTC, d$LBDHDD, d$LBXTR) - d$LBDLDLM, na.rm = TRUE)
  expect_gt(difference, -0.8)
  expect_lt(difference, -0.2)
})

test_that("calcLDL.MH.MARS follows the published equation, within its limits", {
  # the worked example in the paper's supplement: VLDL 25.4, LDL 35
  expect_equal(round(100 - 40 - calcLDL.MH.MARS(100, 40, 200), 1), 25.4)
  expect_equal(round(calcLDL.MH.MARS(100, 40, 200)), 35)
  # the terms that example leaves at 0, by hand: low triglycerides with high HDL; high total cholesterol
  expect_equal(calcLDL.MH.MARS(200, 60, 100),
               200 - 60 - (28.86 + 15 / 18.13 - 67 / 5.94 - 3 / 7.37 + 66 * 67 / 2429.81 + 67 * 13 / 1132.89))
  expect_equal(calcLDL.MH.MARS(600, 30, 300), 600 - 30 - (28.86 + 415 / 18.13 + 133 / 3.11 + 27 / 9.59))
  expect_identical(is.na(calcLDL.MH.MARS(250, 40, c(399.9, 400, NA, 0))), c(FALSE, TRUE, TRUE, TRUE))
  expect_identical(calcLDL.MH.MARS(numeric(), numeric(), numeric()), numeric())
})

test_that("calcLDL.MH and calcLDL.MH.Extended use the right cell of their tables", {
  # factors from the published tables: each side of the limits of a range, and the corners
  expect_equal(calcLDL.MH(200, 50, c(100, 101)), 150 - c(100, 101) / c(4.8, 5.0))
  expect_equal(calcLDL.MH(150, c(51, 50), 45), c(99 - 45 / 3.5, 100 - 45 / 3.4))
  expect_equal(calcLDL.MH(c(270, 269), 50, c(399, 399)), c(220 - 399 / 5.9, 219 - 399 / 6.5))
  expect_equal(calcLDL.MH(120, 40, c(49, 50, 292, 293)), 80 - c(49, 50, 292, 293) / c(3.5, 4.0, 8.5, 9.5))
  expect_equal(calcLDL.MH.Extended(c(135, 285), 35, 400), c(100 - 400 / 8.7, 250 - 400 / 6.1))
  expect_equal(calcLDL.MH.Extended(285, 35, c(409.5, 410, 799)), 250 - c(409.5, 410, 799) / c(6.1, 6.0, 6.7))
  expect_equal(calcLDL.MH.Extended(134, 35, 785), 99 - 785 / 23.9)
  # the two meet at 400, with no value from both
  tg <- c(0, 1, 399, 399.9, 400, 799, 799.9, 800, NA)
  expect_identical(is.na(calcLDL.MH(300, 40, tg)), c(TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE))
  expect_identical(is.na(calcLDL.MH.Extended(300, 40, tg)), c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_identical(calcLDL.MH(c(NA, 200, 50, 60, Inf), c(40, NA, 60, 0, 40), 100), rep(NA_real_, 5))
  expect_identical(calcLDL.MH(110, 40, 390), 70 - 390 / 9.5)
  expect_identical(calcLDL.MH(60, 40, 390), NA_real_)
  expect_identical(calcLDL.MH(numeric(), numeric(), numeric()), numeric())
})

test_that("the Martin-Hopkins tables are those published", {
  # sums of the factors (times 10) by row and by column, and where each range of triglycerides starts, worked out
  # from the text of the papers' own tables (Figure 2 of 2013; eTable 1A of 2021): a mistyped, moved or swapped
  # factor changes one of them
  same <- function(table, starts, rows, columns) {
    expect_equal(table[, 1], starts)
    expect_equal(rowSums(table[, -1]) * 10, rows)
    expect_equal(colSums(table[, -1]) * 10, columns)
  }
  same(vmtools:::.mh_factors_180,
       starts = c(0, 50, 57, 62, 67, 72, 76, 80, 84, 88, 93, 97, 101, 106, 111, 116, 121, 127, 133, 139, 147,
                155, 164, 174, 186, 202, 221, 248, 293),
       rows = c(198, 222, 237, 247, 256, 263, 268, 273, 277, 281, 287, 288, 295, 298, 303, 309, 312, 318, 323,
                329, 335, 342, 348, 357, 367, 378, 393, 413, 447),
       columns = c(1718, 1599, 1508, 1439, 1382, 1318))
  same(vmtools:::.mh_factors_240,
       starts = seq(400, 790, by = 10),
       rows = c(471, 475, 473, 482, 494, 492, 505, 488, 502, 506, 505, 520, 516, 518, 516, 528, 542, 562, 543,
                536, 552, 573, 593, 568, 571, 566, 574, 574, 604, 591, 608, 578, 604, 640, 621, 639, 640, 646,
                703, 627),
       columns = c(5647, 4235, 3622, 3242, 2964, 2536))
})

test_that("each range of non-HDL cholesterol uses its own column", {
  nonhdl <- c(99, 100, 129, 130, 159, 160, 189, 190, 219, 220)
  expect_equal(calcLDL.MH(nonhdl + 50, 50, 150),
               nonhdl - 150 / c(6.5, 6.0, 6.0, 5.7, 5.7, 5.4, 5.4, 5.1, 5.1, 4.8))
  expect_equal(calcLDL.MH.Extended(nonhdl + 50, 50, 500),
               nonhdl - 500 / c(12.1, 9.2, 9.2, 8.4, 8.4, 7.5, 7.5, 7.1, 7.1, 6.2))
  # exactly 100 although 135.1 - 35.1 isn't, as computers count
  expect_equal(calcLDL.MH.Extended(seq(110, 180, by = 0.1), seq(10, 80, by = 0.1), 780), rep(100 - 780 / 12.3, 701))
})

test_that("calcLDL.MH.MARS: every term, and its limits", {
  # high triglycerides with high HDL cholesterol
  expect_equal(calcLDL.MH.MARS(300, 70, 367),
               300 - 70 - (28.86 + 115 / 18.13 + 200 / 3.11 - 13 / 7.37 - 267 * 200 / 1761.20 - 200 * 39 / 762.68))
  expect_equal(calcLDL.MH.MARS(568, 31, 300), 568 - 31 - (28.86 + 383 / 18.13 + 133 / 3.11 + 26 / 9.59))
  expect_identical(calcLDL.MH.MARS(c(200, 200, Inf, 200, NA, 50), c(200, 210, 50, 0, 40, 45), c(275, 275, 100, 100, 100, 100)),
                   rep(NA_real_, 6))
})
