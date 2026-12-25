#' Calculate LDL cholesterol by the Martin-Hopkins equation
#'
#' This function calculates LDL cholesterol from the standard lipid panel by the original Martin-Hopkins equation,
#' which divides triglycerides by a factor from a table (the median ratio of triglycerides to VLDL cholesterol)
#' of 29 ranges of triglycerides by 6 of non-HDL cholesterol, for triglycerides under 400 mg/dL.
#' Reference: Martin SS, et al. JAMA 2013;310:2061-2068
#' DOI: 10.1001/jama.2013.280532
#'
#' LDL = TC - HDL - TG/factor
#' @param tc total cholesterol in mg/dL
#' @param hdl HDL cholesterol in mg/dL
#' @param tg triglycerides in mg/dL
#' @return LDL cholesterol in mg/dL as numeric value. NA when an input is missing or not positive, when
#' triglycerides are 400 mg/dL or more, when HDL cholesterol isn't lower than total cholesterol, or when the
#' result wouldn't be positive
#' @keywords LDL
#' @seealso \code{\link{calcLDL.MH.Extended}} for higher triglycerides, \code{\link{calcLDL.MH.MARS}} for the equation
#' without a table
#' @examples
#' calcLDL.MH(tc = 200, hdl = 50, tg = 100)
#' @export

calcLDL.MH <- function(tc, hdl, tg) {
  return(.ldl_mh(tc, hdl, tg, .mh_factors_180, 0, 400))
}

# Figure 2 of the paper (180 cells; the last row, for triglycerides of 400 mg/dL or more, isn't used): the lowest
# triglycerides of each range (the last one ends at 399 mg/dL),
# then the factor for non-HDL cholesterol under 100, 100-129, 130-159, 160-189, 190-219 and 220 or more
.mh_factors_180 <- matrix(c(
     0,  3.5,  3.4,  3.3,  3.3,  3.2,  3.1,
    50,  4.0,  3.9,  3.7,  3.6,  3.6,  3.4,
    57,  4.3,  4.1,  4.0,  3.9,  3.8,  3.6,
    62,  4.5,  4.3,  4.1,  4.0,  3.9,  3.9,
    67,  4.7,  4.4,  4.3,  4.2,  4.1,  3.9,
    72,  4.8,  4.6,  4.4,  4.2,  4.2,  4.1,
    76,  4.9,  4.6,  4.5,  4.3,  4.3,  4.2,
    80,  5.0,  4.8,  4.6,  4.4,  4.3,  4.2,
    84,  5.1,  4.8,  4.6,  4.5,  4.4,  4.3,
    88,  5.2,  4.9,  4.7,  4.6,  4.4,  4.3,
    93,  5.3,  5.0,  4.8,  4.7,  4.5,  4.4,
    97,  5.4,  5.1,  4.8,  4.7,  4.5,  4.3,
   101,  5.5,  5.2,  5.0,  4.7,  4.6,  4.5,
   106,  5.6,  5.3,  5.0,  4.8,  4.6,  4.5,
   111,  5.7,  5.4,  5.1,  4.9,  4.7,  4.5,
   116,  5.8,  5.5,  5.2,  5.0,  4.8,  4.6,
   121,  6.0,  5.5,  5.3,  5.0,  4.8,  4.6,
   127,  6.1,  5.7,  5.3,  5.1,  4.9,  4.7,
   133,  6.2,  5.8,  5.4,  5.2,  5.0,  4.7,
   139,  6.3,  5.9,  5.6,  5.3,  5.0,  4.8,
   147,  6.5,  6.0,  5.7,  5.4,  5.1,  4.8,
   155,  6.7,  6.2,  5.8,  5.4,  5.2,  4.9,
   164,  6.8,  6.3,  5.9,  5.5,  5.3,  5.0,
   174,  7.0,  6.5,  6.0,  5.7,  5.4,  5.1,
   186,  7.3,  6.7,  6.2,  5.8,  5.5,  5.2,
   202,  7.6,  6.9,  6.4,  6.0,  5.6,  5.3,
   221,  8.0,  7.2,  6.6,  6.2,  5.9,  5.4,
   248,  8.5,  7.6,  7.0,  6.5,  6.1,  5.6,
   293,  9.5,  8.3,  7.5,  7.0,  6.5,  5.9
), ncol = 7, byrow = TRUE)

# LDL by the Martin-Hopkins equations: triglycerides divided by the factor in
# the table (above) for that triglycerides and non-HDL cholesterol, NA outside
# the table's triglycerides (lowest <= tg < end; always over 0)
.ldl_mh <- function(tc, hdl, tg, factors, lowest, end) {
  # rounded so that 135.1 - 35.1 is 100, not just under it
  nonhdl <- round(tc - hdl, 6)
  valid <- hdl > 0 & nonhdl > 0 & is.finite(nonhdl) & tg > 0 & tg >= lowest & tg < end
  ok <- which(valid)
  nonhdl <- rep_len(nonhdl, length(valid))[ok]
  tg <- rep_len(tg, length(valid))[ok]
  factor <- factors[cbind(findInterval(tg, factors[, 1]), 1 + findInterval(nonhdl, c(0, 100, 130, 160, 190, 220)))]
  result <- nonhdl - tg / factor
  ldl <- rep(NA_real_, length(valid))
  ldl[ok] <- ifelse(result > 0, result, NA)
  return(ldl)
}
