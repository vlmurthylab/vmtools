#' Calculate LDL cholesterol by the NIH equation
#'
#' This function calculates LDL cholesterol from the standard lipid panel by the Sampson-NIH equation
#' (equation 2), which can be used with triglycerides up to 800 mg/dL. It is less accurate with
#' triglycerides of 400 mg/dL or more. See \code{\link{calcLDL.Friedewald}} for the older equation.
#' Reference: Sampson M, et al. JAMA Cardiol 2020;5:540-548
#' DOI: 10.1001/jamacardio.2020.0013
#'
#' LDL = TC/0.948 - HDL/0.971 - (TG/8.56 + TG*(TC - HDL)/2140 - TG^2/16100) - 9.44
#' @param tc total cholesterol in mg/dL
#' @param hdl HDL cholesterol in mg/dL
#' @param tg triglycerides in mg/dL
#' @return LDL cholesterol in mg/dL as numeric value. NA when an input is missing or not positive, when
#' triglycerides are over 800 mg/dL, when HDL cholesterol isn't lower than total cholesterol, or when the
#' result wouldn't be positive
#' @keywords LDL
#' @examples
#' calcLDL.NIH(tc = 200, hdl = 50, tg = 100)
#'
#' test.dat <- expand.grid(tc = seq(150, 250, by = 50), hdl = c(40, 60), tg = c(100, 300, 500, 900))
#'
#' # NA with triglycerides of 900
#' test.dat$LDL <- calcLDL.NIH(tc = test.dat$tc, hdl = test.dat$hdl, tg = test.dat$tg)
#' @export

calcLDL.NIH <- function(tc, hdl, tg) {
  ldl <- tc / 0.948 - hdl / 0.971 - (tg / 8.56 + tg * (tc - hdl) / 2140 - tg^2 / 16100) - 9.44
  valid <- hdl > 0 & tc > hdl & tg > 0 & tg <= 800 & ldl > 0 & is.finite(ldl)
  ldl[!(valid %in% TRUE)] <- NA
  return(ldl)
}
