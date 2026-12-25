#' Calculate LDL cholesterol by the Friedewald equation
#'
#' This function calculates LDL cholesterol from the standard lipid panel by the Friedewald equation, which
#' takes VLDL cholesterol as triglycerides/5 and can be used with triglycerides under 400 mg/dL. It tends to
#' be too low when LDL cholesterol is low and triglycerides are high; see \code{\link{calcLDL.NIH}} for a
#' newer equation.
#' Reference: Friedewald WT, et al. Clin Chem 1972;18:499-502
#' DOI: 10.1093/clinchem/18.6.499
#'
#' LDL = TC - HDL - TG/5
#' @param tc total cholesterol in mg/dL
#' @param hdl HDL cholesterol in mg/dL
#' @param tg triglycerides in mg/dL
#' @return LDL cholesterol in mg/dL as numeric value. NA when an input is missing or not positive, when
#' triglycerides are 400 mg/dL or more, or when the result wouldn't be positive
#' @keywords LDL
#' @examples
#' calcLDL.Friedewald(tc = 200, hdl = 50, tg = 100)
#'
#' test.dat <- expand.grid(tc = seq(150, 250, by = 50), hdl = c(40, 60), tg = c(100, 300, 500))
#'
#' # NA with triglycerides of 500
#' test.dat$LDL <- calcLDL.Friedewald(tc = test.dat$tc, hdl = test.dat$hdl, tg = test.dat$tg)
#' @export

calcLDL.Friedewald <- function(tc, hdl, tg) {
  ldl <- tc - hdl - tg / 5
  valid <- tc > 0 & hdl > 0 & tg > 0 & tg < 400 & ldl > 0 & is.finite(ldl)
  ldl[!(valid %in% TRUE)] <- NA
  return(ldl)
}
