#' Calculate LDL cholesterol by the simplified (table-free) Martin-Hopkins equation
#'
#' This function calculates LDL cholesterol from the standard lipid panel by the 2026 Martin-Hopkins equation,
#' which estimates VLDL cholesterol by multivariate adaptive regression splines (MARS) in place of the original
#' method's table of factors. It was developed with triglycerides under 400 mg/dL.
#' Reference: Park J, et al. JAMA Cardiol 2026;11:847-856
#' DOI: 10.1001/jamacardio.2026.2314
#'
#' LDL = TC - HDL - VLDL, where with h(x) = x when x is positive and 0 otherwise,
#' VLDL = 28.86 - h(185 - TC)/12.67 + h(TC - 185)/18.13 - h(167 - TG)/5.94 + h(TG - 167)/3.11 +
#' h(57 - HDL)/9.59 - h(HDL - 57)/7.37 + h(266 - TC)*h(167 - TG)/2429.81 - h(567 - TC)*h(TG - 167)/1761.20 +
#' h(167 - TG)*h(HDL - 47)/1132.89 - h(TG - 167)*h(HDL - 31)/762.68
#' @param tc total cholesterol in mg/dL
#' @param hdl HDL cholesterol in mg/dL
#' @param tg triglycerides in mg/dL
#' @return LDL cholesterol in mg/dL as numeric value. NA when an input is missing or not positive, when
#' triglycerides are 400 mg/dL or more, when HDL cholesterol isn't lower than total cholesterol, or when the
#' result wouldn't be positive
#' @keywords LDL
#' @seealso \code{\link{calcLDL.NIH}}, \code{\link{calcLDL.Friedewald}}
#' @examples
#' # the paper's own example: 35 mg/dL
#' calcLDL.MH.MARS(tc = 100, hdl = 40, tg = 200)
#' @export

calcLDL.MH.MARS <- function(tc, hdl, tg) {
  h <- function(x) pmax(x, 0)
  vldl <- 28.86 -
    h(185 - tc) / 12.67 + h(tc - 185) / 18.13 -
    h(167 - tg) / 5.94 + h(tg - 167) / 3.11 +
    h(57 - hdl) / 9.59 - h(hdl - 57) / 7.37 +
    h(266 - tc) * h(167 - tg) / 2429.81 - h(567 - tc) * h(tg - 167) / 1761.20 +
    h(167 - tg) * h(hdl - 47) / 1132.89 - h(tg - 167) * h(hdl - 31) / 762.68
  ldl <- tc - hdl - vldl
  valid <- hdl > 0 & tc > hdl & tg > 0 & tg < 400 & ldl > 0 & is.finite(ldl)
  ldl[!(valid %in% TRUE)] <- NA
  return(ldl)
}
