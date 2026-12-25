#' Calculate LDL cholesterol by the extended Martin-Hopkins equation
#'
#' This function calculates LDL cholesterol from the standard lipid panel by the extended Martin-Hopkins equation,
#' which divides triglycerides by a factor from a table (the median ratio of triglycerides to VLDL cholesterol)
#' of 40 ranges of triglycerides by 6 of non-HDL cholesterol, for triglycerides of 400 to 799 mg/dL.
#' Reference: Sajja A, et al. JAMA Netw Open 2021;4:e2128817
#' DOI: 10.1001/jamanetworkopen.2021.28817
#'
#' LDL = TC - HDL - TG/factor
#' @param tc total cholesterol in mg/dL
#' @param hdl HDL cholesterol in mg/dL
#' @param tg triglycerides in mg/dL
#' @return LDL cholesterol in mg/dL as numeric value. NA when an input is missing or not positive, when
#' triglycerides are under 400 mg/dL or are 800 mg/dL or more, when HDL cholesterol isn't lower than total cholesterol, or when the
#' result wouldn't be positive
#' @keywords LDL
#' @seealso \code{\link{calcLDL.MH}} for lower triglycerides
#' @examples
#' calcLDL.MH.Extended(tc = 250, hdl = 35, tg = 500)
#' @export

calcLDL.MH.Extended <- function(tc, hdl, tg) {
  return(.ldl_mh(tc, hdl, tg, .mh_factors_240, 400, 800))
}

# eTable 1A of the paper's supplement (240 cells; CC BY): the lowest triglycerides of each range (the last one ends at 799 mg/dL),
# then the factor for non-HDL cholesterol under 100, 100-129, 130-159, 160-189, 190-219 and 220 or more
.mh_factors_240 <- matrix(c(
   400, 10.4,  8.7,  7.9,  7.3,  6.7,  6.1,
   410, 10.7,  8.9,  7.9,  7.3,  6.7,  6.0,
   420, 10.3,  8.9,  7.9,  7.4,  6.8,  6.0,
   430, 11.2,  8.9,  8.0,  7.3,  6.8,  6.0,
   440, 12.0,  9.0,  8.0,  7.5,  6.9,  6.0,
   450, 11.3,  9.3,  8.2,  7.4,  7.0,  6.0,
   460, 12.3,  9.2,  8.3,  7.7,  6.9,  6.1,
   470, 10.6,  9.3,  8.3,  7.6,  7.0,  6.0,
   480, 11.7,  9.3,  8.4,  7.6,  7.1,  6.1,
   490, 11.6,  9.6,  8.4,  7.6,  7.2,  6.2,
   500, 12.1,  9.2,  8.4,  7.5,  7.1,  6.2,
   510, 12.3,  9.9,  8.5,  7.9,  7.1,  6.3,
   520, 12.0,  9.8,  8.7,  7.7,  7.1,  6.3,
   530, 12.0,  9.8,  8.7,  7.8,  7.2,  6.3,
   540, 11.3, 10.0,  8.8,  7.8,  7.4,  6.3,
   550, 12.2, 10.2,  8.8,  8.0,  7.4,  6.2,
   560, 13.8, 10.2,  8.7,  8.1,  7.2,  6.2,
   570, 15.4, 10.4,  8.9,  8.0,  7.3,  6.2,
   580, 12.7, 10.5,  9.1,  8.3,  7.3,  6.4,
   590, 12.5, 10.5,  9.2,  8.3,  7.2,  5.9,
   600, 13.7, 10.5,  8.9,  8.2,  7.6,  6.3,
   610, 15.4, 10.5,  9.1,  8.4,  7.5,  6.4,
   620, 16.4, 11.3,  9.2,  8.5,  7.5,  6.4,
   630, 14.1, 11.6,  9.4,  8.2,  7.3,  6.2,
   640, 14.8, 11.0,  9.1,  8.1,  7.5,  6.6,
   650, 14.2, 11.0,  9.2,  8.3,  7.5,  6.4,
   660, 15.0, 10.9,  9.2,  8.3,  7.5,  6.5,
   670, 14.2, 11.0,  9.3,  8.6,  7.6,  6.7,
   680, 16.7, 11.5,  9.8,  8.3,  7.4,  6.7,
   690, 15.0, 11.6,  9.8,  8.4,  7.8,  6.5,
   700, 16.6, 11.5,  9.5,  8.5,  7.8,  6.9,
   710, 14.5, 10.9,  9.7,  8.5,  7.8,  6.4,
   720, 16.5, 11.7,  9.5,  8.5,  7.6,  6.6,
   730, 18.2, 12.2,  9.9,  8.9,  8.2,  6.6,
   740, 17.5, 11.7,  9.9,  8.5,  7.9,  6.6,
   750, 17.5, 12.9, 10.2,  8.8,  8.1,  6.4,
   760, 19.2, 11.4,  9.9,  8.7,  8.3,  6.5,
   770, 17.3, 13.4, 10.4,  8.6,  8.2,  6.7,
   780, 23.9, 12.3, 10.4,  9.1,  7.9,  6.7,
   790, 15.6, 13.0, 10.7,  8.7,  8.0,  6.7
), ncol = 7, byrow = TRUE)
