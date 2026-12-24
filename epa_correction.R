# U.S. EPA correction for PurpleAir PM2.5 (cf_1, mean of channels A and B), for normal and extreme concentrations.
#   cf_1 < 570 ug/m3:        0.524 * cf_1 - 0.0862 * RH + 5.75            (Barkjohn et al. 2021, AMT 14:4617; Eq. 1 of 2022)
#   570 <= cf_1 < 611:       w * Eq.3 + (1 - w) * Eq.1, w = 0.0244 * cf_1 - 13.9   (Barkjohn et al. 2022, Sensors 22:9669, Eq. 2)
#   cf_1 >= 611:             4.21e-4 * cf_1^2 + 0.392 * cf_1 + 3.44        (Barkjohn et al. 2022, Eq. 3)
# epa_us_2021() is the US-wide equation alone: Eq. 3 of the paper, used for the calibration by sensor age and Figure 3 (S11).
# epa_correction() adds the extreme-concentration part of 2022; S14 and S15 use it, and S08 reports both.
epa_us_2021 <- function(pa, rh) 0.524 * pa - 0.0862 * rh + 5.75
epa_correction <- function(pa, rh) {
  lo <- epa_us_2021(pa, rh)
  hi <- 4.21e-4 * pa^2 + 0.392 * pa + 3.44
  w  <- pmin(pmax(0.0244 * pa - 13.9, 0), 1)
  ifelse(pa < 570, lo, ifelse(pa >= 611, hi, w * hi + (1 - w) * lo))
}
