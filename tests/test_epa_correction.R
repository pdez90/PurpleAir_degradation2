source("epa_correction.R")
# Independent values from Barkjohn et al. (2022), Sensors 22:9669, Eqs. 1-3, with the Eq. 2 weight limited to 0-1.
stopifnot(all.equal(epa_us_2021(100, 50), 53.84))
p <- c(569.999, 570, 600, 610.9, 611, 1000)
rh <- rep(50, length(p))
lo <- 0.524*p - 0.0862*rh + 5.75
hi <- 0.000421*p^2 + 0.392*p + 3.44
w <- pmin(pmax(0.0244*p[2:4] - 13.9, 0), 1)     # 610.9 would give 1.006 without the limit
expected <- c(lo[1], w*hi[2:4] + (1-w)*lo[2:4], hi[5:6])
stopifnot(isTRUE(all.equal(epa_correction(p, rh), expected)),
          is.na(epa_correction(100, NA_real_)),
          is.finite(epa_correction(611, NA_real_)),
          is.na(epa_correction(NA_real_, 50)))
cat("EPA correction branch and boundary checks passed\n")
