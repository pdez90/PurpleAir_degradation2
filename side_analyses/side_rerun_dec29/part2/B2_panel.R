# The main high-PM panel: threshold 35, 28 reported days of exposure, the next 7 reported days, exactly as section 2 of 06.
source("lib2.R")
d <- getc("od", c("sid", "od", "n", "nt", "nf", "nf85", "spm", "spm2", "mx", "sad", "ng", "sg", "mg", "nc1", "sc1", "nc2", "sc2", "pc2"))[od >= 7L]
d[, `:=`(pm = fifelse(n > 0, spm / n, NA_real_), sdv = fifelse(n > 1, sqrt(pmax(spm2 - spm^2 / n, 0) / (n - 1)), NA_real_), ab = fifelse(n > 0, sad / n, NA_real_), gm = fifelse(ng > 0, sg / ng, NA_real_))]
d[, ex := pmax(pm - 35, 0)]; d[, bad := fifelse(nf / nt >= .5 & ok(ex), ex, 0)]; d[, gx := fifelse(is.na(gm), 0, pmax(gm - 35, 0))]
d[, c("spm", "spm2", "sad", "sg", "ng") := NULL]
l1 <- function(x, f = NA) shift(x, 1L, fill = f); r28 <- function(x) frollsum(x, 28L, na.rm = TRUE)
d[, `:=`(tot = r28(l1(ex, 0)), mxp = frollmax(l1(mx), 28L, na.rm = TRUE), pobs = r28(l1(as.numeric(ok(pm)), 0)), bf = r28(l1(bad, 0)),
         gtot = r28(l1(gx, 0)), gmx = frollmax(l1(mg), 28L, na.rm = TRUE), gobs = r28(l1(as.numeric(ok(gm)), 0)),
         np = l1(nt), fp = l1(nf), fp85 = l1(nf85), step = od - l1(od)), by = sid]
d[, `:=`(fh = next7(nf), fh85 = next7(nf85), th = next7(nt), vh = next7(n), y = mean7(ab), fpm = mean7(pm),
         k1 = next7(nc1), s1 = next7(sc1), k2 = next7(nc2), s2 = next7(sc2), kp2 = next7(pc2)), by = sid]
d[, `:=`(spk = pmax(mxp - 35, 0), gspk = pmax(gmx - 35, 0), off = qlogis((fp + .5) / (np + 1)), off85 = qlogis((fp85 + .5) / (np + 1)), pprev = fp / np)]
p <- d[ok(step) & step == 1L & ok(off) & pobs >= 14 & ok(pm) & ok(sdv) & ok(tot) & ok(spk) & ok(fh) & ok(th) & th >= 72]; rm(d); invisible(gc())
for (v in c("tot", "gtot", "bf")) set(p, j = v, value = near0(p[[v]]))
p[, use := th > fh]; p[, use85 := th > fh85]
say("Rows ", format(p[use == TRUE, .N], big.mark = ","), ", sensors ", format(p[use == TRUE, uniqueN(sid)], big.mark = ","), " (fixed rule); ", format(p[use85 == TRUE, .N], big.mark = ","), " (sensor-specific)")
r <- fread(file.path(ROOT, "high_pm_future_degradation_combined", "high_pm_future_degradation_model_results.csv"))[analysis_group == "Global" & threshold == 35 & past_window_days == 28 & outcome_key == "future_flagged" & model_name == "joint_cumulative_spike"]
if (!nrow(r)) stop("The step 06 row to compare with was not found")
say("Step 06 has ", format(r$n_rows[1], big.mark = ","), " rows from ", format(r$n_stations[1], big.mark = ","), " sensors")
if (p[use == TRUE, .N] != r$n_rows[1] || p[use == TRUE, uniqueN(sid)] != r$n_stations[1]) stop("The panel differs from step 06")
put(p[, .(sid, od, pm, sdv, tot, spk, off, off85, pprev, fh, fh85, th, vh, y, fpm, gtot, gspk, gobs, bf, k1, s1, k2, s2, kp2, use, use85)], "panel"); say("DONE")
