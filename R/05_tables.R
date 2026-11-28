# Aggregate descriptive tables (no row-level data leave the private folder).

suppressPackageStartupMessages(library(data.table))

smd_cont <- function(a, b) {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  (mean(a) - mean(b)) / sqrt((var(a) + var(b)) / 2)
}
smd_bin <- function(a, b) {
  p1 <- mean(a, na.rm = TRUE); p0 <- mean(b, na.rm = TRUE)
  (p1 - p0) / sqrt((p1 * (1 - p1) + p0 * (1 - p0)) / 2)
}
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
mean_sd <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
med_iqr <- function(x, dig = 1) {
  q <- quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE)
  sprintf(paste0("%.", dig, "f (%.", dig, "f-%.", dig, "f)"), q[1], q[2], q[3])
}
n_pct <- function(x) sprintf("%s (%.1f)", fmt_n(sum(x == 1, na.rm = TRUE)),
                             100 * mean(x == 1, na.rm = TRUE))

baseline_table <- function(private, results) {
  rows <- list()
  for (src in c("mimic", "eicu")) {
    d <- readRDS(file.path(private, paste0(src, "_cohort.rds")))
    d[, los_days := dur / 1440]
    d[, full_doc := full2]
    d[, limit_doc := limit2]
    for (lv in levels(d$icutype)) set(d, j = paste0("it_", lv), value = as.integer(d$icutype == lv))
    for (lv in levels(d$oxy)) set(d, j = paste0("ox_", lv), value = as.integer(d$oxy == lv))
    d[, gcs_low := as.integer(gcs_cat %in% c("13-14", "3-12"))]
    d[, gcs_na := as.integer(gcs_cat == "Not recorded")]
    d[, copd_i := as.integer(!is.na(copd) & copd)]
    d[, fio_rec := as.integer(!is.na(fio))]
    d[, hours_low := round(x * 0.25 * n_sat)]
    spec <- list(
      list("Patients, n", function(s) fmt_n(nrow(s)), NULL),
      list("Age, years, mean (SD)", function(s) mean_sd(s$age), function(a, b) smd_cont(a$age, b$age)),
      list("Female sex, n (%)", function(s) n_pct(s$female), function(a, b) smd_bin(a$female, b$female)),
      list("ICU length of stay, days, median (IQR)", function(s) med_iqr(s$los_days),
           function(a, b) smd_cont(log1p(a$los_days), log1p(b$los_days))),
      list("Transfer to step-down or telemetry, n (%)", function(s) n_pct(s$intermediate),
           function(a, b) smd_bin(a$intermediate, b$intermediate)),
      list("Night transfer (22:00-06:59), n (%)", function(s) n_pct(s$night),
           function(a, b) smd_bin(a$night, b$night)),
      list("ICU type: medical, n (%)", function(s) n_pct(s$it_Medical), function(a, b) smd_bin(a$it_Medical, b$it_Medical)),
      list("ICU type: mixed medical-surgical, n (%)", function(s) n_pct(s[["it_Mixed medical-surgical"]]), function(a, b) smd_bin(a[["it_Mixed medical-surgical"]], b[["it_Mixed medical-surgical"]])),
      list("ICU type: surgical, n (%)", function(s) n_pct(s$it_Surgical), function(a, b) smd_bin(a$it_Surgical, b$it_Surgical)),
      list("ICU type: cardiac or cardiothoracic, n (%)", function(s) n_pct(s[["it_Cardiac or cardiothoracic"]]), function(a, b) smd_bin(a[["it_Cardiac or cardiothoracic"]], b[["it_Cardiac or cardiothoracic"]])),
      list("ICU type: neurological, n (%)", function(s) n_pct(s$it_Neurological), function(a, b) smd_bin(a$it_Neurological, b$it_Neurological)),
      list("Charlson comorbidity index, median (IQR)", function(s) med_iqr(s$cci, 0), function(a, b) smd_cont(a$cci, b$cci)),
      list("COPD diagnosis code, n (%)", function(s) n_pct(s$copd_i), function(a, b) smd_bin(a$copd_i, b$copd_i)),
      list("Invasive ventilation during the ICU stay, n (%)", function(s) n_pct(s$imv), function(a, b) smd_bin(a$imv, b$imv)),
      list("Vasopressor or inotrope in final 24 h, n (%)", function(s) n_pct(s$vaso), function(a, b) smd_bin(a$vaso, b$vaso)),
      list("Simplified non-respiratory SOFA, median (IQR)", function(s) med_iqr(s$sofa4, 0), function(a, b) smd_cont(a$sofa4, b$sofa4)),
      list("Last GCS <15, n (%)", function(s) n_pct(s$gcs_low), function(a, b) smd_bin(a$gcs_low, b$gcs_low)),
      list("GCS not recorded, n (%)", function(s) n_pct(s$gcs_na), function(a, b) smd_bin(a$gcs_na, b$gcs_na)),
      list("Oxygen at transfer: room air, n (%)", function(s) n_pct(s[["ox_Room air"]]), function(a, b) smd_bin(a[["ox_Room air"]], b[["ox_Room air"]])),
      list("Oxygen at transfer: nasal cannula, n (%)", function(s) n_pct(s[["ox_Nasal cannula"]]), function(a, b) smd_bin(a[["ox_Nasal cannula"]], b[["ox_Nasal cannula"]])),
      list("Oxygen at transfer: mask, high-flow or ventilatory support, n (%)", function(s) n_pct(s[["ox_Mask, high-flow or ventilatory support"]]), function(a, b) smd_bin(a[["ox_Mask, high-flow or ventilatory support"]], b[["ox_Mask, high-flow or ventilatory support"]])),
      list("Oxygen at transfer: not charted, n (%)", function(s) n_pct(s[["ox_Not charted"]]), function(a, b) smd_bin(a[["ox_Not charted"]], b[["ox_Not charted"]])),
      list("Full code without documented limitation, n (%)", function(s) n_pct(s$full_doc),
           function(a, b) smd_bin(a$full_doc, b$full_doc)),
      list("Documented treatment limitation, n (%)", function(s) n_pct(s$limit_doc),
           function(a, b) smd_bin(a$limit_doc, b$limit_doc)),
      list("Final 6 h: respiratory rate, breaths/min, mean (SD)", function(s) mean_sd(s$rr),
           function(a, b) smd_cont(a$rr, b$rr)),
      list("Final 6 h: heart rate, beats/min, mean (SD)", function(s) mean_sd(s$hr),
           function(a, b) smd_cont(a$hr, b$hr)),
      list("Final 6 h: mean arterial pressure, mmHg, mean (SD)", function(s) mean_sd(s$map),
           function(a, b) smd_cont(a$map, b$map)),
      list("Final 6 h: SpO2, %, mean (SD)", function(s) mean_sd(s$sat),
           function(a, b) smd_cont(a$sat, b$sat)),
      list("Final 6 h: lowest hourly SpO2, %, median (IQR)", function(s) med_iqr(s$min_sat),
           function(a, b) smd_cont(a$min_sat, b$min_sat)),
      list("Final 6 h: observed hourly SpO2 values, median (IQR)", function(s) med_iqr(s$n_sat, 0),
           function(a, b) smd_cont(a$n_sat, b$n_sat)),
      list("Last ICU creatinine, mg/dL, median (IQR)", function(s) med_iqr(s$cr, 2),
           function(a, b) smd_cont(log(a$cr), log(b$cr))),
      list("Last ICU platelet count, \u00d710\u2079/L, median (IQR)", function(s) med_iqr(s$plt, 0),
           function(a, b) smd_cont(log(a$plt), log(b$plt))),
      list("APACHE IVa acute physiology score, median (IQR)", function(s) med_iqr(s$aps, 0),
           function(a, b) smd_cont(a$aps, b$aps)),
      list("In-hospital death within 7 days, n (%)", function(s) n_pct(s$death7), NULL),
      list("In-hospital death within 72 h, n (%)", function(s) n_pct(s$death3), NULL),
      list("ICU readmission within 72 h, n (%)", function(s) n_pct(s$return3), NULL),
      list("Death or ICU readmission within 72 h, n (%)", function(s) n_pct(s$either3), NULL),
      list("In-hospital death before discharge, n (%)", function(s) n_pct(s$dead), NULL),
      list("Discharged to hospice, n (%)", function(s) n_pct(s$hospice), NULL),
      list("Death within 7 days in or out of hospital, n (%)", function(s) n_pct(s$death7_all), NULL))
    for (sp in spec) {
      if (src == "mimic" && grepl("APACHE", sp[[1]])) next
      if (src == "eicu" && grepl("hospice|in or out of hospital", sp[[1]])) next
      vals <- vapply(levels(d$burden), function(l) sp[[2]](d[burden == l]), character(1))
      smd <- if (is.null(sp[[3]])) "" else sprintf("%.2f", sp[[3]](d[burden == ">25%"], d[burden == "0%"]))
      rows[[length(rows) + 1]] <- data.table(source = src, characteristic = sp[[1]],
                                             g0 = vals[1], g1 = vals[2], g2 = vals[3], smd = smd)
    }
  }
  tab <- rbindlist(rows)
  fwrite(tab, file.path(results, "table1_baseline.csv"))
  tab
}

# Pathway to early death: ICU return and documented limitation among 7-day decedents
decedent_table <- function(private, results) {
  out <- list()
  for (src in c("mimic", "eicu")) {
    d <- readRDS(file.path(private, paste0(src, "_cohort.rds")))
    s <- d[death7 == 1]
    s[, returned := as.integer(!is.na(revisit) & revisit > 0 & revisit < tilldeath)]
    s[, limit_doc := limit2]
    out[[src]] <- s[, .(deaths = .N, returned_before_death = sum(returned),
                        pct_returned = 100 * mean(returned),
                        limitation_documented = sum(limit_doc), pct_limitation = 100 * mean(limit_doc),
                        median_hours_to_death = median(tilldeath / 60),
                        q1_hours = quantile(tilldeath / 60, 0.25), q3_hours = quantile(tilldeath / 60, 0.75),
                        died_within_24h = sum(tilldeath <= 1440), pct_24h = 100 * mean(tilldeath <= 1440)),
                    by = burden][order(burden)][, source := src]
  }
  tab <- rbindlist(out)
  fwrite(tab, file.path(results, "decedents.csv"))
  tab
}
