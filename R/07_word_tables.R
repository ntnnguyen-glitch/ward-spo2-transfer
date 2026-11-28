# Word tables built with flextable from the aggregate csv files.

suppressPackageStartupMessages({
  library(data.table)
  library(flextable)
  library(officer)
})

tab_font <- "Times New Roman"
f_or <- function(or, lo, hi) ifelse(is.na(or) | is.na(lo), "1 (reference)", sprintf("%.2f (%.2f-%.2f)", or, lo, hi))
f_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
f_pct <- function(r, lo = NULL, hi = NULL) {
  if (is.null(lo)) sprintf("%.2f", 100 * r) else sprintf("%.2f (%.2f-%.2f)", 100 * r, 100 * lo, 100 * hi)
}
f_n <- function(x) formatC(x, format = "d", big.mark = ",")

three_line <- function(ft, size = 8) {
  ft <- font(ft, fontname = tab_font, part = "all")
  ft <- fontsize(ft, size = size, part = "all")
  ft <- border_remove(ft)
  b <- fp_border(color = "black", width = 0.75)
  ft <- hline_top(ft, border = b, part = "header")
  ft <- hline_bottom(ft, border = b, part = "header")
  ft <- hline_bottom(ft, border = b, part = "body")
  ft <- padding(ft, padding.top = 1, padding.bottom = 1, part = "all")
  ft <- valign(ft, valign = "center", part = "all")
  ft <- align(ft, j = 1, align = "left", part = "all")
  ft
}

table1_flex <- function(results) {
  t1 <- fread(file.path(results, "table1_baseline.csv"))
  m <- t1[source == "mimic"]; e <- t1[source == "eicu"]
  keys <- unique(t1$characteristic)
  get <- function(d, k, col) {
    v <- d[characteristic == k][[col]]
    if (!length(v) || is.na(v[1]) || identical(as.character(v[1]), "")) return("-")
    if (col == "smd") sprintf("%.2f", as.numeric(v[1])) else as.character(v[1])
  }
  df <- data.frame(Characteristic = keys,
                   m0 = sapply(keys, get, d = m, col = "g0"), m1 = sapply(keys, get, d = m, col = "g1"),
                   m2 = sapply(keys, get, d = m, col = "g2"), ms = sapply(keys, get, d = m, col = "smd"),
                   e0 = sapply(keys, get, d = e, col = "g0"), e1 = sapply(keys, get, d = e, col = "g1"),
                   e2 = sapply(keys, get, d = e, col = "g2"), es = sapply(keys, get, d = e, col = "smd"),
                   stringsAsFactors = FALSE, row.names = NULL)
  df$Characteristic <- sub("SpO2", "SpO\u2082", sub("FiO2", "FiO\u2082", df$Characteristic))
  ft <- flextable(df)
  ft <- set_header_labels(ft, Characteristic = "Characteristic", m0 = "0%", m1 = ">0% to 25%", m2 = ">25%",
                          ms = "SMD", e0 = "0%", e1 = ">0% to 25%", e2 = ">25%", es = "SMD")
  ft <- add_header_row(ft, values = c("", "MIMIC-IV", "eICU-CRD"), colwidths = c(1, 4, 4))
  ft <- three_line(ft, 6.5)
  ft <- hline(ft, i = 1, j = 2:9, border = fp_border(width = 0.5), part = "header")
  ft <- align(ft, j = 2:9, align = "center", part = "all")
  ft <- width(ft, j = 1, width = 1.55)
  ft <- width(ft, j = c(2:4, 6:8), width = 0.69)
  ft <- width(ft, j = c(5, 9), width = 0.42)
  ft <- padding(ft, padding.left = 2, padding.right = 2, part = "all")
  ft
}

lvl_lab <- c("0%" = "  0%", ">0-25%" = "  >0% to 25%", ">25%" = "  >25%")
db_lab <- c(mimic = "MIMIC-IV", eicu = "eICU-CRD")
blank_row <- function(a, k) { x <- as.list(c(a, rep("", k))); names(x) <- letters[1:(k + 1)]; as.data.frame(x) }

table2_flex <- function(results) {
  m <- fread(file.path(results, "models.csv"))
  c1 <- fread(file.path(results, "categories_model1.csv")); c2 <- fread(file.path(results, "categories.csv"))
  c3 <- fread(file.path(results, "categories_model3.csv"))
  rows <- list()
  for (src in c("mimic", "eicu")) {
    rows[[length(rows) + 1]] <- blank_row(db_lab[src], 5)
    g <- function(an) m[source == src & analysis == an & outcome == "death7"]
    r1 <- g("Unadjusted"); r2 <- g("Primary (adjusted)"); r3 <- g("Model 3 (extended adjustment)")
    rows[[length(rows) + 1]] <- data.frame(a = "Per 25-percentage-point increase",
      b = sprintf("%s/%s (%.1f)", f_n(r2$events), f_n(r2$N), 100 * r2$events / r2$N),
      c = f_or(r1$OR, r1$lo, r1$hi), d = f_or(r2$OR, r2$lo, r2$hi), e = f_or(r3$OR, r3$lo, r3$hi),
      f = sprintf("%.2f vs %.2f", 100 * r2$risk0, 100 * r2$risk25))
    rows[[length(rows) + 1]] <- blank_row("Burden category", 5)
    for (lv in c("0%", ">0-25%", ">25%")) {
      k1 <- c1[source == src & level == lv]; k2 <- c2[source == src & level == lv]; k3 <- c3[source == src & level == lv]
      rows[[length(rows) + 1]] <- data.frame(a = lvl_lab[lv],
        b = sprintf("%s/%s (%.1f)", f_n(k2$events), f_n(k2$n), 100 * k2$events / k2$n),
        c = f_or(k1$OR, k1$lo, k1$hi), d = f_or(k2$OR, k2$lo, k2$hi), e = f_or(k3$OR, k3$lo, k3$hi),
        f = f_pct(k2$risk, k2$risk_lo, k2$risk_hi))
    }
    rows[[length(rows) + 1]] <- data.frame(a = "  P for trend", b = "", c = f_p(c1[source == src]$p_trend[1]),
      d = f_p(c2[source == src]$p_trend[1]), e = f_p(c3[source == src]$p_trend[1]), f = "")
  }
  df <- do.call(rbind, rows)
  ft <- flextable(df)
  ft <- set_header_labels(ft, a = "Exposure", b = "Deaths/patients (%)", c = "Model 1, OR (95% CI)",
                          d = "Model 2 (primary), OR (95% CI)", e = "Model 3, OR (95% CI)",
                          f = "Standardised risk, % (Model 2)")
  ft <- three_line(ft, 8)
  ft <- bold(ft, i = which(df$a %in% db_lab), part = "body")
  ft <- italic(ft, i = which(df$a %in% c("Per 25-percentage-point increase", "Burden category")), part = "body")
  ft <- align(ft, j = 2:6, align = "center", part = "all")
  ft <- width(ft, j = 1, width = 1.75); ft <- width(ft, j = 2, width = 1.0); ft <- width(ft, j = 3:5, width = 1.05)
  ft <- width(ft, j = 6, width = 1.1)
  ft
}

table3_flex <- function(results) {
  m <- fread(file.path(results, "models.csv"))
  cf <- fread(file.path(results, "categories_full_code.csv")); cl <- fread(file.path(results, "categories_limitation.csv"))
  sg <- fread(file.path(results, "subgroups.csv"))[subgroup == "Code status"]
  rows <- list()
  for (src in c("mimic", "eicu")) {
    rows[[length(rows) + 1]] <- blank_row(paste0(db_lab[src], " (P for interaction ", f_p(sg[source == src]$p_interaction[1]), ")"), 5)
    for (grp in c("Full code without limitation", "Documented treatment limitation")) {
      r <- m[source == src & analysis == grp & outcome == "death7"]
      k <- if (grp == "Full code without limitation") cf[source == src] else cl[source == src]
      lab <- c("Full code without limitation" = "Full code, no documented limitation",
               "Documented treatment limitation" = "Documented treatment limitation")[grp]
      rows[[length(rows) + 1]] <- data.frame(a = lab, b = sprintf("%s/%s (%.1f)", f_n(r$events), f_n(r$N), 100 * r$events / r$N),
        c = f_or(r$OR, r$lo, r$hi), d = "", e = "", f = "")
      for (lv in c("0%", ">0-25%", ">25%")) {
        x <- k[level == lv]
        rows[[length(rows) + 1]] <- data.frame(a = lvl_lab[lv], b = sprintf("%s/%s (%.1f)", f_n(x$events), f_n(x$n), 100 * x$events / x$n),
          c = "", d = f_or(x$OR, x$lo, x$hi), e = f_pct(x$risk, x$risk_lo, x$risk_hi),
          f = if (lv == "0%") "0 (reference)" else sprintf("%.2f (%.2f to %.2f)", 100 * x$rd, 100 * x$rd_lo, 100 * x$rd_hi))
      }
    }
  }
  df <- do.call(rbind, rows)
  ft <- flextable(df)
  ft <- set_header_labels(ft, a = "Code status and burden", b = "Deaths/patients (%)", c = "OR per 25 points (95% CI)",
                          d = "OR vs 0% (95% CI)", e = "Standardised risk, % (95% CI)",
                          f = "Risk difference vs 0%, percentage points (95% CI)")
  ft <- three_line(ft, 8)
  ft <- bold(ft, i = grep("^MIMIC|^eICU", df$a), part = "body")
  ft <- italic(ft, i = which(df$a %in% c("Full code, no documented limitation", "Documented treatment limitation")), part = "body")
  ft <- align(ft, j = 2:6, align = "center", part = "all")
  ft <- width(ft, j = 1, width = 1.85); ft <- width(ft, j = 2, width = 1.0); ft <- width(ft, j = 3:4, width = 1.0)
  ft <- width(ft, j = 5, width = 1.05); ft <- width(ft, j = 6, width = 1.1)
  ft
}

table4_secondary_flex <- function(results) {
  m <- fread(file.path(results, "models.csv"))[analysis == "Secondary"]
  cr <- fread(file.path(results, "competing_risk.csv"))
  lab <- c(death3 = "In-hospital death within 72 h", dead = "In-hospital death before discharge",
           return3 = "ICU readmission within 72 h", either3 = "Death or ICU readmission within 72 h")
  rows <- list()
  for (src in c("mimic", "eicu")) {
    rows[[length(rows) + 1]] <- blank_row(db_lab[src], 4)
    for (y in names(lab)) {
      r <- m[source == src & outcome == y]
      rows[[length(rows) + 1]] <- data.frame(a = paste0("  ", lab[y]), b = sprintf("%s (%.1f)", f_n(r$events), 100 * r$events / r$N),
        c = sprintf("OR %s", f_or(r$OR, r$lo, r$hi)), d = f_p(r$p_holm),
        e = sprintf("%.2f (%.2f to %.2f)", 100 * r$rd, 100 * r$rd_lo, 100 * r$rd_hi))
    }
    for (pop in c("All patients", "Full code without limitation")) for (md in c("Cause-specific Cox", "Fine-Gray subdistribution")) {
      x <- cr[source == src & population == pop & model == md]
      nm <- sprintf("  ICU readmission, %s%s", ifelse(md == "Cause-specific Cox", "cause-specific", "Fine-Gray"),
                    ifelse(pop == "All patients", "", ", full code only"))
      rows[[length(rows) + 1]] <- data.frame(a = nm, b = sprintf("%s (%.1f)", f_n(x$readmissions), 100 * x$readmissions / x$N),
        c = sprintf("HR %s", f_or(x$HR, x$lo, x$hi)), d = f_p(x$p), e = "-")
    }
  }
  df <- do.call(rbind, rows)
  ft <- flextable(df)
  ft <- set_header_labels(ft, a = "Outcome and model", b = "Events, n (%)", c = "Effect per 25 points (95% CI)",
                          d = "p value", e = "Risk difference, 25% vs 0%, percentage points (95% CI)")
  ft <- three_line(ft, 8)
  ft <- bold(ft, i = which(df$a %in% db_lab), part = "body")
  ft <- align(ft, j = 2:5, align = "center", part = "all")
  ft <- width(ft, j = 1, width = 2.6); ft <- width(ft, j = 2, width = 0.9); ft <- width(ft, j = 3, width = 1.35)
  ft <- width(ft, j = 4, width = 0.6); ft <- width(ft, j = 5, width = 1.4)
  ft
}

decedent_flex <- function(results) {
  d <- fread(file.path(results, "decedents.csv"))
  rows <- list()
  for (src in c("mimic", "eicu")) {
    rows[[length(rows) + 1]] <- data.frame(a = c(mimic = "MIMIC-IV", eicu = "eICU-CRD")[src],
                                           b = "", c = "", d = "", e = "")
    s <- d[source == src]
    for (i in seq_len(nrow(s))) {
      lv <- c("0%" = "  0%", ">0-25%" = "  >0% to 25%", ">25%" = "  >25%")[s$burden[i]]
      rows[[length(rows) + 1]] <- data.frame(
        a = lv, b = f_n(s$deaths[i]),
        c = sprintf("%s (%.1f)", f_n(s$returned_before_death[i]), s$pct_returned[i]),
        d = sprintf("%s (%.1f)", f_n(s$limitation_documented[i]), s$pct_limitation[i]),
        e = sprintf("%s (%.1f); %.1f (%.1f-%.1f)", f_n(s$died_within_24h[i]), s$pct_24h[i],
                    s$median_hours_to_death[i], s$q1_hours[i], s$q3_hours[i]))
    }
  }
  df <- do.call(rbind, rows)
  ft <- flextable(df)
  ft <- set_header_labels(ft, a = "Burden of hourly SpO\u2082 <92%", b = "7-day deaths, n",
                          c = "ICU readmission before death, n (%)",
                          d = "Treatment limitation documented in the ICU, n (%)",
                          e = "Death within 24 h, n (%); hours to death, median (IQR)")
  ft <- three_line(ft, 8)
  ft <- bold(ft, i = which(df$a %in% c("MIMIC-IV", "eICU-CRD")), part = "body")
  ft <- align(ft, j = 2:5, align = "center", part = "all")
  ft <- width(ft, j = 1, width = 1.4); ft <- width(ft, j = 2, width = 0.8)
  ft <- width(ft, j = 3:4, width = 1.35); ft <- width(ft, j = 5, width = 1.8)
  ft
}
