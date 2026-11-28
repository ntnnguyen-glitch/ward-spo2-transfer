# Source-specific analyses. Every estimate is written as an aggregate csv.

suppressPackageStartupMessages(library(data.table))

run_analysis <- function(private, results) {
  dir.create(results, showWarnings = FALSE, recursive = TRUE)
  B <- base_covariates
  models <- list(); cats <- list(); splines <- list(); doses <- list(); inter <- list()
  flows <- list(); curves <- list(); cover <- list(); cat_sec <- list()
  cats_full <- list(); cats_nolim <- list(); cats_m1 <- list(); cats_m3 <- list()
  trajs <- list(); cr <- list(); cif <- list(); subg <- list(); cats_lim <- list()
  for (src in c("mimic", "eicu")) {
    co <- load_cohort(src, private)
    d <- co$data
    flows[[src]] <- data.table(source = src, step = names(co$flow), n = as.integer(co$flow))
    flows[[paste0(src, "_counts")]] <- data.table(source = src, step = names(co$counts),
                                                  n = as.integer(unlist(co$counts)))
    m <- function(...) models[[length(models) + 1]] <<- fit_model(d, src, ...)
    # Primary analysis and its stop rule
    m("death7", B, label = "Primary (adjusted)")
    prim <- models[[length(models)]]
    if (!(prim$lo > 1 && prim$p < 0.05)) stop("Primary criterion not met for ", src)
    m("death7", character(0), label = "Unadjusted")
    m("death7", c("age10", "female"), label = "Age and sex")
    # Secondary outcomes
    for (y in c("death3", "dead", "return3", "either3")) m(y, B, label = "Secondary")
    # Sensitivity analyses
    m("death7", c(B, "sat"), label = "Additionally adjusted for mean SpO2")
    m("death7", B, xvar = "x90", label = "Exposure threshold SpO2 <90%")
    m("death7", B, label = "Conventional ward only", extra_mask = d$intermediate == 0)
    M3 <- model3_covariates(d)
    m("death7", M3, label = "Model 3 (extended adjustment)")
    m("death7", B, label = "Full code without limitation", extra_mask = d$full2 == 1)
    m("death7", B, label = "No documented treatment limitation", extra_mask = d$limit2 == 0)
    m("death7", B, label = "Documented treatment limitation", extra_mask = d$limit2 == 1)
    m("death7", B, label = "Maximum hourly respiratory rate <22", extra_mask = !is.na(d$rr_max) & d$rr_max < 22)
    m("death7", B, label = "Final-hour respiratory rate <22", extra_mask = !is.na(d$rr_last) & d$rr_last < 22)
    m("death7", B, xvar = "n_low", label = "Number of low hours, six complete hours",
      extra_mask = d$n_rr == 6 & d$n_sat == 6)
    if (src == "mimic") {
      m("death7_all", B, label = "All-cause death within 7 days including after discharge")
      m("death7", B, label = "Hospice discharges excluded", extra_mask = d$hospice == 0)
    }
    m("death7", B, label = "Six complete hours", extra_mask = d$n_rr == 6 & d$n_sat == 6)
    m("death7", B, label = "COPD code excluded", extra_mask = !(!is.na(d$copd) & d$copd))
    if (src == "eicu") m("death7", B, label = "COPD by code or past history excluded", extra_mask = d$copd_ext == 0)
    m("death7", B, label = "Alive in hospital at 24 h",
      extra_mask = d$remaining > 1440 & (d$dead != 1 | d$tilldeath > 1440))
    m("death7", B, label = "FiO2 subset, base model", extra_mask = !is.na(d$fio))
    m("death7", c(B, "fio"), label = "FiO2 subset, plus FiO2", extra_mask = !is.na(d$fio))
    d[, logcr := log(cr)]; d[, logplt := log(plt)]
    labs_ok <- !is.na(d$cr) & !is.na(d$plt)
    m("death7", B, label = "Laboratory subset, base model", extra_mask = labs_ok)
    m("death7", c(B, "logcr", "logplt"), label = "Laboratory subset, plus creatinine and platelets",
      extra_mask = labs_ok)
    m("death7", c(B, "night"), label = "Additionally adjusted for night transfer")
    if (src == "eicu") {
      aps_ok <- !is.na(d$aps)
      m("death7", B, label = "APACHE subset, base model", extra_mask = aps_ok)
      m("death7", c(B, "aps"), label = "APACHE subset, plus acute physiology score",
        extra_mask = aps_ok)
      models[[length(models) + 1]] <- fit_hospital_fe(d, B)
    }
    cats[[src]] <- fit_categories(d, src, "death7", B)
    cats_m1[[src]] <- fit_categories(d, src, "death7", character(0))
    cats_m3[[src]] <- fit_categories(d, src, "death7", M3)
    cats_full[[src]] <- fit_categories(d[full2 == 1], src, "death7", B)
    cats_nolim[[src]] <- fit_categories(d[limit2 == 0], src, "death7", B)
    cats_lim[[src]] <- fit_categories(d[limit2 == 1], src, "death7", B)
    if (src == "eicu") inter_ext <- fit_copd_interaction(copy(d)[, copd := copd_ext == 1], src, B)
    trajs[[src]] <- fit_factor(d, src, "traj", B, label = "SpO2 trajectory")
    cr[[src]] <- rbind(fit_competing(d, src, B, "All patients"),
                       fit_competing(d[full2 == 1], src, B, "Full code without limitation"))
    cif[[src]] <- rbind(cif_by_group(d, src, "All patients"), cif_by_group(d[full2 == 1], src, "Full code without limitation"))
    subg[[src]] <- fit_subgroups(d, src, B)
    for (y in c("death3", "dead", "return3", "either3"))
      cat_sec[[paste(src, y)]] <- fit_categories(d, src, y, B)
    sp <- fit_spline(d, src, B)
    splines[[src]] <- sp$tests; doses[[src]] <- sp$dose
    inter[[src]] <- fit_copd_interaction(d, src, B)
    # Observed cumulative in-hospital death by burden group; live discharge absorbing
    curves[[src]] <- rbindlist(lapply(levels(d$burden), function(lv) {
      s <- d[burden == lv]
      data.table(source = src, group = lv, hour = 0:168,
                 risk = vapply(0:168, function(t) mean(s$dead == 1 & s$tilldeath <= t * 60),
                               numeric(1)))
    }))
    for (k in c("fio", "cr", "plt", "full_order", "copd", "aps", "night", "device", "o2flow", "gcs", "bili"))
      cover[[paste(src, k)]] <- data.table(source = src, variable = k,
                                          available = sum(!is.na(d[[k]])), total = nrow(d))
    cover[[paste(src, "code_doc")]] <- data.table(source = src, variable = "code_doc", available = sum(d$code_doc == 1), total = nrow(d))
    cover[[paste(src, "oxy")]] <- data.table(source = src, variable = "oxy_charted", available = sum(d$oxy != "Not charted"), total = nrow(d))
    saveRDS(d, file.path(private, paste0(src, "_cohort.rds")))
  }
  res <- rbindlist(models, fill = TRUE)
  res[, p_holm := NA_real_]
  for (src in unique(res$source)) {
    i <- which(res$source == src & res$analysis == "Secondary")
    res$p_holm[i] <- p.adjust(res$p[i], method = "holm")
  }
  res[, evalue := evalue_or(OR)]
  res[, evalue_ci := ifelse(lo > 1, evalue_or(lo), 1)]
  fwrite(res, file.path(results, "models.csv"))
  fwrite(rbindlist(cats), file.path(results, "categories.csv"))
  fwrite(rbindlist(cat_sec), file.path(results, "categories_secondary.csv"))
  fwrite(rbindlist(cats_full), file.path(results, "categories_full_code.csv"))
  fwrite(rbindlist(cats_m1), file.path(results, "categories_model1.csv"))
  fwrite(rbindlist(cats_lim), file.path(results, "categories_limitation.csv"))
  fwrite(inter_ext, file.path(results, "copd_interaction_extended_eicu.csv"))
  fwrite(rbindlist(cats_m3), file.path(results, "categories_model3.csv"))
  fwrite(rbindlist(trajs), file.path(results, "trajectory.csv"))
  fwrite(rbindlist(cr), file.path(results, "competing_risk.csv"))
  fwrite(rbindlist(cif), file.path(results, "cif_readmission.csv"))
  fwrite(rbindlist(subg), file.path(results, "subgroups.csv"))
  fwrite(rbindlist(cats_nolim), file.path(results, "categories_no_limitation.csv"))
  fwrite(rbindlist(splines), file.path(results, "shape_tests.csv"))
  fwrite(rbindlist(doses), file.path(results, "dose.csv"))
  fwrite(rbindlist(inter), file.path(results, "copd_interaction.csv"))
  fwrite(rbindlist(flows, fill = TRUE), file.path(results, "flow.csv"))
  fwrite(rbindlist(curves), file.path(results, "cumulative.csv"))
  fwrite(rbindlist(cover), file.path(results, "coverage.csv"))
  invisible(res)
}
