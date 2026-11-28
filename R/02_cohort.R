# Derive analysis variables, apply the eligibility sequence and return the
# analysis cohort together with the counts used in the flow diagram.

suppressPackageStartupMessages(library(data.table))

base_covariates <- c("age10", "female", "hr", "map", "logstay", "intermediate", "rr")

load_cohort <- function(src, private) {
  obj <- readRDS(file.path(private, paste0(src, "_analysis.rds")))
  d <- as.data.table(obj$data)
  stopifnot(!anyDuplicated(d$id))
  d[, female := as.numeric(female)]
  d[, age10 := age / 10]
  d[, logstay := log1p(dur / 1440)]
  d[, x := 4 * low92]                       # one unit = 25 percentage points
  d[, x90 := 4 * low90]
  d[, death7 := as.integer(dead == 1 & tilldeath <= 7 * 1440)]
  d[, death3 := as.integer(dead == 1 & tilldeath <= 3 * 1440)]
  d[, return3 := as.integer(!is.na(revisit) & revisit > 0 & revisit <= 3 * 1440 &
                              revisit <= remaining)]
  d[, either3 := as.integer(return3 == 1 | death3 == 1)]
  d[, night := as.integer(!is.na(hour_out) & (hour_out >= 22 | hour_out < 7))]
  d[is.na(hour_out), night := NA_integer_]
  steps <- list(
    ward = rep(TRUE, nrow(d)),
    icu6h = d$dur >= 360,
    adequate_hours = !is.na(d$n_sat) & !is.na(d$n_rr) & d$n_sat >= 3 & d$n_rr >= 3,
    rr_lt22 = !is.na(d$rr) & d$rr < 22,
    complete = stats::complete.cases(d[, c(base_covariates, "x", "death7"), with = FALSE]))
  keep <- rep(TRUE, nrow(d))
  flow <- integer(0)
  for (s in names(steps)) {
    keep <- keep & steps[[s]]
    flow[s] <- sum(keep)
  }
  d <- d[keep]
  d[, burden := factor(fifelse(x == 0, "0%", fifelse(x <= 1, ">0-25%", ">25%")),
                       levels = c("0%", ">0-25%", ">25%"))]
  d <- add_covariates(d, obj$codes, src)
  list(data = d, flow = flow, counts = obj$counts)
}
