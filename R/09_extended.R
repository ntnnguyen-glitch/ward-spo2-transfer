# Factor exposures, competing risks for ICU readmission and subgroup analyses.

suppressPackageStartupMessages({ library(data.table); library(survival); library(sandwich) })

fit_factor <- function(d, src, fvar, covs, outcome = "death7", label = "") {
  f <- copy(d)
  lv <- levels(f[[fvar]])
  dn <- paste0("lv", seq_along(lv))
  for (i in seq_along(lv)[-1]) set(f, j = dn[i], value = as.integer(f[[fvar]] == lv[i]))
  g <- glm(as.formula(paste(outcome, "~", paste(c(dn[-1], covs), collapse = " + "))),
           data = f, family = binomial(), control = glm.control(epsilon = 1e-10, maxit = 300))
  V <- robust_vcov(g, src, f$site)
  X <- model.matrix(g)
  st <- lapply(seq_along(lv), function(i) {
    Z <- X; Z[, dn[-1]] <- 0; if (i > 1) Z[, dn[i]] <- 1
    r <- as.vector(plogis(Z %*% coef(g)))
    list(risk = mean(r), grad = colMeans(Z * (r * (1 - r))))
  })
  rbindlist(lapply(seq_along(lv), function(i) {
    b <- if (i == 1) NA else coef(g)[dn[i]]; se <- if (i == 1) NA else sqrt(V[dn[i], dn[i]])
    gr <- st[[i]]$grad - st[[1]]$grad; rd <- st[[i]]$risk - st[[1]]$risk
    se_rd <- if (i == 1) NA else sqrt(drop(t(gr) %*% V %*% gr))
    se_r <- sqrt(drop(t(st[[i]]$grad) %*% V %*% st[[i]]$grad))
    data.table(source = src, analysis = label, outcome = outcome, level = lv[i],
               n = sum(f[[fvar]] == lv[i]), events = sum(f[[outcome]][f[[fvar]] == lv[i]]),
               OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = 2 * pnorm(-abs(b / se)),
               risk = st[[i]]$risk, risk_lo = st[[i]]$risk - 1.96 * se_r, risk_hi = st[[i]]$risk + 1.96 * se_r,
               rd = rd, rd_lo = rd - 1.96 * se_rd, rd_hi = rd + 1.96 * se_rd)
  }))
}

readmission_data <- function(d) {
  f <- copy(d)
  rv <- ifelse(!is.na(f$revisit) & f$revisit > 0 & f$revisit <= f$remaining, f$revisit, Inf)
  tc <- ifelse(f$dead == 1, f$tilldeath, f$remaining)
  t <- pmin(rv, tc, 4320)
  f[, cr_time := pmax(t, 1) / 60]
  f[, cr_status := ifelse(rv <= pmin(tc, 4320), 1L, ifelse(tc <= 4320, 2L, 0L))]
  f
}

fit_competing <- function(d, src, covs, label) {
  f <- readmission_data(d)
  rhs <- paste(c("x", covs), collapse = " + ")
  cl <- if (src == "eicu") f$site else f$id
  csh <- coxph(as.formula(paste("Surv(cr_time, cr_status == 1) ~", rhs)), data = f, cluster = cl)
  f[, ev := factor(cr_status, 0:2, c("censor", "readmit", "compete"))]
  fg <- finegray(as.formula(paste("Surv(cr_time, ev) ~ x + site + id +", paste(covs, collapse = " + "))),
                 data = f, etype = "readmit")
  fgm <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", rhs)), data = fg, weights = fgwt,
               cluster = if (src == "eicu") fg$site else fg$id)
  out <- function(m, type) {
    s <- summary(m)$coefficients["x", ]
    se <- s[grep("robust", names(s))][1]
    data.table(source = src, population = label, model = type, N = nrow(f),
               readmissions = sum(f$cr_status == 1), competing = sum(f$cr_status == 2),
               HR = exp(s["coef"]), lo = exp(s["coef"] - 1.96 * se), hi = exp(s["coef"] + 1.96 * se),
               p = 2 * pnorm(-abs(s["coef"] / se)))
  }
  rbind(out(csh, "Cause-specific Cox"), out(fgm, "Fine-Gray subdistribution"))
}

cif_by_group <- function(d, src, label) {
  f <- readmission_data(d)
  f[, ev := factor(cr_status, 0:2, c("censor", "readmit", "compete"))]
  s <- survfit(Surv(cr_time, ev) ~ burden, data = f)
  sm <- summary(s, times = 72, extend = TRUE)
  st <- colnames(sm$pstate)
  data.table(source = src, population = label, group = sub("burden=", "", as.character(sm$strata)),
             cif_readmit = sm$pstate[, which(st == "readmit")],
             cif_compete = sm$pstate[, which(st == "compete")])
}

fit_subgroups <- function(d, src, covs) {
  f <- copy(d)
  f[, sg_age := factor(ifelse(age >= 65, ">=65 years", "<65 years"), c("<65 years", ">=65 years"))]
  f[, sg_sex := factor(ifelse(female == 1, "Female", "Male"), c("Male", "Female"))]
  f[, sg_copd := factor(ifelse(!is.na(copd) & copd, "COPD code", "No COPD code"), c("No COPD code", "COPD code"))]
  f[, sg_dest := factor(ifelse(intermediate == 1, "Step-down or telemetry", "General ward"),
                        c("General ward", "Step-down or telemetry"))]
  f[, sg_icu := factor(ifelse(icutype %in% c("Medical", "Mixed medical-surgical"), "Medical or mixed ICU",
                              "Surgical, cardiac or neurological ICU"),
                       c("Medical or mixed ICU", "Surgical, cardiac or neurological ICU"))]
  f[, sg_code := factor(ifelse(full2 == 1, "Documented full code", "Limitation or not documented"),
                        c("Documented full code", "Limitation or not documented"))]
  f[, sg_oxy := factor(fcase(oxy == "Room air", "Room air", oxy == "Not charted", NA_character_,
                             default = "Supplemental oxygen"), c("Room air", "Supplemental oxygen"))]
  f[, sg_night := factor(ifelse(night == 1, "22:00-06:59", "07:00-21:59"), c("07:00-21:59", "22:00-06:59"))]
  sgs <- c(Age = "sg_age", Sex = "sg_sex", COPD = "sg_copd", Destination = "sg_dest", "ICU type" = "sg_icu",
           "Code status" = "sg_code", "Oxygen at transfer" = "sg_oxy", "Time of transfer" = "sg_night")
  drop <- list(sg_age = "age10", sg_sex = "female", sg_dest = "intermediate")
  rbindlist(lapply(names(sgs), function(nm) {
    v <- sgs[[nm]]; s <- f[!is.na(get(v))]
    cv <- setdiff(covs, drop[[v]])
    s[, lev2 := as.integer(get(v) == levels(get(v))[2])]
    g <- glm(as.formula(paste("death7 ~ x * lev2 +", paste(cv, collapse = " + "))), data = s, family = binomial())
    V <- robust_vcov(g, src, s$site); b <- coef(g)
    pint <- 2 * pnorm(-abs(b["x:lev2"] / sqrt(V["x:lev2", "x:lev2"])))
    rbindlist(lapply(1:2, function(k) {
      w <- setNames(rep(0, length(b)), names(b)); w["x"] <- 1; if (k == 2) w["x:lev2"] <- 1
      est <- sum(w * b); se <- sqrt(drop(t(w) %*% V %*% w))
      sub <- s[lev2 == (k - 1)]
      data.table(source = src, subgroup = nm, level = levels(s[[v]])[k], n = nrow(sub), events = sum(sub$death7),
                 OR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p_interaction = pint)
    }))
  }))
}
