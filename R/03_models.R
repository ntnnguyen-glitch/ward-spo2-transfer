# Logistic models with source-appropriate robust variance, marginal
# (covariate-standardised) risks and delta-method intervals.

suppressPackageStartupMessages({
  library(data.table)
  library(sandwich)
})

robust_vcov <- function(g, src, site) {
  if (src == "eicu") vcovCL(g, cluster = site, type = "HC1") else vcovHC(g, type = "HC1")
}

standardised <- function(g, levels) {
  X <- model.matrix(g)
  b <- coef(g)
  out <- lapply(levels, function(v) {
    Z <- X
    for (k in names(v)) Z[, k] <- v[[k]]
    r <- as.vector(plogis(Z %*% b))
    list(risk = mean(r), grad = colMeans(Z * (r * (1 - r))))
  })
  out
}

fit_model <- function(d, src, outcome, covs, xvar = "x", label = "", extra_mask = NULL) {
  population <- if (is.null(extra_mask)) nrow(d) else sum(extra_mask, na.rm = TRUE)
  if (!is.null(extra_mask)) d <- d[which(extra_mask)]
  vars <- unique(c(outcome, xvar, covs, "site"))
  f <- d[stats::complete.cases(d[, vars, with = FALSE]), vars, with = FALSE]
  keep_covs <- covs[vapply(covs, function(k) length(unique(f[[k]])) > 1, logical(1))]
  rhs <- paste(c(xvar, keep_covs), collapse = " + ")
  g <- glm(as.formula(paste(outcome, "~", rhs)), data = f, family = binomial(),
           control = glm.control(epsilon = 1e-10, maxit = 300))
  if (!g$converged) stop("Model did not converge: ", label, " ", src)
  al <- names(coef(g))[is.na(coef(g))]
  if (length(al)) {
    message("Aliased terms dropped (", label, ", ", src, "): ", paste(al, collapse = ", "))
    keep_covs <- setdiff(keep_covs, al)
    g <- glm(as.formula(paste(outcome, "~", paste(c(xvar, keep_covs), collapse = " + "))), data = f,
             family = binomial(), control = glm.control(epsilon = 1e-10, maxit = 300))
  }
  V <- robust_vcov(g, src, f$site)
  b <- coef(g)[xvar]; se <- sqrt(V[xvar, xvar])
  st <- standardised(g, list(setNames(list(0), xvar), setNames(list(1), xvar)))
  rd <- st[[2]]$risk - st[[1]]$risk
  gr <- st[[2]]$grad - st[[1]]$grad
  se_rd <- sqrt(drop(t(gr) %*% V %*% gr))
  data.table(source = src, analysis = label, outcome = outcome, population = population,
             N = nrow(f), events = sum(f[[outcome]]), sites = uniqueN(f$site),
             OR = exp(b), lo = exp(b - qnorm(0.975) * se), hi = exp(b + qnorm(0.975) * se),
             p = 2 * pnorm(-abs(b / se)), risk0 = st[[1]]$risk, risk25 = st[[2]]$risk,
             rd = rd, rd_lo = rd - qnorm(0.975) * se_rd, rd_hi = rd + qnorm(0.975) * se_rd,
             p_rd = 2 * pnorm(-abs(rd / se_rd)))
}

# Three-level burden in one model: ORs versus 0%, standardised risks per level
fit_categories <- function(d, src, outcome = "death7", covs) {
  f <- copy(d)
  f[, low := as.integer(burden == ">0-25%")]
  f[, high := as.integer(burden == ">25%")]
  rhs <- paste(c("low", "high", covs), collapse = " + ")
  g <- glm(as.formula(paste(outcome, "~", rhs)), data = f, family = binomial(),
           control = glm.control(epsilon = 1e-10, maxit = 300))
  V <- robust_vcov(g, src, f$site)
  st <- standardised(g, list(list(low = 0, high = 0), list(low = 1, high = 0),
                                      list(low = 0, high = 1)))
  rows <- lapply(1:3, function(i) {
    lev <- levels(f$burden)[i]
    nm <- c(NA, "low", "high")[i]
    or <- if (i == 1) c(1, NA, NA, NA) else {
      b <- coef(g)[nm]; se <- sqrt(V[nm, nm])
      c(exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se)))
    }
    gr <- st[[i]]$grad - st[[1]]$grad
    rd <- st[[i]]$risk - st[[1]]$risk
    se_rd <- if (i == 1) NA else sqrt(drop(t(gr) %*% V %*% gr))
    se_r <- sqrt(drop(t(st[[i]]$grad) %*% V %*% st[[i]]$grad))
    data.table(source = src, outcome = outcome, level = lev,
               n = sum(f$burden == lev), events = sum(f[[outcome]][f$burden == lev]),
               OR = or[1], lo = or[2], hi = or[3], p = or[4],
               risk = st[[i]]$risk, risk_lo = st[[i]]$risk - 1.96 * se_r,
               risk_hi = st[[i]]$risk + 1.96 * se_r,
               rd = rd, rd_lo = rd - 1.96 * se_rd, rd_hi = rd + 1.96 * se_rd)
  })
  # Trend across ordered levels (0,1,2) as a 1-df Wald test
  f[, ord := as.integer(burden) - 1L]
  gt <- glm(as.formula(paste(outcome, "~", paste(c("ord", covs), collapse = " + "))),
            data = f, family = binomial())
  Vt <- robust_vcov(gt, src, f$site)
  out <- rbindlist(rows)
  out[, p_trend := 2 * pnorm(-abs(coef(gt)["ord"] / sqrt(Vt["ord", "ord"])))]
  out
}

fit_spline <- function(d, src, covs, knot = 1) {
  f <- copy(d)
  f[, hinge := pmax(x - knot, 0)]
  g <- glm(as.formula(paste("death7 ~", paste(c("x", "hinge", covs), collapse = " + "))),
           data = f, family = binomial(), control = glm.control(epsilon = 1e-10, maxit = 300))
  V <- robust_vcov(g, src, f$site)
  b <- coef(g)[c("x", "hinge")]; S <- V[c("x", "hinge"), c("x", "hinge")]
  tests <- data.table(source = src,
                      p_overall = pchisq(drop(t(b) %*% solve(S) %*% b), 2, lower.tail = FALSE),
                      p_nonlinear = pchisq(b[2]^2 / S[2, 2], 1, lower.tail = FALSE),
                      or_below_knot = exp(b[1]), or_above_knot = exp(b[1] + b[2]))
  X <- model.matrix(g)
  dose <- rbindlist(lapply(seq(0, 100, 5), function(pct) {
    Z <- X; Z[, "x"] <- pct / 25; Z[, "hinge"] <- max(pct / 25 - knot, 0)
    r <- as.vector(plogis(Z %*% coef(g)))
    gr <- colMeans(Z * (r * (1 - r)))
    se <- sqrt(drop(t(gr) %*% V %*% gr))
    data.table(source = src, percent = pct, risk = mean(r),
               lo = max(0, mean(r) - 1.96 * se), hi = min(1, mean(r) + 1.96 * se))
  }))
  list(tests = tests, dose = dose)
}

fit_copd_interaction <- function(d, src, covs) {
  f <- d[!is.na(copd)]
  f[, copd_flag := as.numeric(copd)]
  g <- glm(as.formula(paste("death7 ~", paste(c("x", "copd_flag", "x:copd_flag", covs),
                                             collapse = " + "))),
           data = f, family = binomial(), control = glm.control(epsilon = 1e-10, maxit = 300))
  V <- robust_vcov(g, src, f$site)
  cf <- coef(g)
  lin <- function(w) {
    v <- setNames(rep(0, length(cf)), names(cf)); v[names(w)] <- w
    est <- sum(v * cf); se <- sqrt(drop(t(v) %*% V %*% v))
    c(exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se), 2 * pnorm(-abs(est / se)))
  }
  r <- rbind(lin(c(x = 1)), lin(c(x = 1, `x:copd_flag` = 1)), lin(c(`x:copd_flag` = 1)))
  data.table(source = src, label = c("No COPD code", "COPD code", "Ratio of ORs"),
             n = c(sum(f$copd_flag == 0), sum(f$copd_flag == 1), nrow(f)),
             events = c(sum(f$death7[f$copd_flag == 0]), sum(f$death7[f$copd_flag == 1]),
                        sum(f$death7)),
             OR = r[, 1], lo = r[, 2], hi = r[, 3], p = r[, 4])
}

fit_hospital_fe <- function(d, covs) {
  ok <- d[, .(both = uniqueN(death7) == 2), by = site][both == TRUE, site]
  f <- d[site %in% ok]
  g <- glm(as.formula(paste("death7 ~", paste(c("x", covs, "factor(site)"), collapse = " + "))),
           data = f, family = binomial(), control = glm.control(epsilon = 1e-10, maxit = 300))
  V <- vcovCL(g, cluster = f$site, type = "HC1")
  b <- coef(g)["x"]; se <- sqrt(V["x", "x"])
  data.table(source = "eicu", analysis = "Hospital fixed effects", outcome = "death7",
             population = nrow(d), N = nrow(f), events = sum(f$death7), sites = uniqueN(f$site),
             OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
             p = 2 * pnorm(-abs(b / se)))
}

evalue_or <- function(or) {
  rr <- ifelse(or < 1, 1 / or, or)
  rr + sqrt(rr * (rr - 1))
}
