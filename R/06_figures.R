# Figures drawn with ggplot2 from the aggregate result files.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ragg)
})

fig_font <- "Arial"
pal <- c("0%" = "#4D4D4D", ">0-25%" = "#0072B2", ">25%" = "#D55E00")
group_labels <- c("0%" = "0%", ">0-25%" = ">0% to 25%", ">25%" = ">25%")

theme_fig <- function(base = 8) {
  theme_classic(base_size = base, base_family = fig_font) +
    theme(axis.line = element_line(linewidth = 0.5, colour = "black"),
          axis.ticks = element_line(linewidth = 0.5, colour = "black"),
          axis.text = element_text(colour = "black", size = base),
          axis.title = element_text(size = base),
          plot.title = element_text(face = "bold", size = base + 1, hjust = 0),
          legend.title = element_text(size = base), legend.text = element_text(size = base),
          legend.key.height = unit(3.5, "mm"),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA))
}

save_fig <- function(p, dir, name, width_mm, height_mm, res = 600) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  agg_tiff(file.path(dir, paste0(name, ".tif")), width = width_mm, height = height_mm,
           units = "mm", res = res, compression = "lzw", background = "white")
  print(p); invisible(dev.off())
  agg_png(file.path(dir, paste0(name, ".png")), width = width_mm, height = height_mm,
          units = "mm", res = 300, background = "white")
  print(p); invisible(dev.off())
}

fmt <- function(x) formatC(x, format = "d", big.mark = ",")

# Flow diagram: arrow heads stop a fixed gap short of every box edge
flow_figure <- function(results, dir) {
  fl <- fread(file.path(results, "flow.csv"))
  v <- function(k) c(fl$n[fl$source == "mimic" & fl$step == k], fl$n[fl$source == "eicu" & fl$step == k])
  stays <- v("icu_stays"); first <- v("first_adult"); ward <- v("ward")
  six <- v("icu6h"); hrs <- v("adequate_hours"); rr <- v("rr_lt22"); comp <- v("complete")
  cats <- fread(file.path(results, "categories.csv"))
  cn <- function(src, lv) cats[source == src & level == lv, n]
  two <- function(n) sprintf("MIMIC-IV: %s; eICU-CRD: %s", fmt(n[1]), fmt(n[2]))
  main <- c(paste0("ICU stays in the source databases\n", two(stays)),
            paste0("First eligible ICU stay of each adult patient\n", two(first)),
            paste0("Discharged alive to a ward, step-down or telemetry unit\n", two(ward)),
            paste0("ICU stay of at least 6 h\n", two(six)),
            paste0("At least three hourly SpO\u2082 and respiratory rate values\nin the final 6 h before transfer\n", two(hrs)),
            paste0("Mean respiratory rate <22 breaths/min in the final 6 h\n", two(rr)),
            paste0("Analysis cohort with complete covariates\n", two(comp)))
  excl <- c(paste0("Repeat ICU stays or age <18 years\n", two(stays - first)),
            paste0("Died in the ICU or discharged to another\ndestination\n", two(first - ward)),
            paste0("ICU stay <6 h\n", two(ward - six)),
            paste0("Fewer than three hourly SpO\u2082 or respiratory\nrate values\n", two(six - hrs)),
            paste0("Mean respiratory rate \u226522 breaths/min\n", two(hrs - rr)),
            paste0("Missing covariate data\n", two(rr - comp)))
  nm <- length(main)
  stopifnot(length(excl) == nm - 1)
  pitch <- 1.25; bh <- 0.78; mx <- 3.1; mw <- 5.2; ex <- 8.35; ew <- 4.3; eh <- 0.66
  gap <- 0.07
  yb <- rev(seq(0, by = pitch, length.out = nm)) + 4.2
  boxes <- data.table(x = mx, y = yb, w = mw, h = bh, label = main)
  ye <- head(yb, -1) - pitch / 2
  eboxes <- data.table(x = ex, y = ye, w = ew, h = eh, label = excl)
  # Group boxes
  gx <- c(1.6, 4.85, 8.1); gw <- 2.9; gh <- 0.95; gy <- yb[nm] - bh / 2 - 0.55 - 0.75 - gh / 2
  glab <- c(sprintf("0%%\nMIMIC-IV: %s\neICU-CRD: %s", fmt(cn("mimic", "0%")), fmt(cn("eicu", "0%"))),
            sprintf(">0%% to 25%%\nMIMIC-IV: %s\neICU-CRD: %s", fmt(cn("mimic", ">0-25%")), fmt(cn("eicu", ">0-25%"))),
            sprintf(">25%%\nMIMIC-IV: %s\neICU-CRD: %s", fmt(cn("mimic", ">25%")), fmt(cn("eicu", ">25%"))))
  gboxes <- data.table(x = gx, y = gy, w = gw, h = gh, label = glab)
  allb <- rbind(boxes, eboxes, gboxes)
  # Vertical arrows between main boxes
  va <- data.table(x = mx, xend = mx, y = yb[-nm] - bh / 2, yend = yb[-1] + bh / 2 + gap)
  # Horizontal branches to exclusion boxes
  ha <- data.table(x = mx, xend = ex - ew / 2 - gap, y = ye, yend = ye)
  # Split to burden groups
  ysplit <- yb[nm] - bh / 2 - 0.55
  seg <- rbind(data.table(x = mx, xend = mx, y = yb[nm] - bh / 2, yend = ysplit),
               data.table(x = min(gx), xend = max(gx), y = ysplit, yend = ysplit))
  ga <- data.table(x = gx, xend = gx, y = ysplit, yend = gy + gh / 2 + gap)
  arr <- arrow(length = unit(1.6, "mm"), type = "closed", angle = 25)
  ggplot() +
    geom_rect(data = allb, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2),
              fill = "white", colour = "black", linewidth = 0.5) +
    geom_text(data = allb, aes(x, y, label = label), family = fig_font, size = 7 / .pt,
              lineheight = 0.95) +
    geom_segment(data = va, aes(x, y, xend = xend, yend = yend), linewidth = 0.5, arrow = arr,
                 arrow.fill = "black") +
    geom_segment(data = ha, aes(x, y, xend = xend, yend = yend), linewidth = 0.5, arrow = arr,
                 arrow.fill = "black") +
    geom_segment(data = seg, aes(x, y, xend = xend, yend = yend), linewidth = 0.5) +
    geom_segment(data = ga, aes(x, y, xend = xend, yend = yend), linewidth = 0.5, arrow = arr,
                 arrow.fill = "black") +
    annotate("text", x = mx + 0.2, y = ysplit + 0.12, label = "Proportion of hourly SpO\u2082 values <92% in the final 6 h",
             family = fig_font, size = 7 / .pt, fontface = "bold", vjust = 0, hjust = 0) +
    coord_cartesian(xlim = c(0.05, 10.6), ylim = c(gy - gh / 2 - 0.1, max(yb) + bh / 2 + 0.1), expand = FALSE) +
    theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))
}

dose_figure <- function(results) {
  ds <- fread(file.path(results, "dose.csv"))
  st <- fread(file.path(results, "shape_tests.csv"))
  pfmt <- function(p) if (p < 0.001) "<0.001" else sprintf("= %.3f", p)
  mk <- function(src, title) {
    s <- ds[source == src]; t <- st[source == src]
    ggplot(s, aes(percent, 100 * risk)) +
      geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), fill = "#0072B2", alpha = 0.18) +
      geom_line(colour = "#0072B2", linewidth = 0.75) +
      geom_vline(xintercept = 25, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
      annotate("text", x = 29, y = 29.5, hjust = 0, vjust = 1, family = fig_font, size = 7.5 / .pt,
               label = sprintf("P overall %s\nP nonlinear %s", pfmt(t$p_overall), pfmt(t$p_nonlinear))) +
      scale_x_continuous(breaks = seq(0, 100, 25), labels = function(z) paste0(z, "%")) +
      scale_y_continuous(limits = c(0, 30), breaks = seq(0, 30, 5)) +
      labs(title = title, x = "Hourly SpO\u2082 values <92% in the final 6 h",
           y = "Standardised 7-day in-hospital mortality (%)") +
      theme_fig()
  }
  mk("mimic", "(A) MIMIC-IV") + mk("eicu", "(B) eICU-CRD")
}

cumulative_figure <- function(results) {
  cu <- fread(file.path(results, "cumulative.csv"))
  cu[, group := factor(group, levels = names(pal))]
  mk <- function(src, title) {
    ggplot(cu[source == src], aes(hour, 100 * risk, colour = group)) +
      geom_step(linewidth = 0.7) +
      scale_colour_manual(values = pal, labels = group_labels,
                          name = "Hourly SpO\u2082 values <92%") +
      scale_x_continuous(breaks = seq(0, 168, 24), limits = c(0, 168)) +
      scale_y_continuous(limits = c(0, 10), breaks = seq(0, 10, 2)) +
      labs(title = title, x = "Hours after ICU departure",
           y = "Cumulative in-hospital mortality (%)") +
      theme_fig() + theme(legend.position = "bottom")
  }
  (mk("mimic", "(A) MIMIC-IV") + mk("eicu", "(B) eICU-CRD")) +
    plot_layout(guides = "collect") & theme(legend.position = "bottom")
}

forest_order <- c("Primary (adjusted)", "Unadjusted", "Model 3 (extended adjustment)",
                  "Additionally adjusted for mean SpO2", "Exposure threshold SpO2 <90%",
                  "Maximum hourly respiratory rate <22", "Final-hour respiratory rate <22",
                  "Six complete hours", "Conventional ward only", "Alive in hospital at 24 h",
                  "Full code without limitation", "No documented treatment limitation",
                  "COPD code excluded", "COPD by code or past history excluded",
                  "All-cause death within 7 days including after discharge", "Hospice discharges excluded",
                  "Additionally adjusted for night transfer", "APACHE subset, plus acute physiology score",
                  "Hospital fixed effects")
forest_labels <- c("Model 2 (primary)", "Model 1 (unadjusted)", "Model 3 (extended)",
                   "Plus mean SpO\u2082", "Threshold SpO\u2082 <90%", "Maximum hourly RR <22", "Final-hour RR <22",
                   "Six complete hours", "Conventional ward only", "Alive in hospital at 24 h",
                   "Full code, no limitation", "No documented limitation", "COPD code excluded",
                   "COPD code or history excluded", "Death in or out of hospital", "Hospice discharges excluded",
                   "Plus night transfer", "Plus APACHE physiology score", "Hospital fixed effects")

forest_figure <- function(results) {
  m <- fread(file.path(results, "models.csv"))[outcome %in% c("death7", "death7_all")]
  m <- m[analysis %in% forest_order]
  grid <- CJ(source = c("mimic", "eicu"), analysis = forest_order)
  m <- merge(grid, m, by = c("source", "analysis"), all.x = TRUE)
  m[, row := match(analysis, forest_order)]
  m[, lab := forest_labels[row]]
  m[, txt := ifelse(is.na(OR), "Not available",
                    sprintf("%.2f (%.2f-%.2f)  %s", OR, lo, hi, fmt(N)))]
  nr <- length(forest_order)
  mk <- function(src, title, show_labels) {
    s <- m[source == src]
    p <- ggplot(s, aes(y = row)) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
      geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.28, linewidth = 0.5, orientation = "y", na.rm = TRUE) +
      geom_point(aes(x = OR), shape = 15, size = 1.6, na.rm = TRUE) +
      geom_text(aes(x = 4.3, label = txt), hjust = 0, family = fig_font, size = 6.6 / .pt) +
      scale_x_log10(breaks = c(1, 1.5, 2, 3), labels = c("1", "1.5", "2", "3")) +
      coord_cartesian(xlim = c(0.9, 3.8), clip = "off") +
      scale_y_reverse(breaks = 1:nr, labels = if (show_labels) forest_labels else NULL,
                      expand = expansion(add = c(0.6, 0.6))) +
      annotate("text", x = 4.3, y = 0, label = "OR (95% CI)  N", hjust = 0, family = fig_font,
               size = 6.6 / .pt, fontface = "bold") +
      labs(title = title, x = "OR per 25-percentage-point increase", y = NULL) +
      theme_fig(7.5) + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
                             plot.margin = margin(4, 108, 4, 4))
    p
  }
  mk("mimic", "(A) MIMIC-IV", TRUE) + mk("eicu", "(B) eICU-CRD", FALSE) + plot_layout(widths = c(1, 1))
}

subgroup_figure <- function(results) {
  sg <- fread(file.path(results, "subgroups.csv"))
  sg[, key := paste(subgroup, level, sep = ": ")]
  ord <- unique(sg[source == "mimic", .(subgroup, level)])
  rows <- list(); r <- 0
  for (g in unique(ord$subgroup)) {
    r <- r + 1; rows[[length(rows) + 1]] <- data.table(subgroup = g, level = NA_character_, row = r, head = TRUE)
    for (l in ord[subgroup == g, level]) { r <- r + 1; rows[[length(rows) + 1]] <- data.table(subgroup = g, level = l, row = r, head = FALSE) }
  }
  lay <- rbindlist(rows)
  lay[, lab := ifelse(head, subgroup, paste0("   ", gsub(">=", "\u2265", level)))]
  nr <- max(lay$row)
  mk <- function(src, title, show_labels) {
    s <- merge(lay, sg[source == src], by = c("subgroup", "level"), all.x = TRUE)
    pint <- sg[source == src, .(p = p_interaction[1]), by = subgroup]
    s <- merge(s, pint, by = "subgroup", all.x = TRUE)
    s[, txt := ifelse(head, ifelse(p < 0.001, "P int <0.001", sprintf("P int = %.3f", p)),
                      sprintf("%.2f (%.2f-%.2f)  %s/%s", OR, lo, hi, fmt(events), fmt(n)))]
    ggplot(s, aes(y = row)) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
      geom_errorbar(data = s[head == FALSE], aes(xmin = lo, xmax = hi), width = 0.3, linewidth = 0.5,
                    orientation = "y") +
      geom_point(data = s[head == FALSE], aes(x = OR), shape = 15, size = 1.6) +
      geom_text(aes(x = 4.3, label = txt, fontface = ifelse(head, "italic", "plain")), hjust = 0,
                family = fig_font, size = 6.4 / .pt) +
      annotate("text", x = 4.3, y = 0, label = "OR (95% CI)  Deaths/N", hjust = 0, family = fig_font,
               size = 6.4 / .pt, fontface = "bold") +
      scale_x_log10(breaks = c(1, 1.5, 2, 3), labels = c("1", "1.5", "2", "3")) +
      coord_cartesian(xlim = c(0.8, 3.8), clip = "off") +
      scale_y_reverse(breaks = lay$row, labels = if (show_labels) lay$lab else NULL,
                      expand = expansion(add = c(0.6, 0.6))) +
      labs(title = title, x = "OR per 25-percentage-point increase", y = NULL) +
      theme_fig(7.5) + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
                             axis.text.y = element_text(hjust = 0), plot.margin = margin(4, 112, 4, 4))
  }
  mk("mimic", "(A) MIMIC-IV", TRUE) + mk("eicu", "(B) eICU-CRD", FALSE)
}

make_figures <- function(results, dir) {
  save_fig(flow_figure(results, dir), dir, "Figure1_flow", 180, 175, res = 800)
  save_fig(dose_figure(results), dir, "Figure2_dose_response", 180, 80)
  save_fig(cumulative_figure(results), dir, "Figure3_cumulative_mortality", 180, 88)
  save_fig(forest_figure(results), dir, "Figure4_sensitivity_forest", 180, 115)
  save_fig(subgroup_figure(results), dir, "Figure5_subgroups", 180, 120)
}
