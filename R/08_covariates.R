# Extended covariates: Charlson comorbidity index (Quan coding), oxygen support,
# Glasgow Coma Scale, ICU type, simplified non-respiratory organ failure score,
# code status from charted and ordered entries, and spline bases.

suppressPackageStartupMessages({ library(data.table); library(splines) })

expand_codes <- function(x) {
  unlist(lapply(x, function(s) {
    if (!grepl("-", s)) return(s)
    ab <- strsplit(s, "-")[[1]]
    pre <- sub("[0-9]+$", "", ab[1])
    lo <- as.integer(sub("^[A-Z]*", "", ab[1])); hi <- as.integer(sub("^[A-Z]*", "", ab[2]))
    w <- nchar(sub("^[A-Z]*", "", ab[1]))
    paste0(pre, formatC(lo:hi, width = w, flag = "0"))
  }))
}

charlson_map <- list(
  mi = list(w = 1, i9 = "410,412", i10 = "I21,I22,I252"),
  chf = list(w = 1, i9 = "39891,40201,40211,40291,40401,40403,40411,40413,40491,40493,4254-4259,428",
             i10 = "I099,I110,I130,I132,I255,I420,I425-I429,I43,I50,P290"),
  pvd = list(w = 1, i9 = "0930,4373,440,441,4431-4439,4471,5571,5579,V434",
             i10 = "I70,I71,I731,I738,I739,I771,I790,I792,K551,K558,K559,Z958,Z959"),
  cvd = list(w = 1, i9 = "36234,430-438", i10 = "G45,G46,H340,I60-I69"),
  dementia = list(w = 1, i9 = "290,2941,3312", i10 = "F00-F03,F051,G30,G311"),
  pulm = list(w = 1, i9 = "4168,4169,490-505,5064,5081,5088",
              i10 = "I278,I279,J40-J47,J60-J67,J684,J701,J703"),
  rheum = list(w = 1, i9 = "4465,7100-7104,7140-7142,7148,725",
               i10 = "M05,M06,M315,M32-M34,M351,M353,M360"),
  pud = list(w = 1, i9 = "531-534", i10 = "K25-K28"),
  liver_mild = list(w = 1, i9 = "07022,07023,07032,07033,07044,07054,0706,0709,570,571,5733,5734,5738,5739,V427",
                    i10 = "B18,K700-K703,K709,K713-K715,K717,K73,K74,K760,K762-K764,K768,K769,Z944"),
  dm = list(w = 1, i9 = "2500-2503,2508,2509",
            i10 = "E100,E101,E106,E108,E109,E110,E111,E116,E118,E119,E120,E121,E126,E128,E129,E130,E131,E136,E138,E139,E140,E141,E146,E148,E149"),
  dm_cc = list(w = 2, i9 = "2504-2507",
               i10 = "E102-E105,E107,E112-E115,E117,E122-E125,E127,E132-E135,E137,E142-E145,E147"),
  hemi = list(w = 2, i9 = "3341,342,343,3440-3446,3449", i10 = "G041,G114,G801,G802,G81,G82,G830-G834,G839"),
  renal = list(w = 2, i9 = "40301,40311,40391,40402,40403,40412,40413,40492,40493,582,5830-5837,585,586,5880,V420,V451,V56",
               i10 = "I120,I131,N032-N037,N052-N057,N18,N19,N250,Z490-Z492,Z940,Z992"),
  cancer = list(w = 2, i9 = "140-172,1740-1958,200-208,2386",
                i10 = "C00-C26,C30-C34,C37-C41,C43,C45-C58,C60-C76,C81-C85,C88,C90-C97"),
  liver_sev = list(w = 3, i9 = "4560-4562,5722-5728", i10 = "I850,I859,I864,I982,K704,K711,K721,K729,K765,K766,K767"),
  mets = list(w = 6, i9 = "196-199", i10 = "C77-C80"),
  aids = list(w = 6, i9 = "042-044", i10 = "B20-B22,B24"))

charlson_index <- function(codes) {
  cd <- as.data.table(codes)[!is.na(code) & nzchar(code)]
  if (!"icd_version" %in% names(cd) || all(is.na(cd$icd_version)))
    cd[, icd_version := ifelse(grepl("^[A-UW-Z]", code), 10L, 9L)]
  flags <- cd[, .(id = unique(id))]
  for (nm in names(charlson_map)) {
    mp <- charlson_map[[nm]]
    p9 <- expand_codes(strsplit(mp$i9, ",")[[1]]); p10 <- expand_codes(strsplit(mp$i10, ",")[[1]])
    r9 <- paste0("^(", paste(p9, collapse = "|"), ")"); r10 <- paste0("^(", paste(p10, collapse = "|"), ")")
    hit <- cd[(icd_version == 9 & grepl(r9, code)) | (icd_version == 10 & grepl(r10, code)), unique(id)]
    flags[, (nm) := as.integer(id %in% hit)]
  }
  flags[liver_sev == 1, liver_mild := 0L]
  flags[dm_cc == 1, dm := 0L]
  flags[mets == 1, cancer := 0L]
  w <- sapply(charlson_map, `[[`, "w")
  flags[, cci := as.integer(as.matrix(.SD) %*% w), .SDcols = names(charlson_map)]
  flags[, .(id, cci)]
}

add_covariates <- function(d, codes, src) {
  d <- merge(d, charlson_index(codes), by = "id", all.x = TRUE)
  d[is.na(cci), cci := 0L]
  dev <- tolower(trimws(d$device))
  d[, oxy := fcase(dev %in% c("none", "ra", "room air", "r/a", "none (room air)", "rm air"), "Room air",
                   dev %in% c("nasal cannula", "nc", "nch"), "Nasal cannula",
                   !is.na(dev) & nzchar(dev), "Mask, high-flow or ventilatory support",
                   default = NA_character_)]
  d[is.na(oxy) & !is.na(o2flow) & o2flow == 0, oxy := "Room air"]
  d[is.na(oxy) & !is.na(o2flow) & o2flow > 0 & o2flow <= 6, oxy := "Nasal cannula"]
  d[is.na(oxy) & !is.na(o2flow) & o2flow > 6, oxy := "Mask, high-flow or ventilatory support"]
  d[is.na(oxy), oxy := "Not charted"]
  d[, oxy := factor(oxy, levels = c("Room air", "Nasal cannula", "Mask, high-flow or ventilatory support", "Not charted"))]
  d[, supp_o2 := fifelse(oxy == "Not charted", NA_integer_, as.integer(oxy != "Room air"))]
  d[, gcs_cat := factor(fcase(is.na(gcs), "Not recorded", gcs >= 15, "15", gcs >= 13, "13-14", default = "3-12"),
                        levels = c("15", "13-14", "3-12", "Not recorded"))]
  u <- tolower(d$unit)
  d[, icutype := factor(fcase(grepl("neuro", u), "Neurological",
                              grepl("cvicu|ccu|coronary|cardiac|ctic|csicu", u), "Cardiac or cardiothoracic",
                              grepl("micu/sicu|med-surg|medical/surgical", u), "Mixed medical-surgical",
                              grepl("micu|medical", u), "Medical",
                              grepl("sicu|surgical|trauma", u), "Surgical",
                              default = "Mixed medical-surgical"),
                        levels = c("Medical", "Mixed medical-surgical", "Surgical", "Cardiac or cardiothoracic", "Neurological"))]
  sc <- function(v, cuts) ifelse(is.na(v), 0L, findInterval(v, cuts))
  d[, sofa_coag := ifelse(is.na(plt), 0L, 4L - findInterval(plt, c(20, 50, 100, 150)))]
  d[, sofa_liver := sc(bili, c(1.2, 2.0, 6.0, 12.0))]
  d[, sofa_renal := sc(cr, c(1.2, 2.0, 3.5, 5.0))]
  d[, sofa_cv := fifelse(vaso == 1, 3L, fifelse(!is.na(map) & map < 70, 1L, 0L))]
  d[, sofa4 := sofa_coag + sofa_liver + sofa_renal + sofa_cv]
  if (src == "mimic") {
    lim <- (!is.na(d$limited) & d$limited) | (!is.na(d$poe_limited) & d$poe_limited)
    full <- ((!is.na(d$full_order) & d$full_order) | grepl("full code", d$poe_last)) & !lim
    d[, code_doc := as.integer(!is.na(full_order) | !is.na(poe_last))]
    d[, hospice := as.integer(grepl("hospice", tolower(dischloc)))]
    gap <- as.numeric(as.Date(d$dod) - as.Date(substr(d$depart, 1, 10)))
    d[, death7_all := as.integer(death7 == 1 | (!is.na(gap) & gap <= 7))]
  } else {
    lim <- !is.na(d$limited) & d$limited
    full <- (!is.na(d$full_order) & d$full_order) & !lim
    d[, code_doc := as.integer(!is.na(full_order))]
    d[, hospice := NA_integer_]
    d[, death7_all := NA_integer_]
  }
  d[, copd_ext := as.integer((!is.na(copd) & copd) | (!is.na(copd_past) & copd_past == 1))]
  d[, limit2 := as.integer(lim)]
  d[, full2 := as.integer(full)]
  d[, traj := factor(fcase(n_low == 0 | is.na(n_low), "No low hour",
                           !is.na(low_last2) & low_last2 == 1, "Low in final 2 h",
                           default = "Low only in earlier hours"),
                     levels = c("No low hour", "Low only in earlier hours", "Low in final 2 h"))]
  for (v in c("age", "hr", "map", "rr")) {
    b <- ns(d[[v]], df = 3)
    for (j in 1:3) set(d, j = paste0(v, "_s", j), value = as.numeric(b[, j]))
  }
  for (lv in levels(d$oxy)[-1]) set(d, j = paste0("oxy_", make.names(lv)), value = as.integer(d$oxy == lv))
  for (lv in levels(d$gcs_cat)[-1]) set(d, j = paste0("gcs_", make.names(lv)), value = as.integer(d$gcs_cat == lv))
  for (lv in levels(d$icutype)[-1]) set(d, j = paste0("icu_", make.names(lv)), value = as.integer(d$icutype == lv))
  d
}

model3_covariates <- function(d) {
  c(paste0(rep(c("age", "hr", "map", "rr"), each = 3), "_s", 1:3), "female", "logstay", "intermediate",
    grep("^icu_|^oxy_|^gcs_X|^gcs_Not", names(d), value = TRUE), "cci", "sofa4", "imv")
}
