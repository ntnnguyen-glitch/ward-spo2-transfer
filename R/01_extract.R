# Build one analysis row per eligible ICU-to-ward transfer from the raw
# MIMIC-IV v3.1 or eICU-CRD v2.0 csv.gz files. Output stays in a private folder.

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
})

raw_table <- function(root, name) {
  path <- normalizePath(file.path(root, paste0(name, ".csv.gz")), mustWork = TRUE)
  con <- gzfile(path, "rt")
  hdr <- readLines(con, n = 1)
  close(con)
  cols <- gsub('"', "", strsplit(hdr, ",", fixed = TRUE)[[1]])
  spec <- paste0("{", paste0("'", cols, "': 'VARCHAR'", collapse = ", "), "}")
  sprintf(paste0("read_csv('%s', columns = %s, header = true, delim = ',', ",
                 "quote = '\"', escape = '\"', auto_detect = false, ",
                 "max_line_size = 1048576)"),
          gsub("'", "''", path), spec)
}

open_db <- function(file, scratch, threads = 4, memory = "16GB") {
  con <- dbConnect(duckdb(), dbdir = file)
  dir.create(scratch, showWarnings = FALSE, recursive = TRUE)
  dbExecute(con, sprintf("SET temp_directory = '%s'", scratch))
  dbExecute(con, sprintf("SET threads = %d", threads))
  dbExecute(con, sprintf("SET memory_limit = '%s'", memory))
  dbExecute(con, "SET preserve_insertion_order = false")
  con
}

has_table <- function(con, name) name %in% dbListTables(con)

make <- function(con, name, sql, src, cache = FALSE) {
  if (cache && has_table(con, name)) {
    message(src, " ", name, " (cached)")
    return(invisible())
  }
  dbExecute(con, sprintf("CREATE OR REPLACE TABLE %s AS %s", name, sql))
  n <- dbGetQuery(con, sprintf("SELECT count(*) AS n FROM %s", name))$n
  message(src, " ", name, " ", n, "  ", format(Sys.time(), "%H:%M:%S"))
}

mimic_wards <- c(
  "Medicine", "Med/Surg", "Medicine/Cardiology", "Neurology", "Transplant",
  "Hematology/Oncology", "Vascular", "Med/Surg/GYN", "Surgery/Trauma",
  "Med/Surg/Trauma", "Hematology/Oncology Intermediate", "Surgery",
  "Cardiac Surgery", "Medicine/Cardiology Intermediate",
  "Cardiology Surgery Intermediate", "Medical/Surgical (Gynecology)",
  "Surgery/Pancreatic/Biliary/Bariatric", "Neuro Intermediate",
  "Surgery/Vascular/Intermediate", "Cardiology", "Thoracic Surgery",
  "Neuro Stepdown", "Surgical Intermediate", "Oncology", "Psychiatry")

sql_list <- function(x) paste0("'", gsub("'", "''", x), "'", collapse = ", ")

extract_mimic <- function(con, root) {
  r <- function(x) raw_table(root, x)
  s <- "mimic"
  make(con, "st", sprintf(
    "SELECT try_cast(stay_id AS BIGINT) id, try_cast(subject_id AS BIGINT) person,
            try_cast(hadm_id AS BIGINT) enc, intime::TIMESTAMP z, outtime::TIMESTAMP e
     FROM %s", r("icu/icustays")), s)
  make(con, "idx", sprintf(
    "SELECT st.*, lead(z) OVER (PARTITION BY enc ORDER BY z, id) nz,
            CASE WHEN p.gender = 'F' THEN 1 WHEN p.gender = 'M' THEN 0 END female,
            least(91, p.anchor_age::INT + year(z) - p.anchor_year::INT) age, 1 site,
            a.dischtime::TIMESTAMP he, try_cast(a.deathtime AS TIMESTAMP) de,
            try_cast(a.hospital_expire_flag AS INT) dead
     FROM st
     JOIN %s p ON st.person = try_cast(p.subject_id AS BIGINT)
     JOIN %s a ON st.enc = try_cast(a.hadm_id AS BIGINT)
     WHERE least(91, p.anchor_age::INT + year(z) - p.anchor_year::INT) >= 18
     QUALIFY row_number() OVER (PARTITION BY person ORDER BY z, id) = 1",
    r("hosp/patients"), r("hosp/admissions")), s)
  make(con, "ward", sprintf(
    "SELECT i.id, arg_min(tr.careunit, struct_pack(t := tr.intime::TIMESTAMP,
                                                   k := try_cast(tr.transfer_id AS BIGINT))) dest
     FROM idx i JOIN %s tr ON i.enc = try_cast(tr.hadm_id AS BIGINT)
     WHERE tr.intime::TIMESTAMP BETWEEN i.e AND i.e + INTERVAL 60 MINUTE
       AND try_cast(tr.outtime AS TIMESTAMP) > tr.intime::TIMESTAMP
       AND tr.eventtype IN ('admit', 'transfer')
       AND nullif(trim(tr.careunit), '') IS NOT NULL
     GROUP BY i.id", r("hosp/transfers")), s)
  make(con, "u", sprintf(
    "SELECT i.*, ward.dest, date_diff('minute', z, e) dur,
            date_diff('minute', e, he) remaining, date_diff('minute', e, nz) revisit,
            date_diff('minute', e, coalesce(de, he)) tilldeath,
            regexp_matches(lower(dest), 'intermediate|stepdown')::INT intermediate,
            hour(e) hour_out
     FROM idx i JOIN ward USING (id)
     WHERE dest IN (%s) AND he > e AND (de IS NULL OR de > e) AND dead IN (0, 1)",
    sql_list(mimic_wards)), s)
  make(con, "codes", sprintf(
    "SELECT u.id, d.icd_version::INT icd_version,
            upper(replace(trim(d.icd_code), '.', '')) code
     FROM u JOIN %s d ON try_cast(d.hadm_id AS BIGINT) = u.enc",
    r("hosp/diagnoses_icd")), s, cache = TRUE)
  make(con, "ce", sprintf(
    "SELECT try_cast(x.stay_id AS BIGINT) id, x.itemid, x.charttime::TIMESTAMP ct,
            lower(trim(x.value)) val, try_cast(x.valuenum AS DOUBLE) v, x.warning
     FROM %s x
     WHERE x.itemid IN ('220277','220210','224690','220045','223835','220052','225312','220181',
                        '223758','228687','229784','226732','223834','220739','223900','223901')
       AND try_cast(x.stay_id AS BIGINT) IN (SELECT id FROM u)",
    r("icu/chartevents")), s)
  make(con, "vs",
    "SELECT u.id, date_diff('second', ce.ct, u.e) / 60.0 back,
            CASE ce.itemid WHEN '220277' THEN 'sat' WHEN '220210' THEN 'rr' WHEN '224690' THEN 'rr'
              WHEN '220045' THEN 'hr' WHEN '223835' THEN 'fio'
              WHEN '220052' THEN 'art' WHEN '225312' THEN 'art' WHEN '220181' THEN 'cuff' END k, ce.v
     FROM ce JOIN u USING (id)
     WHERE ce.itemid IN ('220277','220210','224690','220045','223835','220052','225312','220181')
       AND coalesce(ce.warning, '0') <> '1'
       AND ce.ct BETWEEN greatest(u.z, u.e - INTERVAL 12 HOUR) AND u.e", s)
  make(con, "status",
    "SELECT ce.id,
            bool_or(val IN ('full code', 'full code (confirmed)', 'full code (assumed)')) full_order,
            bool_or(regexp_matches(val, 'dnr|dni|do not resuscitate|do not intubate|comfort|no cpr')) limited
     FROM ce JOIN u USING (id)
     WHERE ce.itemid IN ('223758', '228687', '229784') AND ce.ct BETWEEN u.z AND u.e
     GROUP BY ce.id", s)
  make(con, "labraw", sprintf(
    "SELECT u.id, date_diff('second', l.charttime::TIMESTAMP, u.e) lag,
            CASE l.itemid WHEN '50912' THEN 'cr' ELSE 'plt' END k,
            try_cast(l.valuenum AS DOUBLE) v
     FROM %s l JOIN u ON try_cast(l.hadm_id AS BIGINT) = u.enc
     WHERE ((l.itemid = '50912' AND lower(l.valueuom) = 'mg/dl')
            OR (l.itemid = '51265' AND lower(l.valueuom) = 'k/ul'))
       AND l.charttime::TIMESTAMP BETWEEN greatest(u.z, u.e - INTERVAL 24 HOUR) AND u.e",
    r("hosp/labevents")), s, cache = TRUE)
  make(con, "ox",
    "WITH d AS (SELECT ce.id, ce.ct, ce.val FROM ce JOIN u USING (id)
                WHERE ce.itemid = '226732' AND ce.ct BETWEEN u.e - INTERVAL 6 HOUR AND u.e),
          f AS (SELECT ce.id, ce.ct, ce.v FROM ce JOIN u USING (id)
                WHERE ce.itemid = '223834' AND ce.v BETWEEN 0 AND 80
                  AND ce.ct BETWEEN u.e - INTERVAL 6 HOUR AND u.e)
     SELECT u.id, dd.device, ff.o2flow FROM u
       LEFT JOIN (SELECT id, arg_max(val, ct) device FROM d GROUP BY id) dd USING (id)
       LEFT JOIN (SELECT id, arg_max(v, ct) o2flow FROM f GROUP BY id) ff USING (id)", s)
  make(con, "gcs",
    "WITH c AS (SELECT ce.id, ce.itemid, arg_max(ce.v, ce.ct) v FROM ce JOIN u USING (id)
                WHERE ce.itemid IN ('220739','223900','223901') AND ce.v IS NOT NULL
                  AND ce.ct BETWEEN greatest(u.z, u.e - INTERVAL 24 HOUR) AND u.e
                GROUP BY ce.id, ce.itemid)
     SELECT id, sum(v) gcs FROM c GROUP BY id HAVING count(*) = 3", s)
  make(con, "imv", sprintf(
    "SELECT u.id, 1 imv FROM u
     WHERE EXISTS (SELECT 1 FROM %s p WHERE try_cast(p.stay_id AS BIGINT) = u.id AND p.itemid = '225792')
        OR EXISTS (SELECT 1 FROM ce WHERE ce.id = u.id AND ce.itemid = '226732'
                   AND ce.val = 'endotracheal tube')", r("icu/procedureevents")), s)
  make(con, "vaso", sprintf(
    "SELECT DISTINCT u.id, 1 vaso FROM %s x JOIN u ON try_cast(x.stay_id AS BIGINT) = u.id
     WHERE x.itemid IN ('221906','221289','222315','221749','221662','221653')
       AND x.starttime::TIMESTAMP <= u.e AND x.endtime::TIMESTAMP >= u.e - INTERVAL 24 HOUR",
    r("icu/inputevents")), s)
  make(con, "bili", sprintf(
    "SELECT u.id, arg_max(try_cast(l.valuenum AS DOUBLE), l.charttime::TIMESTAMP) bili
     FROM %s l JOIN u ON try_cast(l.hadm_id AS BIGINT) = u.enc
     WHERE l.itemid = '50885' AND try_cast(l.valuenum AS DOUBLE) BETWEEN 0 AND 80
       AND l.charttime::TIMESTAMP BETWEEN u.e - INTERVAL 24 HOUR AND u.e
     GROUP BY u.id", r("hosp/labevents")), s)
  make(con, "poe", sprintf(
    "WITH o AS (SELECT p.hadm_id, p.ordertime::TIMESTAMP t, lower(d.field_value) v
                FROM %s d JOIN %s p ON d.poe_id = p.poe_id
                WHERE d.field_name = 'Code status')
     SELECT u.id, arg_max(o.v, o.t) poe_last,
            bool_or(regexp_matches(o.v, 'dnr|dni|dnar|do not|comfort')) poe_limited
     FROM u JOIN o ON try_cast(o.hadm_id AS BIGINT) = u.enc
     WHERE o.t <= u.e GROUP BY u.id", r("hosp/poe_detail"), r("hosp/poe")), s)
  make(con, "extra", sprintf(
    "SELECT u.id, a.discharge_location dischloc, try_cast(p.dod AS DATE) dod, s.first_careunit unit
     FROM u JOIN %s a ON try_cast(a.hadm_id AS BIGINT) = u.enc
            JOIN %s p ON try_cast(p.subject_id AS BIGINT) = u.person
            JOIN %s s ON try_cast(s.stay_id AS BIGINT) = u.id",
    r("hosp/admissions"), r("hosp/patients"), r("icu/icustays")), s)
  make(con, "past", "SELECT id, NULL::INT copd_past FROM u WHERE false", s)
  make(con, "sev", "SELECT id, NULL::DOUBLE aps FROM u", s)
  make(con, "counts",
    "SELECT (SELECT count(*) FROM st) icu_stays,
            (SELECT count(*) FROM idx) first_adult,
            (SELECT count(*) FROM ward) any_unit_after,
            (SELECT count(*) FROM u) ward_alive", s)
}

extract_eicu <- function(con, root) {
  r <- function(x) raw_table(root, x)
  s <- "eicu"
  make(con, "pt", sprintf(
    "SELECT try_cast(patientunitstayid AS BIGINT) id, uniquepid person,
            try_cast(patienthealthsystemstayid AS BIGINT) enc,
            try_cast(unitvisitnumber AS INT) seq, try_cast(hospitaldischargeyear AS INT) yr,
            -try_cast(hospitaladmitoffset AS INT) start_m,
            try_cast(unitdischargeoffset AS INT) dur,
            try_cast(hospitaldischargeoffset AS INT) he,
            try_cast(hospitalid AS INT) site,
            CASE WHEN age = '> 89' THEN 91 ELSE try_cast(age AS INT) END age,
            CASE gender WHEN 'Female' THEN 1 WHEN 'Male' THEN 0 END female,
            CASE hospitaldischargestatus WHEN 'Expired' THEN 1 WHEN 'Alive' THEN 0 END dead,
            unitdischargestatus alive_status, unitdischargelocation dest,
            try_cast(split_part(unitdischargetime24, ':', 1) AS INT) hour_out
     FROM %s", r("patient")), s)
  make(con, "idx",
    "WITH seqs AS (SELECT *, lead(start_m) OVER (PARTITION BY enc ORDER BY start_m, seq, id) next_m FROM pt)
     SELECT * FROM seqs
     WHERE age >= 18 AND seq = 1 AND nullif(trim(person), '') IS NOT NULL
     QUALIFY row_number() OVER (PARTITION BY person ORDER BY yr, md5(enc::VARCHAR), id) = 1", s)
  make(con, "u",
    "SELECT *, he - dur remaining, he - dur tilldeath, next_m - start_m - dur revisit,
            (dest IN ('Step-Down Unit (SDU)', 'Telemetry'))::INT intermediate
     FROM idx
     WHERE dest IN ('Floor', 'Acute Care/Floor', 'Step-Down Unit (SDU)', 'Telemetry')
       AND alive_status = 'Alive' AND he > dur AND dead IN (0, 1)", s)
  make(con, "codes", sprintf(
    "SELECT u.id, NULL::INT icd_version, upper(replace(trim(col), '.', '')) code
     FROM %s d JOIN u ON u.id = try_cast(d.patientunitstayid AS BIGINT),
          unnest(string_split(d.icd9code, ',')) t(col)", r("diagnosis")), s, cache = TRUE)
  make(con, "monitor", sprintf(
    "SELECT u.id, u.dur - try_cast(v.observationoffset AS INT) back,
            try_cast(v.sao2 AS DOUBLE) sat, try_cast(v.respiration AS DOUBLE) rr,
            try_cast(v.heartrate AS DOUBLE) hr, try_cast(v.systemicmean AS DOUBLE) art
     FROM %s v JOIN u ON u.id = try_cast(v.patientunitstayid AS BIGINT)
     WHERE try_cast(v.observationoffset AS INT) >= 0
       AND u.dur - try_cast(v.observationoffset AS INT) BETWEEN 0 AND 720",
    r("vitalPeriodic")), s, cache = TRUE)
  make(con, "aper", sprintf(
    "SELECT u.id, u.dur - try_cast(v.observationoffset AS INT) back, 'cuff' k,
            try_cast(v.noninvasivemean AS DOUBLE) v
     FROM %s v JOIN u ON u.id = try_cast(v.patientunitstayid AS BIGINT)
     WHERE try_cast(v.observationoffset AS INT) >= 0
       AND u.dur - try_cast(v.observationoffset AS INT) BETWEEN 0 AND 720",
    r("vitalAperiodic")), s, cache = TRUE)
  make(con, "fio", sprintf(
    "SELECT u.id, u.dur - try_cast(v.respchartoffset AS INT) back, 'fio' k,
            try_cast(v.respchartvalue AS DOUBLE) v
     FROM %s v JOIN u ON u.id = try_cast(v.patientunitstayid AS BIGINT)
     WHERE try_cast(v.respchartoffset AS INT) >= 0
       AND u.dur - try_cast(v.respchartoffset AS INT) BETWEEN 0 AND 720
       AND lower(trim(v.respchartvaluelabel)) IN ('fio2', 'fio2 (%%)',
                                                  'set fraction of inspired oxygen (fio2)')",
    r("respiratoryCharting")), s, cache = TRUE)
  make(con, "vs",
    "SELECT id, back::DOUBLE back, k, v FROM (UNPIVOT monitor ON sat, rr, hr, art INTO NAME k VALUE v)
     UNION ALL SELECT id, back::DOUBLE, k, v FROM aper
     UNION ALL SELECT id, back::DOUBLE, k, v FROM fio", s)
  make(con, "status", sprintf(
    "SELECT try_cast(x.patientunitstayid AS BIGINT) id,
            bool_or(lower(trim(cplitemvalue)) = 'full therapy') full_order,
            bool_or(lower(trim(cplitemvalue)) IN ('do not resuscitate', 'no cpr', 'no intubation',
              'comfort measures only', 'no cardioversion', 'no vasopressors/inotropes',
              'no augmentation of care', 'no blood products', 'no blood draws')) limited
     FROM %s x JOIN u ON u.id = try_cast(x.patientunitstayid AS BIGINT)
     WHERE x.cplgroup = 'Care Limitation'
       AND try_cast(x.cplitemoffset AS INT) BETWEEN 0 AND u.dur
     GROUP BY 1", r("carePlanGeneral")), s)
  make(con, "labraw", sprintf(
    "SELECT u.id, u.dur - try_cast(l.labresultoffset AS INT) lag,
            CASE lower(l.labname) WHEN 'creatinine' THEN 'cr' ELSE 'plt' END k,
            try_cast(l.labresult AS DOUBLE) v
     FROM %s l JOIN u ON u.id = try_cast(l.patientunitstayid AS BIGINT)
     WHERE ((lower(l.labname) = 'creatinine' AND lower(l.labmeasurenamesystem) = 'mg/dl')
            OR (lower(l.labname) = 'platelets x 1000'
                AND lower(l.labmeasurenamesystem) IN ('k/ul', 'k/mcl', '#/nl', '10^3/ul', 'k/µl')))
       AND try_cast(l.labresultoffset AS INT) BETWEEN greatest(0, u.dur - 1440) AND u.dur",
    r("lab")), s, cache = TRUE)
  make(con, "sev", sprintf(
    "SELECT u.id, max(try_cast(a.acutephysiologyscore AS DOUBLE)) aps
     FROM %s a JOIN u ON u.id = try_cast(a.patientunitstayid AS BIGINT)
     WHERE a.apacheversion = 'IVa' AND try_cast(a.acutephysiologyscore AS DOUBLE) >= 0
     GROUP BY u.id", r("apachePatientResult")), s)
  make(con, "ox", sprintf(
    "WITH d AS (SELECT u.id, try_cast(n.nursingchartoffset AS INT) t, lower(trim(n.nursingchartvalue)) val
                FROM %s n JOIN u ON u.id = try_cast(n.patientunitstayid AS BIGINT)
                WHERE n.nursingchartcelltypevalname = 'O2 Admin Device'
                  AND try_cast(n.nursingchartoffset AS INT) BETWEEN u.dur - 360 AND u.dur
                UNION ALL
                SELECT u.id, try_cast(r.respchartoffset AS INT), lower(trim(r.respchartvalue))
                FROM %s r JOIN u ON u.id = try_cast(r.patientunitstayid AS BIGINT)
                WHERE r.respchartvaluelabel IN ('O2 Device', 'Oxygen Delivery Method')
                  AND try_cast(r.respchartoffset AS INT) BETWEEN u.dur - 360 AND u.dur),
          f AS (SELECT u.id, try_cast(n.nursingchartoffset AS INT) t, try_cast(n.nursingchartvalue AS DOUBLE) v
                FROM %s n JOIN u ON u.id = try_cast(n.patientunitstayid AS BIGINT)
                WHERE n.nursingchartcelltypevalname = 'O2 L/%%'
                  AND try_cast(n.nursingchartvalue AS DOUBLE) BETWEEN 0 AND 80
                  AND try_cast(n.nursingchartoffset AS INT) BETWEEN u.dur - 360 AND u.dur
                UNION ALL
                SELECT u.id, try_cast(r.respchartoffset AS INT), try_cast(r.respchartvalue AS DOUBLE)
                FROM %s r JOIN u ON u.id = try_cast(r.patientunitstayid AS BIGINT)
                WHERE r.respchartvaluelabel IN ('LPM O2', 'Oxygen Flow Rate')
                  AND try_cast(r.respchartvalue AS DOUBLE) BETWEEN 0 AND 80
                  AND try_cast(r.respchartoffset AS INT) BETWEEN u.dur - 360 AND u.dur)
     SELECT u.id, dd.device, ff.o2flow FROM u
       LEFT JOIN (SELECT id, arg_max(val, t) device FROM d GROUP BY id) dd USING (id)
       LEFT JOIN (SELECT id, arg_max(v, t) o2flow FROM f GROUP BY id) ff USING (id)",
    r("nurseCharting"), r("respiratoryCharting"), r("nurseCharting"), r("respiratoryCharting")), s)
  make(con, "gcs", sprintf(
    "SELECT u.id, arg_max(try_cast(n.nursingchartvalue AS DOUBLE), try_cast(n.nursingchartoffset AS INT)) gcs
     FROM %s n JOIN u ON u.id = try_cast(n.patientunitstayid AS BIGINT)
     WHERE n.nursingchartcelltypevalname = 'GCS Total'
       AND try_cast(n.nursingchartvalue AS DOUBLE) BETWEEN 3 AND 15
       AND try_cast(n.nursingchartoffset AS INT) BETWEEN greatest(0, u.dur - 1440) AND u.dur
     GROUP BY u.id", r("nurseCharting")), s)
  make(con, "imv", sprintf(
    "SELECT DISTINCT u.id, 1 imv FROM %s t JOIN u ON u.id = try_cast(t.patientunitstayid AS BIGINT)
     WHERE t.treatmentstring ILIKE '%%mechanical ventilation%%'
       AND try_cast(t.treatmentoffset AS INT) BETWEEN 0 AND u.dur", r("treatment")), s)
  make(con, "vaso", sprintf(
    "SELECT DISTINCT u.id, 1 vaso FROM %s x JOIN u ON u.id = try_cast(x.patientunitstayid AS BIGINT)
     WHERE regexp_matches(lower(x.drugname), 'norepinephrine|levophed|epinephrine|vasopressin|phenylephrine|dopamine|dobutamine')
       AND try_cast(x.drugrate AS DOUBLE) > 0
       AND try_cast(x.infusionoffset AS INT) BETWEEN u.dur - 1440 AND u.dur", r("infusionDrug")), s)
  make(con, "bili", sprintf(
    "SELECT u.id, arg_max(try_cast(l.labresult AS DOUBLE), try_cast(l.labresultoffset AS INT)) bili
     FROM %s l JOIN u ON u.id = try_cast(l.patientunitstayid AS BIGINT)
     WHERE lower(l.labname) = 'total bilirubin' AND try_cast(l.labresult AS DOUBLE) BETWEEN 0 AND 80
       AND try_cast(l.labresultoffset AS INT) BETWEEN u.dur - 1440 AND u.dur
     GROUP BY u.id", r("lab")), s)
  make(con, "poe", "SELECT id, NULL::VARCHAR poe_last, NULL::BOOLEAN poe_limited FROM u", s)
  make(con, "past", sprintf(
    "SELECT DISTINCT u.id, 1 copd_past FROM %s h JOIN u ON u.id = try_cast(h.patientunitstayid AS BIGINT)
     WHERE h.pasthistorypath ILIKE '%%COPD%%'", r("pastHistory")), s)
  make(con, "extra", sprintf(
    "SELECT u.id, p.hospitaldischargelocation dischloc, NULL::DATE dod, p.unittype unit
     FROM u JOIN %s p ON u.id = try_cast(p.patientunitstayid AS BIGINT)", r("patient")), s)
  make(con, "counts",
    "SELECT (SELECT count(*) FROM pt) icu_stays,
            (SELECT count(*) FROM idx) first_adult,
            (SELECT count(*) FROM u) ward_alive", s)
}

# Hourly medians over the final 12 h, then summaries over the final 6 h.
summarise_hours <- function(con, s) {
  make(con, "valid",
    "SELECT id, back, k,
            median(CASE WHEN k = 'fio' AND v >= 21 THEN v / 100 ELSE v END) v
     FROM vs
     WHERE (k = 'sat' AND v BETWEEN 50 AND 100) OR (k = 'rr' AND v BETWEEN 3 AND 70)
        OR (k = 'hr' AND v BETWEEN 20 AND 250) OR (k IN ('cuff', 'art') AND v BETWEEN 20 AND 200)
        OR (k = 'fio' AND (v BETWEEN 21 AND 100 OR v BETWEEN 0.21 AND 1))
     GROUP BY id, back, k", s)
  make(con, "hourly",
    "WITH vit AS (
       SELECT id, back, k, v FROM valid WHERE k NOT IN ('cuff', 'art')
       UNION ALL
       SELECT id, back, 'map', coalesce(max(v) FILTER (WHERE k = 'art'), max(v) FILTER (WHERE k = 'cuff'))
       FROM valid WHERE k IN ('art', 'cuff') GROUP BY id, back)
     SELECT id, least(11, greatest(0, ceil(back / 60.0)::INT - 1)) h, k, median(v) v
     FROM vit GROUP BY id, h, k", s)
  parts <- unlist(lapply(c("rr", "sat", "hr", "map", "fio"), function(k) c(
    sprintf("avg(v) FILTER (WHERE k = '%s' AND h < 6) %s", k, k),
    sprintf("count(*) FILTER (WHERE k = '%s' AND h < 6) n_%s", k, k))))
  parts <- c(parts,
    "avg((v < 90)::INT) FILTER (WHERE k = 'sat' AND h < 6) low90",
    "avg((v < 92)::INT) FILTER (WHERE k = 'sat' AND h < 6) low92",
    "min(v) FILTER (WHERE k = 'sat' AND h < 6) min_sat",
    "max(v) FILTER (WHERE k = 'rr' AND h < 6) rr_max",
    "arg_min(v, h) FILTER (WHERE k = 'rr' AND h < 6) rr_last",
    "sum((v < 92)::INT) FILTER (WHERE k = 'sat' AND h < 6) n_low",
    "max((v < 92)::INT) FILTER (WHERE k = 'sat' AND h < 2) low_last2",
    "max((v < 92)::INT) FILTER (WHERE k = 'sat' AND h BETWEEN 2 AND 5) low_early")
  make(con, "feat", paste("SELECT id,", paste(parts, collapse = ", "),
                          "FROM hourly GROUP BY id"), s)
  make(con, "dx",
    "SELECT id, bool_or(regexp_matches(code, '^(491|492|496|J4[1-4])')) copd
     FROM codes GROUP BY id", s)
  make(con, "labs",
    "WITH clean AS (
       SELECT id, k, lag, min(v) v FROM labraw
       WHERE (k = 'cr' AND v BETWEEN 0.1 AND 30) OR (k = 'plt' AND v BETWEEN 1 AND 2000)
       GROUP BY id, k, lag HAVING count(DISTINCT v) = 1)
     SELECT id, arg_min(v, lag) FILTER (WHERE k = 'cr') cr,
            arg_min(v, lag) FILTER (WHERE k = 'plt') plt
     FROM clean GROUP BY id", s)
}

extract_source <- function(src, root, private, threads = 6) {
  dir.create(private, showWarnings = FALSE, recursive = TRUE)
  Sys.umask("077")
  con <- open_db(file.path(private, paste0(src, ".duckdb")),
                 file.path(private, paste0("spill_", src)), threads)
  on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
  if (src == "mimic") extract_mimic(con, root) else extract_eicu(con, root)
  summarise_hours(con, src)
  depart <- if (src == "mimic") "u.e::VARCHAR" else "NULL::VARCHAR"
  d <- dbGetQuery(con, sprintf(
    "SELECT u.id, u.site, u.age, u.female, u.dur, u.intermediate, u.hour_out, u.dead,
            u.remaining, u.tilldeath, u.revisit, u.dest,
            dx.copd, status.full_order, status.limited, labs.cr, labs.plt, sev.aps,
            ox.device, ox.o2flow, gcs.gcs, coalesce(imv.imv, 0) imv, coalesce(vaso.vaso, 0) vaso,
            bili.bili, poe.poe_last, poe.poe_limited, extra.dischloc, extra.dod, extra.unit, past.copd_past,
            %s depart, feat.* EXCLUDE (id)
     FROM u LEFT JOIN dx USING (id) LEFT JOIN feat USING (id)
            LEFT JOIN status USING (id) LEFT JOIN labs USING (id) LEFT JOIN sev USING (id)
            LEFT JOIN ox USING (id) LEFT JOIN gcs USING (id) LEFT JOIN imv USING (id)
            LEFT JOIN vaso USING (id) LEFT JOIN bili USING (id) LEFT JOIN poe USING (id)
            LEFT JOIN extra USING (id) LEFT JOIN past USING (id)", depart))
  codes <- dbGetQuery(con, "SELECT * FROM codes")
  counts <- dbGetQuery(con, "SELECT * FROM counts")
  saveRDS(list(data = d, codes = codes, counts = counts),
          file.path(private, paste0(src, "_analysis.rds")))
  invisible(nrow(d))
}
