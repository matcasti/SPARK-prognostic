# ==============================================================================
# R/models/vitaldb_outcomes.R -- outcomes of VitalDB after the end of anaesthesia, from the open tables cases.csv and labs.csv (shared by pipeline steps 24 and 27).
#   vitaldb_outcomes(case_ids)   data.table(case, aki, anaemia, liver, icu2, stay14): 1 / 0 when evaluable, NA when not
#     aki      creatinine rise of 0.3 mg/dL or more within 48 h, or 1.5 times the baseline within 7 days (KDIGO creatinine criteria); baseline = pre-operative creatinine (< 4 mg/dL); evaluable if creatinine was measured in the 7 days
#     anaemia  haemoglobin < 8 g/dL within 7 days, among patients with a baseline of 8 g/dL or more and a measurement
#     liver    aspartate aminotransferase > 120 U/L within 7 days, among patients with a baseline of 120 or less and a measurement
#     icu2     intensive-care stay of two days or more (all cases)
#     stay14   postoperative hospital stay of 14 days or more, among patients discharged alive
#   Laboratory outcomes are evaluable only when the test was ordered, which depends on the clinical course.
# ==============================================================================
vitaldb_outcomes <- function(case_ids, dir = file.path("data-raw", "vitaldb")) {
  cs <- fread(file.path(dir, "cases.csv")); cs <- cs[caseid %in% case_ids]; setkey(cs, caseid)
  lb <- fread(file.path(dir, "labs.csv")); lb <- lb[caseid %in% case_ids & name %in% c("cr", "hb", "ast")]
  lb <- merge(lb, cs[, .(caseid, aneend)], by = "caseid"); lb[, h := (dt - aneend) / 3600]; lb <- lb[h >= 0 & h <= 168]; setkey(lb, caseid)
  oc <- cs[, .(caseid, preop_cr, preop_hb, preop_ast, icu_days, death_inhosp, stay_d = (dis - opend) / 86400)]
  aki <- { x <- lb[name == "cr", .(m48 = suppressWarnings(max(result[h <= 48])), m7 = max(result)), by = caseid]; m <- merge(oc, x, by = "caseid", all.x = TRUE)
    ifelse(is.na(m$preop_cr) | m$preop_cr >= 4 | is.na(m$m7), NA_integer_, as.integer((is.finite(m$m48) & m$m48 - m$preop_cr >= 0.3) | m$m7 >= 1.5 * m$preop_cr)) }
  anaemia <- { x <- lb[name == "hb", .(mn = min(result)), by = caseid]; m <- merge(oc, x, by = "caseid", all.x = TRUE); ifelse(is.na(m$preop_hb) | m$preop_hb < 8 | is.na(m$mn), NA_integer_, as.integer(m$mn < 8)) }
  liver <- { x <- lb[name == "ast", .(mx = max(result)), by = caseid]; m <- merge(oc, x, by = "caseid", all.x = TRUE); ifelse(is.na(m$preop_ast) | m$preop_ast > 120 | is.na(m$mx), NA_integer_, as.integer(m$mx > 120)) }
  icu2 <- ifelse(is.na(oc$icu_days), NA_integer_, as.integer(oc$icu_days >= 2)); stay14 <- ifelse(is.na(oc$stay_d) | oc$death_inhosp %in% 1, NA_integer_, as.integer(oc$stay_d >= 14))
  data.table(case = oc$caseid, aki = aki, anaemia = anaemia, liver = liver, icu2 = icu2, stay14 = stay14) }
