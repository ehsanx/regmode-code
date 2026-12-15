#!/usr/bin/env Rscript
# Every result quoted in the manuscript and appendix text, as a LaTeX macro.
#   numbers.tex : \newcommand lines read by both documents
#   numbers.csv : macro, value, source file, selector  (the claim -> data product map for text numbers)
# Inputs: products of scripts 03, 04, 07, 08, 09 in --out, and the saved records and design
# aggregates in --in. Nothing is typed by hand: a number that cannot be derived stops the build.
#
#   Rscript revision/R/10_numbers.R [--in revision/inputs] [--out revision/generated]

source(file.path(Sys.getenv("REVISION_DIR", "revision"), "R", "00_common.R"))
opt <- parse_args(list(`in` = file.path(revision_dir(), "inputs"), out = file.path(revision_dir(), "generated")))
rd <- function(dir, f) read.csv(file.path(dir, f), stringsAsFactors = FALSE, check.names = FALSE)

P    <- rd(opt$out, "performance_all.csv")
D1   <- rd(opt$out, "display1_performance.csv")
D1p  <- rd(opt$out, "display1_paired.csv")
CV   <- rd(opt$out, "coverage_curve_summary.csv")
D2p  <- rd(opt$out, "display2_paired_rmse.csv")
CL   <- rd(opt$out, "clipping_table.csv")
SUP  <- rd(opt$out, "support_table.csv")
LIM  <- rd(opt$out, "limits_vs_saved.csv")
FAIL <- rd(opt$out, "failures.csv")
des  <- file.path(opt$`in`, "design")
TR   <- rd(des, "design_truths.csv")
COH  <- rd(des, "design_cohort.csv")
EX   <- rd(des, "design_replicate_example.csv")
DUP  <- rd(des, "design_duplicates.csv")
PKG  <- rd(des, "design_package_convention.csv")
DSUP <- rd(des, "design_support.csv")
VER  <- rd(des, "verification_regeneration.csv")
CELLS <- rd(opt$`in`, "cells.csv")
PROV <- rd(opt$`in`, "archive_provenance.csv")
recM <- read_csv_gz(file.path(opt$`in`, "records_main.csv.gz"))
recC <- read_csv_gz(file.path(opt$`in`, "records_crossfit.csv.gz"))

# ---- formatting ------------------------------------------------------------------------------
neg <- function(s) sub("^-", "\\\\ensuremath{-}", s)                      # minus sign valid in text and math
f   <- function(x, d) neg(formatC(x, format = "f", digits = d))           # plain number
sgn <- function(x, d) { s <- formatC(x, format = "f", digits = d)         # explicit sign
  if (as.numeric(s) > 0) paste0("+", s) else if (as.numeric(s) == 0) sub("^-", "", s) else neg(s) }
pp  <- function(x, d = 2) f(100 * x, d)                                   # proportion -> percentage points
spp <- function(x, d = 2) sgn(100 * x, d)
big <- function(n) gsub(",", "{,}", formatC(round(n), format = "d", big.mark = ","), fixed = TRUE)
one <- function(x, what) { if (length(x) != 1L || is.na(x)) stop("not exactly one value for ", what, call. = FALSE); x }

# A literal upper/lower bound must still enclose the source values after printing.
# Work in the units of the text. Check the decimal string before adding TeX signs.
bound <- function(x, digits, side = c("upper", "lower"), signed = FALSE) {
  side <- match.arg(side)
  stopifnot(length(x) > 0L, all(is.finite(x)))
  scale <- 10^digits
  upper <- side == "upper"
  y <- if (upper) ceiling(max(x) * scale) else floor(min(x) * scale)
  text <- formatC(y / scale, format = "f", digits = digits)
  printed <- as.numeric(text)
  stopifnot(if (upper) all(x <= printed) else all(x >= printed))
  if (signed && printed > 0) paste0("+", text) else neg(text)
}
scientific <- function(x) {
  if (x == 0) return("0")
  z <- strsplit(sprintf("%.2e", x), "e", fixed = TRUE)[[1L]]
  sprintf("$%s\\times 10^{%d}$", z[1L], as.integer(z[2L]))
}

vals <- character(); src <- list()
def <- function(name, value, file, selector) {
  if (name %in% names(vals)) stop("macro defined twice: ", name, call. = FALSE)
  vals[[name]] <<- as.character(value)
  src[[length(src) + 1L]] <<- data.frame(macro = name, value = as.character(value), source = file,
                                         selector = selector, stringsAsFactors = FALSE)
}
perf_get <- function(cell, key, field) one(P[[field]][P$cell_id == cell & P$key == key], paste(cell, key, field))
d1_get   <- function(cell, key, field) one(D1[[field]][D1$cell_id == cell & D1$key == key], paste(cell, key, field))
d1p_get  <- function(cell, fam, field) one(D1p[[field]][D1p$cell_id == cell & D1p$family == fam], paste(cell, fam, field))
d2p_get  <- function(cell, field) one(D2p[[field]][D2p$cell_id == cell & D2p$a == "gcomp" & D2p$b == "tmle_sl"], paste(cell, field))
coh_get  <- function(q) as.numeric(one(COH$value[COH$quantity == q], q))
tr_get   <- function(cell, field) one(TR[[field]][TR$cell_id == cell], paste(cell, field))
cl_get   <- function(oc, fl, field) one(CL[[field]][CL$outcome == oc & abs(CL$floor - fl) < 1e-9], paste(oc, fl, field))
lim_get  <- function(cell, key, field) one(LIM[[field]][LIM$cell_id == cell & LIM$key == key], paste(cell, key, field))
sup_get  <- function(K, field) one(SUP[[field]][as.character(SUP$K) == as.character(K)], paste(K, field))
PA <- "performance_all.csv"; DP <- "display1_performance.csv"

# ---- cohort and design (Section 2) --------------------------------------------------------------
def("nCohort", big(coh_get("n")), "design/design_cohort.csv", "n")
def("nCovariates", coh_get("n_covariates"), "design/design_cohort.csv", "n_covariates")
def("nColumns", coh_get("n_design_columns"), "design/design_cohort.csv", "n_design_columns")
stopifnot(coh_get("n_distinct_covariate_profiles") == coh_get("n"))
stopifnot(coh_get("outcome_design_rank") == 2 + coh_get("n_design_columns"))
def("outcomeRank", coh_get("outcome_design_rank"), "design/design_cohort.csv", "outcome_design_rank")
def("negativeEffectN", big(coh_get("nonlinear_negative_effect")), "design/design_cohort.csv", "nonlinear_negative_effect")
def("negativeEffectPct", pp(coh_get("nonlinear_negative_effect") / coh_get("n"), 1),
    "design/design_cohort.csv", "nonlinear_negative_effect / n")
def("nTreated", big(coh_get("n_treated")), "design/design_cohort.csv", "n_treated")
def("pctTreated", f(100 * coh_get("treated_fraction"), 1), "design/design_cohort.csv", "treated_fraction")
def("nDeaths", big(coh_get("n_source_outcome_events")), "design/design_cohort.csv", "n_source_outcome_events")
def("pctDeaths", f(100 * coh_get("source_outcome_risk"), 1), "design/design_cohort.csv", "source_outcome_risk")
def("psMin", f(coh_get("propensity_min"), 4), "design/design_cohort.csv", "propensity_min")
def("psMax", f(coh_get("propensity_max"), 3), "design/design_cohort.csv", "propensity_max")
bp_low <- "mean_std_meanbp1_fitted_propensity_below_005"
def("meanBpBelowFive", f(coh_get(bp_low), 2), "design/design_cohort.csv", bp_low)
def("psCorBP", f(coh_get("cor_fitted_propensity_std_meanbp1"), 2), "design/design_cohort.csv", "cor_fitted_propensity_std_meanbp1")
def("sourceCondLogOR", f(coh_get("source_fitted_conditional_log_or_treatment"), 3), "design/design_cohort.csv",
    "source_fitted_conditional_log_or_treatment")

def("truthAdd", f(tr_get("c01", "truth_recomputed"), 4), "design/design_truths.csv", "c01 truth_recomputed")
def("truthNonlin", f(tr_get("c02", "truth_recomputed"), 4), "design/design_truths.csv", "c02 truth_recomputed")
def("truthAddLong", f(tr_get("c01", "truth_recomputed"), 6), "design/design_truths.csv", "c01 truth_recomputed")
def("truthNonlinLong", f(tr_get("c02", "truth_recomputed"), 6), "design/design_truths.csv", "c02 truth_recomputed")
def("truthSix", f(tr_get("k006_ST", "truth_recomputed"), 4), "design/design_truths.csv", "k006_ST truth_recomputed")
def("truthFortyFive", f(tr_get("k045_ST", "truth_recomputed"), 3), "design/design_truths.csv", "k045_ST truth_recomputed")
def("truthEtaHalfAdd", f(tr_get("c13", "truth_recomputed"), 4), "design/design_truths.csv", "c13 truth_recomputed")
def("truthEtaHalfNonlin", f(tr_get("c14", "truth_recomputed"), 4), "design/design_truths.csv", "c14 truth_recomputed")
def("truthEtaHighAdd", f(tr_get("c15", "truth_recomputed"), 4), "design/design_truths.csv", "c15 truth_recomputed")
def("truthEtaHighNonlin", f(tr_get("c16", "truth_recomputed"), 4), "design/design_truths.csv", "c16 truth_recomputed")
def("truthMaxAbsDiff", scientific(max(TR$abs_diff)), "design/design_truths.csv", "max abs_diff, 27 cells")
stopifnot(max(TR$abs_diff) < 1e-15)
def("eventRateSource", f(tr_get("c01", "event_rate_source_treatment"), 4), "design/design_truths.csv", "c01 event_rate_source_treatment")
def("eventRateSourceNonlin", f(tr_get("c02", "event_rate_source_treatment"), 4), "design/design_truths.csv", "c02 event_rate_source_treatment")
def("eventRateGtFiveAdd", f(tr_get("c05", "event_rate_design_law"), 4), "design/design_truths.csv", "c05 event_rate_design_law")
def("eventRateGtFiveNonlin", f(tr_get("c10", "event_rate_design_law"), 4), "design/design_truths.csv", "c10 event_rate_design_law")
def("treatedFracGtFive", f(100 * tr_get("c05", "treated_fraction_design_law"), 1), "design/design_truths.csv", "c05 treated_fraction_design_law")
def("riskOne", f(tr_get("c01", "risk_treated_m1"), 4), "design/design_truths.csv", "c01 risk_treated_m1")
def("riskZero", f(tr_get("c01", "risk_control_m0"), 4), "design/design_truths.csv", "c01 risk_control_m0")
def("margLogOR", f(tr_get("c01", "marginal_log_or"), 3), "design/design_truths.csv", "c01 marginal_log_or")
def("margLogORNonlin", f(tr_get("c02", "marginal_log_or"), 3), "design/design_truths.csv", "c02 marginal_log_or")
def("margRR", f(tr_get("c01", "marginal_rr"), 2), "design/design_truths.csv", "c01 marginal_rr")
def("condLogOR", f(tr_get("c01", "injected_log_or"), 3), "design/design_truths.csv", "c01 injected_log_or")

ex <- function(cell, field) one(EX[[field]][EX$cell_id == cell], paste(cell, field))
def("exStDistinct", big(ex("c01", "distinct_source_patients")), "design/design_replicate_example.csv", "c01 distinct_source_patients")
def("exStNotDrawn", big(ex("c01", "source_patients_not_drawn")), "design/design_replicate_example.csv", "c01 source_patients_not_drawn")
def("exStRepeatRows", big(ex("c01", "rows_whose_patient_drawn_more_than_once")), "design/design_replicate_example.csv",
    "c01 rows_whose_patient_drawn_more_than_once")
def("exStMaxCopies", c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine")[ex("c01", "max_copies_of_one_patient")],
    "design/design_replicate_example.csv", "c01 max_copies_of_one_patient")
def("exStMaxCopiesNum", ex("c01", "max_copies_of_one_patient"), "design/design_replicate_example.csv", "c01 max_copies_of_one_patient")
def("exGtMaxCopiesNum", ex("c05", "max_copies_of_one_patient"), "design/design_replicate_example.csv", "c05 max_copies_of_one_patient")
def("exGtNotDrawn", big(ex("c05", "source_patients_not_drawn")), "design/design_replicate_example.csv", "c05 source_patients_not_drawn")
def("exGtRepeatRows", big(ex("c05", "rows_whose_patient_drawn_more_than_once")), "design/design_replicate_example.csv",
    "c05 rows_whose_patient_drawn_more_than_once")
def("exStTreated", big(as.numeric(ex("c01", "treated_rows"))), "design/design_replicate_example.csv", "c01 treated_rows")
def("exStDeaths", big(ex("c01", "deaths")), "design/design_replicate_example.csv", "c01 deaths")
def("exStCrude", f(ex("c01", "unadjusted_rd"), 4), "design/design_replicate_example.csv", "c01 unadjusted_rd")
def("exStSeed", ex("c01", "seed_data"), "design/design_replicate_example.csv", "c01 seed_data")
def("exGtTreated", big(as.numeric(ex("c05", "treated_rows"))), "design/design_replicate_example.csv", "c05 treated_rows")
def("exGtDeaths", big(ex("c05", "deaths")), "design/design_replicate_example.csv", "c05 deaths")
stopifnot(ex("c01", "patients_with_copies_in_both_arms") == 0)            # impossible under sampled treatment
def("exStBothArms", big(ex("c01", "patients_with_copies_in_both_arms")), "design/design_replicate_example.csv",
    "c01 patients_with_copies_in_both_arms")
def("exGtBothArms", big(ex("c05", "patients_with_copies_in_both_arms")), "design/design_replicate_example.csv",
    "c05 patients_with_copies_in_both_arms")
def("exGtDistinct", big(ex("c05", "distinct_source_patients")), "design/design_replicate_example.csv", "c05 distinct_source_patients")
def("exGtCrude", f(ex("c05", "unadjusted_rd"), 4), "design/design_replicate_example.csv", "c05 unadjusted_rd")
def("exGtSeed", ex("c05", "seed_data"), "design/design_replicate_example.csv", "c05 seed_data")

# ---- support (Sections 3 and 5.4) -------------------------------------------------------------------
ds <- function(K, field, oc = "correct") one(DSUP[[field]][as.character(DSUP$K) == as.character(K) & DSUP$outcome == oc], paste(K, field))
def("minTreatedEleven", f(ds(11, "overlap_floor"), 3), "design/design_support.csv", "K=11 overlap_floor")
def("minTreatedSix", f(ds(6, "overlap_floor"), 3), "design/design_support.csv", "K=6 overlap_floor")
def("minTreatedTwentyThree", f(ds(23, "overlap_floor"), 3), "design/design_support.csv", "K=23 overlap_floor")
def("massFortyFive", f(ds(45, "single_treatment_mass"), 3), "design/design_support.csv", "K=45 single_treatment_mass")
def("massFortyFivePct", f(100 * ds(45, "single_treatment_mass"), 1), "design/design_support.csv", "K=45 single_treatment_mass")
def("idLowFortyFive", f(ds(45, "id_lower"), 3), "design/design_support.csv", "K=45 id_lower")
def("idHighFortyFive", f(ds(45, "id_upper"), 3), "design/design_support.csv", "K=45 id_upper")
def("idLowFull", f(ds("Inf", "id_lower"), 3), "design/design_support.csv", "full resolution, additive, id_lower")
def("idHighFull", f(ds("Inf", "id_upper"), 3), "design/design_support.csv", "full resolution, additive, id_upper")
def("idLowFullNonlin", f(ds("Inf", "id_lower", "wrong"), 3), "design/design_support.csv", "full resolution, nonlinear, id_lower")
def("idHighFullNonlin", f(ds("Inf", "id_upper", "wrong"), 3), "design/design_support.csv", "full resolution, nonlinear, id_upper")
def("treatedOnlyMassFull", f(ds("Inf", "treated_only_mass"), 3), "design/design_support.csv", "full resolution treated_only_mass")
def("controlOnlyMassFull", f(ds("Inf", "control_only_mass"), 3), "design/design_support.csv", "full resolution control_only_mass")

cfST <- recC[recC$cell_id == "cf_ST_fine", ]; cfGT <- recC[recC$cell_id == "cf_GT05_fine", ]
max_len <- 2 * Z975 * max(cfST$se_tmle_cf, cfST$se_aipw_cf, na.rm = TRUE)
stopifnot(max_len < 0.05)
def("maxLenStOof", f(max_len, 3), "records_crossfit.csv.gz", "cf_ST_fine: 2 x 1.96 x max(se_tmle_cf, se_aipw_cf)")
def("maxLenGtOof", f(2 * Z975 * max(cfGT$se_tmle_cf, cfGT$se_aipw_cf, na.rm = TRUE), 3), "records_crossfit.csv.gz",
    "cf_GT05_fine: 2 x 1.96 x max(se_tmle_cf, se_aipw_cf)")
def("covStGcompAdd", pp(perf_get("c01", "gcomp", "coverage"), 1), PA, "c01 gcomp coverage")
def("covStGcompNonlin", pp(perf_get("c02", "gcomp", "coverage"), 1), PA, "c02 gcomp coverage")

for (kk in list(c(6, "Six"), c(11, "Eleven"), c(23, "TwentyThree"), c(45, "FortyFive"))) {
  def(paste0("covStK", kk[2], "TmleSl"), pp(sup_get(kk[1], "cov_tmle_sl_ST"), 1), "support_table.csv", paste0("K=", kk[1], " cov_tmle_sl_ST"))
  def(paste0("covStK", kk[2], "TmleGlm"), pp(sup_get(kk[1], "cov_tmle_glm_ST"), 1), "support_table.csv", paste0("K=", kk[1], " cov_tmle_glm_ST"))
}
def("covStFullTmleSl", pp(perf_get("c01", "tmle_sl", "coverage"), 1), PA, "c01 tmle_sl coverage")
def("covStFullTmleGlm", pp(perf_get("c01", "tmle_glm", "coverage"), 1), PA, "c01 tmle_glm coverage")
def("covStFullAipwSl", pp(perf_get("c01", "aipw_sl", "coverage"), 1), PA, "c01 aipw_sl coverage")
def("covGtKMin", pp(min(SUP$cov_tmle_sl_GT), 1), "support_table.csv", "min cov_tmle_sl_GT over resolutions")
def("covGtKMax", pp(max(SUP$cov_tmle_sl_GT), 1), "support_table.csv", "max cov_tmle_sl_GT over resolutions")

# ---- Display 1: out-of-fold comparison (Section 5.1) ---------------------------------------------------
ncf <- unique(D1$n_attempt); stopifnot(length(ncf) == 1L)
def("nCf", ncf, DP, "n_attempt (all cells)")
def("mcseCovHalf", bound(100 * sqrt(0.25 / ncf), 2), DP, "sqrt(0.25 / n_attempt), the largest MCSE of a coverage")
whole <- function(x) { stopifnot(abs(x - round(x)) < 1e-6); round(x) }
for (z in list(c("cf_ST_fine", "St"), c("cf_GT05_fine", "Gt"))) {
  cell <- z[1]; tag <- z[2]
  for (k in list(c("tmle_cf", "TmleOof"), c("aipw_cf", "AipwOof"), c("tmle_sl", "TmleIns"), c("aipw_sl", "AipwIns"))) {
    g <- function(field) d1_get(cell, k[1], field)
    def(paste0("cov", tag, k[2]), pp(g("coverage"), 1), DP, paste(cell, k[1], "coverage"))
    def(paste0("mcse", tag, k[2]), pp(g("mcse_cov"), 1), DP, paste(cell, k[1], "mcse_cov"))
    def(paste0("ratio", tag, k[2]), f(g("se_ratio"), 2), DP, paste(cell, k[1], "se_ratio"))
    def(paste0("bias", tag, k[2]), spp(g("bias")), DP, paste(cell, k[1], "bias"))
    def(paste0("sd", tag, k[2]), pp(g("emp_sd")), DP, paste(cell, k[1], "emp_sd"))
    def(paste0("rmsSe", tag, k[2]), pp(g("rms_se")), DP, paste(cell, k[1], "rms_se"))
    def(paste0("covEmp", tag, k[2]), pp(g("cov_emp_sd"), 1), DP, paste(cell, k[1], "cov_emp_sd"))
    def(paste0("nCov", tag, k[2]), whole(g("coverage") * g("n_cov")), DP, paste(cell, k[1], "coverage x n_cov"))
    def(paste0("missBelow", tag, sub("Oof|Ins", "", k[2]), sub("Tmle|Aipw", "", k[2])), g("miss_below"), DP, paste(cell, k[1], "miss_below"))
    def(paste0("missAbove", tag, sub("Oof|Ins", "", k[2]), sub("Tmle|Aipw", "", k[2])), g("miss_above"), DP, paste(cell, k[1], "miss_above"))
  }
  for (fam in c("TMLE", "AIPW")) {
    nm <- if (fam == "TMLE") "Tmle" else "Aipw"
    def(paste0("gain", tag, nm), pp(d1p_get(cell, fam, "gain"), 1), "display1_paired.csv", paste(cell, fam, "gain"))
    def(paste0("gain", tag, nm, "Mcse"), pp(d1p_get(cell, fam, "mcse"), 1), "display1_paired.csv", paste(cell, fam, "mcse"))
  }
}
# reader-facing aliases for the misses of the out-of-fold fits under sampled treatment
def("missBelowStTmle", d1_get("cf_ST_fine", "tmle_cf", "miss_below"), DP, "cf_ST_fine tmle_cf miss_below")
def("missAboveStTmle", d1_get("cf_ST_fine", "tmle_cf", "miss_above"), DP, "cf_ST_fine tmle_cf miss_above")
def("missBelowStAipw", d1_get("cf_ST_fine", "aipw_cf", "miss_below"), DP, "cf_ST_fine aipw_cf miss_below")
def("missAboveStAipw", d1_get("cf_ST_fine", "aipw_cf", "miss_above"), DP, "cf_ST_fine aipw_cf miss_above")
def("covStTmleGlmCf", pp(perf_get("cf_ST_fine", "tmle_glm", "coverage"), 1), PA, "cf_ST_fine tmle_glm coverage")
def("ratioStTmleGlmCf", f(perf_get("cf_ST_fine", "tmle_glm", "se_ratio"), 2), PA, "cf_ST_fine tmle_glm se_ratio")
def("nStTmleGlmCf", perf_get("cf_ST_fine", "tmle_glm", "n_cov"), PA, "cf_ST_fine tmle_glm n_cov")
k6 <- 100 * D1$coverage[D1$cell_id == "cf_ST_k006" & D1$key %in% c("tmle_sl", "tmle_cf", "aipw_sl", "aipw_cf")]
stopifnot(length(k6) == 4L)
def("covKsixMin", f(min(k6), 1), DP, "cf_ST_k006: min coverage over the four super learner fits")
def("covKsixMax", f(max(k6), 1), DP, "cf_ST_k006: max coverage over the four super learner fits")
shared <- VER[VER$check == "shared_seeds_c01_vs_cf_ST_fine", ]
stopifnot(nrow(shared) > 0, all(shared$n_one_missing == 0), max(shared$max_abs_diff) == 0)
def("nSharedDatasets", unique(shared$n_compared), "design/verification_regeneration.csv", "shared_seeds_c01_vs_cf_ST_fine n_compared")
# These two cells share a generator. Match both seeds, then check saved fits.
cell_one <- recM[recM$cell_id == "c01", ]
cell_cf <- recC[recC$cell_id == "cf_ST_fine", ]
keys <- c("seed_data", "seed_fit")
common <- merge(cell_one, cell_cf, by = keys, suffixes = c("_main", "_cf"))
stopifnot(!anyDuplicated(cell_one[keys]), !anyDuplicated(cell_cf[keys]),
          nrow(common) == unique(shared$n_compared), length(unique(common$chunk_cf)) == 16,
          all(table(common$chunk_cf) == 20), all(common$rep_cf <= 20))
for (field in c("est_tmle_sl", "se_tmle_sl", "est_aipw_sl", "se_aipw_sl")) {
  stopifnot(identical(common[[paste0(field, "_main")]], common[[paste0(field, "_cf")]]))
}
def("nSharedAipw", sum(is.finite(common$est_aipw) & is.finite(common$se_aipw)),
    "records_main.csv.gz + records_crossfit.csv.gz", "finite logistic AIPW intervals in c01 shared with cf_ST_fine")
single <- DSUP[DSUP$outcome == "correct" & DSUP$K == 45, ]
stopifnot(nrow(single) == 1L, single$n_single_treatment_profiles == 1, single$treated_only_mass == 0)
def("nSingleControls", round(single$control_only_mass * coh_get("n")),
    "design/design_support.csv", "K = 45, additive, control_only_mass times cohort size")
def("meanSeStTmleOof", pp(d1_get("cf_ST_fine", "tmle_cf", "mean_se")), DP, "cf_ST_fine tmle_cf mean_se")
def("meanSeStTmleIns", pp(d1_get("cf_ST_fine", "tmle_sl", "mean_se")), DP, "cf_ST_fine tmle_sl mean_se")

# Interval widths, a normal reference and coverage averaged across compatible targets.
wf <- "display1_widths.csv"; af <- "display1_areas.csv"
widths <- rd(opt$out, wf); areas <- rd(opt$out, af)
def("widthDraws", big(one(unique(widths$bootstrap_draws), "bootstrap count")), wf, "bootstrap_draws")
def("widthSeed", one(unique(widths$seed), "bootstrap seed"), wf, "seed")
tags <- c(tmle_cf = "Tmle", aipw_cf = "Aipw", tmle_glm = "Glm")
for (key in names(tags)) {
  k <- tags[[key]]
  w <- widths[widths$key == key, ]
  stopifnot(nrow(w) == 1L)
  def(paste0("normalEmp", k), pp(w$normal_emp_ST, 1), wf, paste(key, "normal_emp_ST"))
  def(paste0("diffEmp", k), spp(w$emp_diff, 1), wf, paste(key, "emp_diff"))
  if (k == "Glm") def("covEmpStGlm", pp(w$emp_ST, 1), wf, paste(key, "emp_ST"))
  if (k != "Glm") {
    a <- areas[areas$key == key, ]
    stopifnot(nrow(a) == 1L, a$n == a$n_inside, a$width == 1)
    def(paste0("uniform", k), pp(a$uniform_coverage), af, paste(key, "uniform_coverage"))
  }
}

# Post hoc differences in coverage. Keep design and estimator comparisons separate.
df <- "display1_designs.csv"; ef <- "display1_estimators.csv"; sf <- "support_paired.csv"
design <- rd(opt$out, df); est <- rd(opt$out, ef); pair <- rd(opt$out, sf)
for (label in c("Tmle", "Aipw", "Interaction")) {
  key <- if (label == "Interaction") "tmle_minus_aipw" else tolower(label)
  row <- design[design$key == key, ]
  stopifnot(nrow(row) == 1L)
  def(paste0("diffDesign", label), spp(row$gt_minus_st, 1), df, paste(key, "gt_minus_st"))
  def(paste0("diffDesign", label, "Mcse"), pp(row$mcse), df, paste(key, "mcse"))
}
for (label in c("St", "Gt")) {
  cell <- if (label == "St") "cf_ST_fine" else "cf_GT05_fine"
  row <- est[est$cell_id == cell, ]
  stopifnot(nrow(row) == 1L)
  def(paste0("diffEstimator", label), spp(row$tmle_minus_aipw, 1), ef, paste(cell, "tmle_minus_aipw"))
  def(paste0("diffEstimator", label, "Mcse"), pp(row$mcse, 1), ef, paste(cell, "mcse"))
  def(paste0("sdEstimatorDiff", label), pp(row$sd_est_diff), ef, paste(cell, "sd_est_diff"))
}
for (label in c("Eleven", "TwentyThree", "FortyFive", "Full")) {
  k <- switch(label, Eleven = 11, TwentyThree = 23, FortyFive = 45, Full = Inf)
  row <- pair[pair$K == k & pair$design == "ST", ]
  stopifnot(nrow(row) == 1L)
  def(paste0("diffRes", label), spp(row$tmle_minus_aipw, 1), sf, paste(row$cell_id, "tmle_minus_aipw"))
}
def("maxGtGap", pp(max(abs(pair$tmle_minus_aipw[pair$design == "GT"])), 1), sf,
    "max absolute tmle_minus_aipw among GT resolutions")

# coverage as a function of the scored value (script 03): maximum over all values, and the normal
# approximation at zero bias with the observed ratio of reported to empirical uncertainty
CS <- "coverage_curve_summary.csv"
cv_get <- function(cell, key, field) one(CV[[field]][CV$cell_id == cell & CV$key == key], paste(cell, key, field))
for (k in list(c("tmle_cf", "TmleOof"), c("aipw_cf", "AipwOof"), c("tmle_sl", "TmleIns"), c("aipw_sl", "AipwIns"))) {
  stopifnot(abs(cv_get("cf_ST_fine", k[1], "coverage_at_truth") - d1_get("cf_ST_fine", k[1], "coverage")) < 1e-12)
  def(paste0("curveMaxSt", k[2]), pp(cv_get("cf_ST_fine", k[1], "max_coverage"), 1), CS, paste("cf_ST_fine", k[1], "max_coverage"))
  def(paste0("curveArgSt", k[2]), spp(cv_get("cf_ST_fine", k[1], "argmax_mid_minus_truth"), 1), CS,
      paste("cf_ST_fine", k[1], "argmax_mid_minus_truth"))
  def(paste0("normalSt", k[2]), pp(cv_get("cf_ST_fine", k[1], "normal_coverage_zero_bias"), 1), CS,
      paste("cf_ST_fine", k[1], "normal_coverage_zero_bias"))
  def(paste0("meanLenSt", k[2]), f(cv_get("cf_ST_fine", k[1], "mean_length"), 3), CS, paste("cf_ST_fine", k[1], "mean_length"))
}
for (key in c("tmle_cf", "aipw_cf")) {
  method <- if (key == "tmle_cf") "Tmle" else "Aipw"
  def(paste0("peakCount", method), cv_get("cf_ST_fine", key, "max_count"),
      CS, paste("cf_ST_fine", key, "max_count"))
  def(paste0("peakUpper", method), pp(cv_get("cf_ST_fine", key, "simultaneous_upper"), 1),
      CS, paste("cf_ST_fine", key, "simultaneous_upper"))
}
best <- CV[CV$cell_id == "cf_ST_fine" & CV$key %in% c("tmle_cf", "aipw_cf"), ]
stopifnot(nrow(best) == 2L)
def("peakGainMax", pp(max(best$max_coverage - best$coverage_at_truth), 1), CS,
    "cf_ST_fine larger of tmle_cf and aipw_cf max_coverage minus coverage_at_truth")
def("curveMaxGtTmleOof", pp(cv_get("cf_GT05_fine", "tmle_cf", "max_coverage"), 1), CS, "cf_GT05_fine tmle_cf max_coverage")
def("curveMaxGtAipwOof", pp(cv_get("cf_GT05_fine", "aipw_cf", "max_coverage"), 1), CS, "cf_GT05_fine aipw_cf max_coverage")
# Corollary 1 with M = 20 when a longer interval has probability eps: (1 + 20 eps) / 21, with eps the
# exact one-sided 95% upper confidence limit for zero events in nCf datasets
stopifnot(cv_get("cf_ST_fine", "tmle_cf", "share_longer_than_0p05") == 0, cv_get("cf_ST_fine", "aipw_cf", "share_longer_than_0p05") == 0)
fit_a <- recC[recC$cell_id == "cf_ST_fine", ]
stopifnot(nrow(fit_a) == ncf, all(2 * 1.96 * pmax(fit_a$se_aipw_cf, fit_a$se_tmle_cf) < 0.05))
eps_len <- 1 - 0.05^(1 / ncf)
def("epsLenUpper", pp(eps_len, 2), CS, "one-sided 95% upper limit for either length >= 0.05, 100 * (1 - 0.05^(1/n)), %")
def("avgCovRobust", pp((1 + 20 * eps_len) / 21, 2), CS, "upper confidence bound across 21 targets, 100 * (1 + 20 * unrounded event limit) / 21, %")

# ---- Display 2: rankings (Section 5.2) -----------------------------------------------------------------
D2CELLS <- c("c01", "c02", "c05", "c10"); D2KEYS <- c("unadj", "gcomp", "ipw", "aipw", "tmle_glm", "aipw_sl", "tmle_sl")
d2 <- P[P$cell_id %in% D2CELLS & P$key %in% D2KEYS, ]; stopifnot(nrow(d2) == 28L)
def("nMinDisplayTwo", min(d2$n_est), PA, "min n_est over the 28 entries of Display 2")
st_tmle <- d2$cell_id %in% c("c01", "c02") & d2$key == "tmle_sl"
def("mcseRmseMax", bound(100 * d2$mcse_rmse[!st_tmle], 2), PA, "max mcse_rmse, Display 2 entries except TMLE-SL under sampled treatment")
def("mcseRmseStTmle", bound(100 * d2$mcse_rmse[st_tmle], 3), PA, "max mcse_rmse, TMLE-SL in c01 and c02")
tags <- c(c01 = "StAdd", c02 = "StNonlin", c05 = "GtAdd", c10 = "GtNonlin")
knm <- c(unadj = "Unadj", gcomp = "Gcomp", ipw = "Ipw", aipw = "Aipw", tmle_glm = "TmleGlm", aipw_sl = "AipwSl", tmle_sl = "TmleSl")
for (cell in D2CELLS) for (k in D2KEYS) {
  def(paste0("rmse", tags[[cell]], knm[[k]]), pp(perf_get(cell, k, "rmse")), PA, paste(cell, k, "rmse"))
  def(paste0("cov", tags[[cell]], knm[[k]]), pp(perf_get(cell, k, "coverage"), 1), PA, paste(cell, k, "coverage"))
  def(paste0("bias", tags[[cell]], knm[[k]]), spp(perf_get(cell, k, "bias")), PA, paste(cell, k, "bias"))
}
for (cell in D2CELLS) {
  d <- d2p_get(cell, "diff"); m <- d2p_get(cell, "mcse")
  def(paste0("pair", tags[[cell]]), spp(d), "display2_paired_rmse.csv", paste(cell, "gcomp - tmle_sl diff"))
  def(paste0("pair", tags[[cell]], "Abs"), pp(abs(d)), "display2_paired_rmse.csv", paste(cell, "|gcomp - tmle_sl diff|"))
  def(paste0("pair", tags[[cell]], "Mcse"), pp(m), "display2_paired_rmse.csv", paste(cell, "gcomp - tmle_sl mcse"))
}
for (z in list(c("c13", "EtaHalfAdd"), c("c14", "EtaHalfNonlin"), c("c15", "EtaHighAdd"), c("c16", "EtaHighNonlin"))) {
  r <- recM[recM$cell_id == z[1], ]; tr <- one(CELLS$truth[CELLS$cell_id == z[1]], z[1])
  pr <- paired_rmse_diff(r$est_gcomp, r$est_tmle_sl, tr)
  def(paste0("pair", z[2]), spp(pr$diff), "records_main.csv.gz", paste(z[1], "paired RMSE, gcomp - tmle_sl"))
  def(paste0("pair", z[2], "Mcse"), pp(pr$mcse), "records_main.csv.gz", paste(z[1], "paired RMSE MCSE"))
}
stopifnot(d2p_get("c05", "diff") < 0, d2p_get("c10", "diff") > 0, d2p_get("c01", "diff") < 0, d2p_get("c02", "diff") > 0)
for (id in c("c02", "c10")) {
  row <- D2p[D2p$cell_id == id & D2p$a == "tmle_glm" & D2p$b == "tmle_sl", ]
  stopifnot(nrow(row) == 1L)
  prefix <- if (id == "c02") "pairTmleSt" else "pairTmleGt"
  source_label <- paste(id, "tmle_glm minus tmle_sl")
  def(prefix, spp(row$diff, 3), "display2_paired_rmse.csv", paste(source_label, "diff"))
  def(paste0(prefix, "Mcse"), pp(row$mcse, 3), "display2_paired_rmse.csv", paste(source_label, "mcse"))
  def(paste0(prefix, "N"), big(row$n), "display2_paired_rmse.csv", paste(source_label, "n"))
}
def("limGcompGtNonlin", spp(lim_get("c10", "gcomp", "limit_bias")), "limits_vs_saved.csv", "c10 gcomp limit_bias")
def("simGcompGtNonlin", spp(lim_get("c10", "gcomp", "saved_bias")), "limits_vs_saved.csv", "c10 gcomp saved_bias")
def("limUnadjGtAdd", spp(lim_get("c05", "unadj", "limit_bias")), "limits_vs_saved.csv", "c05 unadj limit_bias")
def("limIpwStAdd", spp(lim_get("c01", "ipw", "limit_bias")), "limits_vs_saved.csv", "c01 ipw limit_bias")
def("simIpwStAdd", spp(lim_get("c01", "ipw", "saved_bias")), "limits_vs_saved.csv", "c01 ipw saved_bias")
def("limIpwStNonlin", spp(lim_get("c02", "ipw", "limit_bias")), "limits_vs_saved.csv", "c02 ipw limit_bias")
def("limGcompStNonlin", spp(lim_get("c02", "gcomp", "limit_bias")), "limits_vs_saved.csv", "c02 gcomp limit_bias")
def("limAipwStNonlin", spp(lim_get("c02", "aipw", "limit_bias"),3), "limits_vs_saved.csv", "c02 aipw limit_bias")
def("limitsMaxAbsZ", f(max(abs(LIM$z), na.rm = TRUE), 1), "limits_vs_saved.csv", "max |z| over all cells and estimators")
def("limitsNCompared", sum(is.finite(LIM$z)), "limits_vs_saved.csv", "number of limit-versus-simulation comparisons")
def("limitsNAbsZAboveTwo", sum(abs(LIM$z) > 2, na.rm = TRUE), "limits_vs_saved.csv", "comparisons with |z| > 2")
# Appendix A.4: two of the three larger differences are in cell c06 (IPW and AIPW on the same datasets)
z2 <- LIM[is.finite(LIM$z) & abs(LIM$z) > 2, ]
stopifnot(nrow(z2) == 3L, sum(z2$cell_id == "c06") == 2L, setequal(z2$key[z2$cell_id == "c06"], c("ipw", "aipw")),
          all(z2$z[z2$cell_id == "c06"] < 0))
def("limitsCsixIpwShort", pp(lim_get("c06", "ipw", "limit_bias") - lim_get("c06", "ipw", "saved_bias")), "limits_vs_saved.csv", "c06 ipw: limit_bias - saved_bias")
def("limitsCsixAipwShort", pp(lim_get("c06", "aipw", "limit_bias") - lim_get("c06", "aipw", "saved_bias")), "limits_vs_saved.csv", "c06 aipw: limit_bias - saved_bias")
lg <- c("gcomp", "ipw", "aipw", "tmle_glm")
cST <- sapply(lg, function(k) perf_get("c01", k, "coverage")); cGT <- sapply(lg, function(k) perf_get("c05", k, "coverage"))
def("covStAddLogisticMin", pp(min(cST), 1), PA, "c01: min coverage over gcomp, ipw, aipw, tmle_glm")
def("covStAddLogisticMax", pp(max(cST), 1), PA, "c01: max coverage over gcomp, ipw, aipw, tmle_glm")
def("covGtAddLogisticMin", pp(min(cGT), 1), PA, "c05: min coverage over gcomp, ipw, aipw, tmle_glm")
def("covGtAddLogisticMax", pp(max(cGT), 1), PA, "c05: max coverage over gcomp, ipw, aipw, tmle_glm")
def("rmseDesignDiffLogisticMax", pp(max(abs(sapply(lg, function(k) perf_get("c01", k, "rmse") - perf_get("c05", k, "rmse"))))), PA,
    "max |rmse(c01) - rmse(c05)| over gcomp, ipw, aipw, tmle_glm")

# ---- propensity floor (Section 5.3) -----------------------------------------------------------------------
def("touchedFivePct", f(100 * cl_get("correct", 0.05, "rows_touched"), 1), "clipping_table.csv", "floor 0.05 rows_touched")
def("nBelowFive", cl_get("correct", 0.05, "n_below_floor"), "clipping_table.csv", "floor 0.05 n_below_floor")
def("nAboveFive", cl_get("correct", 0.05, "n_above_ceiling"), "clipping_table.csv", "floor 0.05 n_above_ceiling")
def("maxShiftFive", f(cl_get("correct", 0.05, "max_abs_shift"), 3), "clipping_table.csv", "floor 0.05 max_abs_shift")
def("tvFive", f(cl_get("correct", 0.05, "tv_from_unclipped"), 4), "clipping_table.csv", "floor 0.05 tv_from_unclipped")
def("vNone", f(cl_get("correct", 0, "efficiency_bound_V"), 3), "clipping_table.csv", "no floor efficiency_bound_V")
def("vFive", f(cl_get("correct", 0.05, "efficiency_bound_V"), 3), "clipping_table.csv", "floor 0.05 efficiency_bound_V")
def("refSeNone", pp(cl_get("correct", 0, "reference_se")), "clipping_table.csv", "no floor reference_se")
def("refSeFive", pp(cl_get("correct", 0.05, "reference_se")), "clipping_table.csv", "floor 0.05 reference_se")
def("workErrMeanFive", f(cl_get("correct", 0.05, "working_ps_mean_abs_error"), 4), "clipping_table.csv", "floor 0.05 working_ps_mean_abs_error")
def("workErrMaxFive", f(cl_get("correct", 0.05, "working_ps_max_abs_error"), 3), "clipping_table.csv", "floor 0.05 working_ps_max_abs_error")
def("workPsMeanBelowFive", f(cl_get("correct", 0.05, "working_ps_mean_below_floor"), 3), "clipping_table.csv", "floor 0.05 working_ps_mean_below_floor")
def("fittedPsMeanBelowFive", f(cl_get("correct", 0.05, "fitted_ps_mean_below_floor"), 3), "clipping_table.csv", "floor 0.05 fitted_ps_mean_below_floor")
def("ratioMeanBelowFive", f(cl_get("correct", 0.05, "ratio1_mean_below_floor"), 2), "clipping_table.csv", "floor 0.05 ratio1_mean_below_floor")
def("ratioMaxFive", f(cl_get("correct", 0.05, "ratio1_max"), 0), "clipping_table.csv", "floor 0.05 ratio1_max")
def("qOneBelowFiveAdd", f(cl_get("correct", 0.05, "q1_mean_below_floor"), 3), "clipping_table.csv", "additive, floor 0.05 q1_mean_below_floor")
def("qOneAllAdd", f(cl_get("correct", 0.05, "q1_mean_all"), 3), "clipping_table.csv", "additive q1_mean_all")
def("qOneBelowFiveNonlin", f(cl_get("wrong", 0.05, "q1_mean_below_floor"), 3), "clipping_table.csv", "nonlinear, floor 0.05 q1_mean_below_floor")
def("qOneAllNonlin", f(cl_get("wrong", 0.05, "q1_mean_all"), 3), "clipping_table.csv", "nonlinear q1_mean_all")
def("armOneErrAddFive", spp(cl_get("correct", 0.05, "ipw_arm1_error")), "clipping_table.csv", "additive, floor 0.05 ipw_arm1_error")
def("armZeroErrAddFive", spp(cl_get("correct", 0.05, "ipw_arm0_error"), 3), "clipping_table.csv", "additive, floor 0.05 ipw_arm0_error")
def("armOneErrNonlinFive", spp(cl_get("wrong", 0.05, "ipw_arm1_error")), "clipping_table.csv", "nonlinear, floor 0.05 ipw_arm1_error")
def("armZeroErrNonlinFive", spp(cl_get("wrong", 0.05, "ipw_arm0_error"), 3), "clipping_table.csv", "nonlinear, floor 0.05 ipw_arm0_error")
stopifnot(abs(cl_get("correct", 0.05, "ipw_arm0_error")) < 0.1 * abs(cl_get("correct", 0.05, "ipw_arm1_error")),
          abs(cl_get("wrong", 0.05, "ipw_arm0_error")) < 0.1 * abs(cl_get("wrong", 0.05, "ipw_arm1_error")))
def("ipwLimitAddFive", pp(cl_get("correct", 0.05, "limit_bias_ipw")), "clipping_table.csv", "additive, floor 0.05 limit_bias_ipw")
def("ipwLimitAddFiveS", spp(cl_get("correct", 0.05, "limit_bias_ipw")), "clipping_table.csv", "additive, floor 0.05 limit_bias_ipw")
def("ipwSimAddFive", pp(cl_get("correct", 0.05, "saved_bias_ipw")), "clipping_table.csv", "additive, floor 0.05 saved_bias_ipw (cell c05)")
def("ipwSimAddFiveS", spp(cl_get("correct", 0.05, "saved_bias_ipw")), "clipping_table.csv", "additive, floor 0.05 saved_bias_ipw (cell c05)")
def("ipwSimAddFiveMcse", pp(cl_get("correct", 0.05, "saved_mcse_bias_ipw")), "clipping_table.csv", "additive, floor 0.05 saved_mcse_bias_ipw")
def("ipwLimitNonlinFiveS", spp(cl_get("wrong", 0.05, "limit_bias_ipw")), "clipping_table.csv", "nonlinear, floor 0.05 limit_bias_ipw")
def("ipwSimNonlinFiveS", spp(cl_get("wrong", 0.05, "saved_bias_ipw")), "clipping_table.csv", "nonlinear, floor 0.05 saved_bias_ipw (cell c10)")
def("ipwSimNonlinFiveMcse", pp(cl_get("wrong", 0.05, "saved_mcse_bias_ipw")), "clipping_table.csv", "nonlinear, floor 0.05 saved_mcse_bias_ipw")
def("ipwLimitAddNone", spp(cl_get("correct", 0, "limit_bias_ipw"), 3), "clipping_table.csv", "additive, no floor limit_bias_ipw")
def("ipwLimitNonlinNone", spp(cl_get("wrong", 0, "limit_bias_ipw"), 3), "clipping_table.csv", "nonlinear, no floor limit_bias_ipw")
def("nBelowAnalystBound", round(cl_get("correct", 0, "working_ps_rows_at_analyst_bounds") * coh_get("n")), "clipping_table.csv",
    "no floor: working_ps_rows_at_analyst_bounds x n")
# the single-row total variation distance in rows of one dataset; treated copies of the floored patients
def("tvFivePerThousand", f(1000 * cl_get("correct", 0.05, "tv_from_unclipped"), 1), "clipping_table.csv", "floor 0.05: 1000 x tv_from_unclipped")
def("tvFiveRows", f(coh_get("n") * cl_get("correct", 0.05, "tv_from_unclipped"), 1), "clipping_table.csv", "floor 0.05: n x tv_from_unclipped")
def("treatedRowsBelowFiveNone", f(cl_get("correct", 0.05, "n_below_floor") * cl_get("correct", 0.05, "fitted_ps_mean_below_floor"), 1),
    "clipping_table.csv", "floor 0.05: n_below_floor x fitted_ps_mean_below_floor (expected treated rows per dataset, no floor)")
def("treatedRowsBelowFiveFloor", f(cl_get("correct", 0.05, "n_below_floor") * 0.05, 1),
    "clipping_table.csv", "floor 0.05: n_below_floor x 0.05 (expected treated rows per dataset, with the floor)")
# the efficiency bound is a benchmark, not the standard deviation of IPW
def("refSeOne", pp(cl_get("correct", 0.01, "reference_se")), "clipping_table.csv", "floor 0.01 reference_se")
def("sdIpwFloorOne", pp(perf_get("c03", "ipw", "emp_sd")), PA, "c03 ipw emp_sd")
def("sdIpwFloorFive", pp(perf_get("c05", "ipw", "emp_sd")), PA, "c05 ipw emp_sd")
stopifnot(perf_get("c05", "ipw", "emp_sd") > perf_get("c03", "ipw", "emp_sd"),
          cl_get("correct", 0.05, "reference_se") < cl_get("correct", 0.01, "reference_se"))
# hypotheses of Proposition 2(d) in the cohort: rank of the propensity design matrix, overall and
# among the patients a floor does not move
def("psDesignCols", coh_get("propensity_design_columns"), "design/design_cohort.csv", "propensity_design_columns")
stopifnot(coh_get("propensity_design_rank") == coh_get("propensity_design_columns"),
          all(CL$unmoved_design_rank == coh_get("propensity_design_columns")))
def("ratioUnmovedMinFive", bound(cl_get("correct", 0.05, "ratio1_min_unmoved"), 3, "lower"), "clipping_table.csv", "floor 0.05 ratio1_min_unmoved")
def("ratioUnmovedMaxFive", bound(cl_get("correct", 0.05, "ratio1_max_unmoved"), 3), "clipping_table.csv", "floor 0.05 ratio1_max_unmoved")
def("nWorkAtBoundFive", cl_get("correct", 0.05, "n_working_ps_at_analyst_bounds"), "clipping_table.csv", "floor 0.05 n_working_ps_at_analyst_bounds")
def("nWorkAtBoundTen", cl_get("correct", 0.10, "n_working_ps_at_analyst_bounds"), "clipping_table.csv", "floor 0.10 n_working_ps_at_analyst_bounds")
stopifnot(cl_get("correct", 0.20, "n_working_ps_at_analyst_bounds") == 0,
          cl_get("correct", 0.05, "n_working_ps_at_analyst_bounds") > 0, cl_get("correct", 0.10, "n_working_ps_at_analyst_bounds") > 0)
def("workErrMeanOne", f(cl_get("correct", 0.01, "working_ps_mean_abs_error"), 5), "clipping_table.csv", "floor 0.01 working_ps_mean_abs_error")
def("workErrMeanTwenty", f(cl_get("correct", 0.20, "working_ps_mean_abs_error"), 3), "clipping_table.csv", "floor 0.20 working_ps_mean_abs_error")
def("workErrMaxOne", bound(cl_get("correct", 0.01, "working_ps_max_abs_error"), 5), "clipping_table.csv", "floor 0.01 working_ps_max_abs_error")
stopifnot(all(CL$working_ps_mean_abs_error[CL$floor > 0] > 0),
          cl_get("correct", 0.01, "n_working_ps_at_analyst_bounds") == cl_get("correct", 0.01, "n_below_floor"),
          abs(cl_get("correct", 0.01, "ratio1_mean_below_floor") - 1) < 1e-9)
# shape of the calculated IPW bias across floors, as described in the text: smallest in absolute value
# at floor 0.01, increasing up to floor 0.10, smaller at 0.20 (both outcome models)
for (oc in c("correct", "wrong")) {
  ab <- abs(sapply(c(0, 0.01, 0.02, 0.05, 0.10, 0.20), function(d) cl_get(oc, d, "limit_bias_ipw")))
  stopifnot(which.min(ab) == 2L, all(diff(ab[2:5]) > 0), ab[6] < ab[5])
}
stopifnot(mean(CL$rows_touched[abs(CL$floor - 0.20) < 1e-9]) > 1 / 3)
# share of the untreated arm in the error of the IPW limit, at the floors where the limit is not negligible
arm_share <- with(CL[CL$floor >= 0.05, ], abs(ipw_arm0_error) / abs(ipw_arm1_error))
def("ipwArmZeroShareMaxPct", f(100 * max(arm_share), 0), "clipping_table.csv", "approximate max |ipw_arm0_error| / |ipw_arm1_error| over floors 0.05-0.20, both outcome models")
stopifnot(max(arm_share) < 0.25)
def("ipwLimitAddTenS", spp(cl_get("correct", 0.10, "limit_bias_ipw")), "clipping_table.csv", "additive, floor 0.10 limit_bias_ipw")
def("ipwSimAddTenS", spp(cl_get("correct", 0.10, "saved_bias_ipw")), "clipping_table.csv", "additive, floor 0.10 saved_bias_ipw (cell c06)")
def("ipwLimitNonlinTen", pp(cl_get("wrong", 0.10, "limit_bias_ipw")), "clipping_table.csv", "nonlinear, floor 0.10 limit_bias_ipw")
def("ipwSimNonlinTen", pp(cl_get("wrong", 0.10, "saved_bias_ipw")), "clipping_table.csv", "nonlinear, floor 0.10 saved_bias_ipw (cell c11)")
zz <- with(CL[CL$floor > 0, ], data.frame(outcome, floor, z = (saved_bias_ipw - limit_bias_ipw) / saved_mcse_bias_ipw))
stopifnot(nrow(zz) == 10L)
ten <- zz$outcome == "correct" & abs(zz$floor - 0.10) < 1e-9
def("clipZTen", f(abs(zz$z[ten]), 1), "clipping_table.csv", "additive, floor 0.10: |simulated - limit| / MCSE")
def("clipZmaxNine", f(ceiling(10 * max(abs(zz$z[!ten]))) / 10, 1), "clipping_table.csv", "max |z| over the other nine rows, rounded up")
stopifnot(zz$z[ten] < 0)
def("covIpwNonlinFive", pp(perf_get("c10", "ipw", "coverage"), 1), PA, "c10 ipw coverage")
def("covIpwNonlinTen", pp(perf_get("c11", "ipw", "coverage"), 1), PA, "c11 ipw coverage")
def("covIpwNonlinTwenty", pp(perf_get("c12", "ipw", "coverage"), 1), PA, "c12 ipw coverage")
def("covTmleSlFloorOne", pp(perf_get("c03", "tmle_sl", "coverage"), 1), PA, "c03 tmle_sl coverage")
def("covTmleSlFloorTwo", pp(perf_get("c04", "tmle_sl", "coverage"), 1), PA, "c04 tmle_sl coverage")
def("covTmleSlFloorFive", pp(perf_get("c05", "tmle_sl", "coverage"), 1), PA, "c05 tmle_sl coverage")
def("ratioTmleSlFloorOne", f(perf_get("c03", "tmle_sl", "se_ratio"), 2), PA, "c03 tmle_sl se_ratio")
def("ratioTmleSlFloorTwo", f(perf_get("c04", "tmle_sl", "se_ratio"), 2), PA, "c04 tmle_sl se_ratio")
pk <- function(oc, fl, field) one(PKG[[field]][PKG$outcome == oc & abs(PKG$floor - fl) < 1e-9], paste(oc, fl, field))
def("pkgTruthAddTwenty", f(pk("correct", 0.20, "truth_package_convention"), 6), "design/design_package_convention.csv", "additive, floor 0.20")
def("pkgTruthNonlinTwenty", f(pk("wrong", 0.20, "truth_package_convention"), 6), "design/design_package_convention.csv", "nonlinear, floor 0.20")
def("pkgTruthNonlinFive", f(pk("wrong", 0.05, "truth_package_convention"), 6), "design/design_package_convention.csv", "nonlinear, floor 0.05")
def("pkgShiftNonlinTwenty", pp(pk("wrong", 0.20, "truth_package_convention") - pk("wrong", 0.20, "truth_study_engine")),
    "design/design_package_convention.csv", "nonlinear, floor 0.20: package minus study-engine truth")
# estimator-side truncation of flexible TMLE (bounds 0.01, 0.025, 0.10)
for (z in list(c("c01", "St"), c("c05", "Gt"))) for (k in list(c("tmle_sl_gb01", "BoundOne"), c("tmle_sl", "BoundDefault"), c("tmle_sl_gb10", "BoundTen"))) {
  def(paste0("covTmle", z[2], k[2]), pp(perf_get(z[1], k[1], "coverage"), 1), PA, paste(z[1], k[1], "coverage"))
  def(paste0("biasTmle", z[2], k[2]), spp(perf_get(z[1], k[1], "bias")), PA, paste(z[1], k[1], "bias"))
}

# ---- propensity floor: appendix (full sweep) ---------------------------------------------------------------------
CLF <- "clipping_table.csv"
def("treatedFracGtNone", f(100 * cl_get("correct", 0, "treated_fraction"), 2), CLF, "no floor treated_fraction")
def("treatedFracGtTwenty", f(100 * cl_get("correct", 0.20, "treated_fraction"), 2), CLF, "floor 0.20 treated_fraction")
def("eventRateGtNone", f(cl_get("correct", 0, "event_rate"), 4), CLF, "additive, no floor event_rate")
def("eventRateGtTwenty", f(cl_get("correct", 0.20, "event_rate"), 4), CLF, "additive, floor 0.20 event_rate")
def("vDropTwentyPct", f(100 * (1 - cl_get("correct", 0.20, "efficiency_bound_V") / cl_get("correct", 0, "efficiency_bound_V")), 0), CLF,
    "additive: 1 - V(0.20) / V(no floor)")
def("essNone", f(cl_get("correct", 0, "expected_ess_fraction"), 2), CLF, "no floor expected_ess_fraction")
def("essTwenty", f(cl_get("correct", 0.20, "expected_ess_fraction"), 2), CLF, "floor 0.20 expected_ess_fraction")
def("ratioMinNone", f(cl_get("correct", 0, "ratio1_min"), 2), CLF, "no floor ratio1_min")
def("ratioZeroMax", bound(CL$ratio0_max, 1), CLF, "largest ratio0_max over floors")
for (z in list(c(0.10, "Ten"), c(0.20, "Twenty"))) {
  fl <- as.numeric(z[1])
  def(paste0("workPsMeanBelow", z[2]), f(cl_get("correct", fl, "working_ps_mean_below_floor"), 3), CLF, paste("floor", fl, "working_ps_mean_below_floor"))
  def(paste0("ratioMeanBelow", z[2]), f(cl_get("correct", fl, "ratio1_mean_below_floor"), 2), CLF, paste("floor", fl, "ratio1_mean_below_floor"))
  def(paste0("qOneBelow", z[2], "Add"), f(cl_get("correct", fl, "q1_mean_below_floor"), 3), CLF, paste("additive, floor", fl, "q1_mean_below_floor"))
}
def("ratioMaxTen", f(cl_get("correct", 0.10, "ratio1_max"), 0), CLF, "floor 0.10 ratio1_max")
def("ratioMaxTwenty", f(cl_get("correct", 0.20, "ratio1_max"), 2), CLF, "floor 0.20 ratio1_max")
stopifnot(cl_get("correct", 0.20, "working_ps_rows_at_analyst_bounds") == 0,                # statements made in Appendix E
          cl_get("correct", 0.20, "limit_bias_ipw") < cl_get("correct", 0.10, "limit_bias_ipw"),
          cl_get("correct", 0.01, "ratio1_mean_below_floor") == 1,
          cl_get("correct", 0, "q1_mean_all") < cl_get("correct", 0.01, "q1_mean_below_floor"))
def("ipwLimitAddTwentyS", spp(cl_get("correct", 0.20, "limit_bias_ipw")), CLF, "additive, floor 0.20 limit_bias_ipw")
for (z in list(c(0.05, "Five"), c(0.10, "Ten"), c(0.20, "Twenty")))
  def(paste0("aipwLimitNonlin", z[2], "S"), spp(cl_get("wrong", as.numeric(z[1]), "limit_bias_aipw")), CLF, paste("nonlinear, floor", z[1], "limit_bias_aipw"))
def("covAipwNonlinTen", pp(perf_get("c11", "aipw", "coverage"), 1), PA, "c11 aipw coverage")
def("covAipwNonlinTwenty", pp(perf_get("c12", "aipw", "coverage"), 1), PA, "c12 aipw coverage")
def("covAipwSlFloorOne", pp(perf_get("c03", "aipw_sl", "coverage"), 1), PA, "c03 aipw_sl coverage")
def("covAipwSlFloorTwo", pp(perf_get("c04", "aipw_sl", "coverage"), 1), PA, "c04 aipw_sl coverage")
sweep_add <- sprintf("c%02d", 3:7); sweep_non <- sprintf("c%02d", 8:12)
stopifnot(all(CELLS$mech[CELLS$cell_id %in% c(sweep_add, sweep_non)] == "GT"),
          all(CELLS$outcome[CELLS$cell_id %in% sweep_add] == "correct"), all(CELLS$outcome[CELLS$cell_id %in% sweep_non] == "wrong"))
sw <- P[P$cell_id %in% c(sweep_add, sweep_non) & P$key %in% c("unadj", "gcomp", "ipw", "aipw", "tmle_glm", "aipw_sl", "tmle_sl"), ]
def("mcseCovSweepMax", bound(100 * sw$mcse_cov[sw$coverage > 0.85], 1), PA, "floor sweep: largest mcse_cov among coverages above 85% (rounded up)")
la <- sw$coverage[sw$cell_id %in% sweep_add & sw$key %in% c("gcomp", "ipw", "aipw", "tmle_glm")]
def("covSweepAddLogisticMin", pp(min(la), 1), PA, "c03-c07, logistic-nuisance estimators: smallest coverage")
def("covSweepAddLogisticMax", pp(max(la), 1), PA, "c03-c07, logistic-nuisance estimators: largest coverage")
fl5 <- sw$coverage[sw$cell_id %in% c("c05", "c06", "c07") & sw$key %in% c("aipw_sl", "tmle_sl")]
stopifnot(max(abs(fl5 - 0.95)) < 0.02)                                                     # "within two points of 95%"
gn <- sw$coverage[sw$cell_id %in% sweep_non & sw$key == "gcomp"]
def("covGcompNonlinMin", pp(min(gn), 1), PA, "c08-c12 gcomp: smallest coverage")
def("covGcompNonlinMax", pp(max(gn), 1), PA, "c08-c12 gcomp: largest coverage")
tn <- sw$coverage[sw$cell_id %in% sweep_non & sw$key == "tmle_glm"]
def("covTmleGlmNonlinMin", pp(min(tn), 1), PA, "c08-c12 tmle_glm: smallest coverage")
def("covTmleGlmNonlinMax", pp(max(tn), 1), PA, "c08-c12 tmle_glm: largest coverage")
gbk <- c("tmle_sl_gb01", "tmle_sl", "tmle_sl_gb10")
gb <- P[P$cell_id %in% c(sweep_add, sweep_non) & P$key %in% gbk, ]
# Each count is out of 1,000. Subtract the integer counts before scaling.
stopifnot(all(gb$n_cov == 1000L), all(table(gb$cell_id, gb$key) == 1L))
gb_hits <- gb$n_cov - gb$miss_below - gb$miss_above
gbr <- tapply(gb_hits, gb$cell_id, function(v) diff(range(v))) / 1000
study_hits <- setNames(gb_hits[gb$key == "tmle_sl"], gb$cell_id[gb$key == "tmle_sl"])
from_study <- abs(gb_hits - study_hits[gb$cell_id]) / 1000
def("gboundGtFromStudy", pp(max(from_study), 1), PA, "c03-c12: largest absolute change from the study bound of 0.025")
def("gboundGtMaxChange", pp(max(gbr), 1), PA, "c03-c12: largest range of coverage over the three TMLE bounds")
stopifnot(identical(sort(names(gbr)[gbr > 0.02]), c("c05", "c06", "c10")))                   # the cells named in Appendix E
g10 <- vapply(c("c05", "c06", "c10"), function(cc) perf_get(cc, "tmle_sl_gb10", "se_ratio"), 0)
def("ratioGtBoundTenMin", bound(g10, 2, "lower"), PA, "c05, c06, c10 tmle_sl_gb10: smallest se_ratio")
def("ratioGtBoundTenMax", bound(g10, 2), PA, "c05, c06, c10 tmle_sl_gb10: largest se_ratio")
for (k in list(c("tmle_sl_gb01", "BoundOne"), c("tmle_sl", "BoundDefault"), c("tmle_sl_gb10", "BoundTen")))
  def(paste0("sdTmleSt", k[2]), pp(perf_get("c01", k[1], "emp_sd")), PA, paste("c01", k[1], "emp_sd"))
rs <- vapply(gbk, function(k) perf_get("c01", k, "rms_se"), 0)
def("rmsSeTmleStBoundMin", bound(100 * rs, 3, "lower"), PA, "c01, three TMLE bounds: smallest rms_se")
def("rmsSeTmleStBoundMax", bound(100 * rs, 3), PA, "c01, three TMLE bounds: largest rms_se")
def("pkgShiftAddMax", f(ceiling(1000 * 100 * max(abs(PKG$truth_package_convention - PKG$truth_study_engine)[PKG$outcome == "correct"])) / 1000, 3),
    "design/design_package_convention.csv", "additive: largest |package - study-engine truth| over floors, pp (rounded up)")

# ---- supplementary check of the IPW limit (Appendix E) -------------------------------------------------------------
IC <- rd(opt$out, "ipw_check_comparison.csv"); ICF <- "ipw_check_comparison.csv"
stopifnot(nrow(IC) == 10L, length(unique(IC$large_m_rows)) == 1L, length(unique(IC$large_m_datasets)) == 1L)
ic <- function(oc, fl, field) one(IC[[field]][IC$outcome == oc & abs(IC$floor - fl) < 1e-9], paste(oc, fl, field))
def("ipwAttempted", big(sum(IC$new_attempted)), ICF, "sum new_attempted")
def("ipwReturned", big(sum(IC$new_n)), ICF, "sum new_n")
def("ipwMissing", sum(IC$new_attempted - IC$new_n), ICF, "sum new_attempted minus new_n")
def("ipwCheckJ", big(max(IC$new_n)), ICF, "largest new_n (datasets with an estimate in a cell)")
def("ipwCheckJMin", big(min(IC$new_n)), ICF, "smallest new_n (datasets with an estimate in a cell)")
stopifnot(length(unique(IC$new_attempted)) == 1L, all(IC$new_n <= IC$new_attempted))
def("ipwCheckJRequested", big(IC$new_attempted[1]), ICF, "new_attempted (datasets generated per cell)")
stopifnot(length(unique(IC$r_version)) == 1L)
def("ipwCheckRVersion", as.character(IC$r_version[1]), ICF, "r_version (R that ran revision/R/05b_ipw_limit_check.R)")
def("ipwCheckNoEstMax", max(IC$new_attempted - IC$new_n), ICF, "largest new_attempted - new_n in a cell")
def("ipwCheckNoEstPctMax", f(100 * max((IC$new_attempted - IC$new_n) / IC$new_attempted), 2), ICF, "largest share of datasets without an estimate, %")
# new simulated bias minus limit, over the ten cells
icd <- IC$new_bias - IC$limit_bias
def("ipwCheckNewNBelow", sum(icd < 0), ICF, "number of cells with new_bias < limit_bias")
num_word <- function(k, cap = FALSE) {                                    # 0..10 as a word, for running text
  stopifnot(length(k) == 1L, k == round(k), k >= 0, k <= 10)
  w <- c("zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")[k + 1L]
  if (cap) paste0(toupper(substring(w, 1, 1)), substring(w, 2)) else w
}
def("ipwCheckNewNBelowWord", num_word(sum(icd < 0), cap = TRUE), ICF, "number of cells with new_bias < limit_bias, as a capitalised word")
def("ipwCheckNewDiffMin", bound(100 * icd, 3, "lower", signed = TRUE), ICF, "smallest new_bias - limit_bias, pp")
def("ipwCheckNewDiffMax", bound(100 * icd, 3, "upper", signed = TRUE), ICF, "largest new_bias - limit_bias, pp")
def("ipwCheckNewDiffMean", spp(mean(icd), 3), ICF, "mean of new_bias - limit_bias over the ten cells, pp")
def("ipwCheckNewDiffMeanSe", f(100 * sqrt(sum(IC$new_mcse^2)) / nrow(IC), 3), ICF, "standard error of that mean (cells independent), pp")
def("ipwCheckNewPooledZ", f(abs(sum(icd) / sqrt(sum(IC$new_mcse^2))), 1), ICF, "|sum(new_bias - limit_bias)| / sqrt(sum(new_mcse^2))")
def("ipwCheckNewChiSq", f(sum(IC$z_new_vs_limit^2), 1), ICF, "sum of z_new_vs_limit^2 (10 cells)")
def("ipwCheckNewChiSqP", f(stats::pchisq(sum(IC$z_new_vs_limit^2), nrow(IC), lower.tail = FALSE), 2), ICF, "upper tail probability, chi-squared 10 df")
ica <- (IC$archived_bias - IC$limit_bias) / IC$archived_mcse
def("ipwCheckArchChiSq", f(sum(ica^2), 1), ICF, "sum of ((archived_bias - limit_bias) / archived_mcse)^2 (10 cells)")
def("ipwCheckArchChiSqP", f(stats::pchisq(sum(ica^2), nrow(IC), lower.tail = FALSE), 2), ICF, "upper tail probability, chi-squared 10 df")
def("ipwCheckBigRows", sprintf("$10^{%d}$", round(log10(unique(IC$large_m_rows)))), ICF, "large_m_rows")
stopifnot(abs(log10(unique(IC$large_m_rows)) - round(log10(unique(IC$large_m_rows)))) < 1e-12)
def("ipwCheckBigReps", unique(IC$large_m_datasets), ICF, "large_m_datasets")
def("ipwCheckBigRepsWord", num_word(unique(IC$large_m_datasets)), ICF, "large_m_datasets, as a word")
def("ipwCheckBigMaxAbsDiff", bound(100 * abs(IC$large_m_bias - IC$limit_bias), 3), ICF,
    "largest |very-large-dataset bias - limit|, pp (rounded up)")
def("ipwCheckBigMaxAbsZ", f(max(abs(IC$z_large_m_vs_limit)), 1), ICF, "largest |z_large_m_vs_limit|")
def("ipwCheckNewMaxAbsZ", f(max(abs(IC$z_new_vs_limit)), 1), ICF, "largest |z_new_vs_limit|")
def("ipwCheckNewMaxAbsZUp", f(ceiling(10 * max(abs(IC$z_new_vs_limit))) / 10, 1), ICF, "largest |z_new_vs_limit|, rounded up")
def("ipwCheckNewNAbsZAboveTwo", sum(abs(IC$z_new_vs_limit) > 2), ICF, "number of cells with |z_new_vs_limit| > 2")
# Statements made in the text about this check (Section 5.3 and Appendix E); a rebuild from other inputs
# must not leave them standing if they stop being true.
ic_add10 <- IC$outcome == "correct" & abs(IC$floor - 0.10) < 1e-9
stopifnot(
  max(abs(IC$large_m_bias - IC$limit_bias)) < 1e-4,                     # very large datasets reproduce every limit (0.01 pp)
  abs(mean(icd)) + 1.96 * sqrt(sum(IC$new_mcse^2)) / nrow(IC) < 5e-4,   # average departure at n rows: a few hundredths of a pp
  max(abs(IC$z_new_vs_limit)) < 2.5,                                    # no new cell far from its limit
  which.max(abs(ica)) == which(ic_add10),                               # archived: additive floor 0.10 is the largest deviation
  stats::pchisq(sum(ica^2), nrow(IC), lower.tail = FALSE) > 0.10,       # archived deviations unremarkable together
  abs(IC$new_bias[ic_add10] - IC$limit_bias[ic_add10]) < abs(IC$archived_bias[ic_add10] - IC$limit_bias[ic_add10]),
  IC$new_bias[ic_add10] < IC$limit_bias[ic_add10], IC$new_bias[ic_add10] > IC$archived_bias[ic_add10])
def("ipwCheckNewMcseMax", f(ceiling(1000 * 100 * max(IC$new_mcse)) / 1000, 3), ICF, "largest new_mcse, pp (rounded up)")
def("ipwCheckNewAddFive", pp(ic("correct", 0.05, "new_bias")), ICF, "additive, floor 0.05 new_bias")
def("ipwCheckNewAddFiveS", spp(ic("correct", 0.05, "new_bias")), ICF, "additive, floor 0.05 new_bias")
def("ipwCheckNewAddFiveMcse", pp(ic("correct", 0.05, "new_mcse")), ICF, "additive, floor 0.05 new_mcse")
def("ipwCheckNewNonlinFiveS", spp(ic("wrong", 0.05, "new_bias")), ICF, "nonlinear, floor 0.05 new_bias")
def("ipwCheckNewNonlinFiveMcse", pp(ic("wrong", 0.05, "new_mcse")), ICF, "nonlinear, floor 0.05 new_mcse")
def("ipwCheckNewAddTenS", spp(ic("correct", 0.10, "new_bias")), ICF, "additive, floor 0.10 new_bias")
def("ipwCheckNewAddTenMcse", pp(ic("correct", 0.10, "new_mcse")), ICF, "additive, floor 0.10 new_mcse")
def("ipwCheckNewAddTenZ", f(abs(ic("correct", 0.10, "z_new_vs_limit")), 1), ICF, "additive, floor 0.10 |z_new_vs_limit|")
# The c06 study-size check shares 20 data seeds with the archived run.
stopifnot(sum(IC$matching_seeds) == 20, IC$matching_seeds[ic_add10] == 20,
          IC$unique_seed_n[ic_add10] == 4971, round(100*IC$unique_seed_bias[ic_add10],4) == .423)
# Follow-up identifiers are a contiguous sequence. Intersect with the original c06 data seeds.
follow <- rd(des, "design_ipw_check.csv")
follow <- subset(follow, check == "study_size" & outcome == "correct" & abs(floor - 0.10) < 1e-9)
stopifnot(nrow(follow) == 1L)
both <- intersect(recM$seed_data[recM$cell_id == "c06"], seq.int(follow$seed_first, length.out = follow$n_attempted))
stopifnot(length(both) == IC$matching_seeds[ic_add10], all(diff(sort(both)) == 1L),
          IC$matching_finite_archived[ic_add10] == length(both))
seed_files <- "records_main.csv.gz + design/design_ipw_check.csv"
def("ipwFirstShared", sprintf("%.0f", min(both)), seed_files, "first shared additive 0.10 seed")
def("ipwLastShared", sprintf("%.0f", max(both)), seed_files, "last shared additive 0.10 seed")
def("ipwFollowN", big(IC$new_n[ic_add10]), ICF, "additive 0.10 new_n")
def("ipwArchiveN", big(IC$archived_n[ic_add10]), ICF, "additive 0.10 archived_n")
def("ipwSharedSeeds", as.character(IC$matching_seeds[ic_add10]), ICF, "additive 0.10 matching_seeds")
def("ipwUniqueN", as.character(IC$unique_seed_n[ic_add10]), ICF, "additive 0.10 unique_seed_n")
def("ipwUniqueBias", f(100*IC$unique_seed_bias[ic_add10],4), ICF, "additive 0.10 unique_seed_bias times 100")
def("ipwUniqueLimit", f(100*IC$limit_bias[ic_add10],3), ICF, "additive 0.10 limit_bias times 100")
def("ipwCheckCovMin", pp(min(IC$new_coverage), 1), ICF, "smallest new_coverage")
def("ipwCheckCovMax", pp(max(IC$new_coverage), 1), ICF, "largest new_coverage")
def("ipwCheckCovNonlinTen", pp(ic("wrong", 0.10, "new_coverage"), 1), ICF, "nonlinear, floor 0.10 new_coverage")
def("ipwCheckCovNonlinTwenty", pp(ic("wrong", 0.20, "new_coverage"), 1), ICF, "nonlinear, floor 0.20 new_coverage")

# ---- repeated patients (Section 5.5) -------------------------------------------------------------------------
dup <- function(cell, q) one(DUP$mean[DUP$quantity == q & !is.na(DUP$cell_id) & DUP$cell_id == cell], paste(cell, q))
dupa <- function(q) one(DUP$mean[DUP$quantity == q], q)
def("dupAnyPct", f(100 * dup("c01", "dup_any"), 1), "design/design_duplicates.csv", "c01 dup_any (mean of 200 datasets)")
def("dupAnyExpected", f(100 * dupa("dup_any_expected"), 1), "design/design_duplicates.csv", "dup_any_expected")
def("dupTrainPct", f(100 * dup("c01", "seen_trt_folds"), 1), "design/design_duplicates.csv", "c01 seen_trt_folds (mean of 200 datasets)")
def("dupTrainGtPct", f(100 * dup("c05", "seen_trt_folds"), 1), "design/design_duplicates.csv", "c05 seen_trt_folds (mean of 200 datasets)")
def("dupTrainExpected", f(100 * dupa("seen_in_training_expected_4588_draws"), 1), "design/design_duplicates.csv", "seen_in_training_expected_4588_draws")
def("dupSameTrtStPct", f(100 * dup("c01", "same_trt_copy_in_training"), 1), "design/design_duplicates.csv", "c01 same_trt_copy_in_training")
def("dupSameTrtGtPct", f(100 * dup("c05", "same_trt_copy_in_training"), 1), "design/design_duplicates.csv", "c05 same_trt_copy_in_training")
def("dupNDatasets", unique(DUP$datasets[!is.na(DUP$datasets)]), "design/design_duplicates.csv", "datasets")
def("probShareTrtGt", f(coh_get("prob_copies_share_treatment_GT05"), 2), "design/design_cohort.csv", "prob_copies_share_treatment_GT05")
cs <- function(cell) as.numeric(one(CELLS$core_seconds_upper[CELLS$cell_id == cell], cell))
per_ds <- (cs("cf_ST_fine") + cs("cf_GT05_fine")) / (2 * ncf)
hours <- function(share) 2 * 2 * ncf * share * per_ds / 3600        # two new out-of-fold arms, two designs
def("coreSecPerDatasetCf", big(per_ds), "cells.csv", "mean core_seconds_upper / datasets, cf_ST_fine and cf_GT05_fine")
def("coreHoursExperiment", paste0(big(floor(hours(5 / 6) / 100) * 100), "--", big(ceiling(hours(1) / 100) * 100)), "cells.csv",
    "2 arms x 2 designs x 500 datasets x (5/6 to 1) x core-seconds per dataset of the archived out-of-fold cells")

# ---- provenance (Appendix) --------------------------------------------------------------------------------------
def("nChunksMain", sum(PROV$experiment != "crossfit"), "archive_provenance.csv", "chunk files, main and resolution grids")
def("nChunksCf", sum(PROV$experiment == "crossfit"), "archive_provenance.csv", "chunk files, out-of-fold diagnostic")
def("nChunksAll", nrow(PROV), "archive_provenance.csv", "all chunk files")
stopifnot(length(unique(PROV$R_version)) == 1L, length(unique(PROV$pkg_versions)) == 1L, !any(PROV$plasmode_pkg_loaded))
def("archiveR", sub("^R version ([0-9.]+).*$", "\\1", unique(PROV$R_version)), "archive_provenance.csv", "R_version (identical in all chunks)")
def("archiveOS", unique(PROV$os)[1], "archive_provenance.csv", "os")
stopifnot(length(unique(PROV$os)) == 1L)
pv <- strsplit(unique(PROV$pkg_versions), " ")[[1]]; pv <- setNames(sub("^.*=", "", pv), sub("=.*$", "", pv))
for (p in c("tmle", "SuperLearner", "glmnet", "earth", "ranger", "dbarts", "MatchIt"))
  def(paste0("ver", gsub("[^A-Za-z]", "", p)), pv[[p]], "archive_provenance.csv", paste("pkg_versions:", p))
def("nFailRows", nrow(FAIL), "failures.csv", "cell-by-estimator rows with at least one missing estimate")
FE <- rd(opt$out, "failures_by_experiment.csv")
fe <- function(e, field) one(FE[[field]][FE$experiment == e], paste(e, field))
def("nFailDatasetsMain", fe("main", "datasets_with_missing_logistic_estimates"), "failures_by_experiment.csv", "main: datasets without the logistic-nuisance estimates")
def("nFailDatasetsCf", fe("crossfit", "datasets_with_missing_logistic_estimates"), "failures_by_experiment.csv", "crossfit: datasets without the logistic-nuisance estimates")
def("nDatasetsMain", big(fe("main", "datasets_attempted")), "failures_by_experiment.csv", "main: datasets attempted")
def("nDatasetsCf", big(fe("crossfit", "datasets_attempted")), "failures_by_experiment.csv", "crossfit: datasets attempted")
# engine code: repository against the copies uploaded with the archived runs (script 01b)
ENG <- rd(opt$`in`, "engine_tree_comparison.csv")
stopifnot(all(ENG$in_repository), length(unique(ENG$n_archive_trees)) == 1L, unique(ENG$n_archive_trees) == 2L)
has <- function(x, lab) vapply(strsplit(x, "+", fixed = TRUE), function(v) lab %in% v, logical(1))
in_cf <- has(ENG$archives_present, "crossfit"); same_cf <- has(ENG$archives_identical, "crossfit")
in_mn <- has(ENG$archives_present, "main");     same_mn <- has(ENG$archives_identical, "main")
stopifnot(all(in_cf), all(same_cf),                                                    # out-of-fold archive: every object identical
          identical(sort(ENG$object[in_mn & !same_mn]), c("cells", "res", "run_cell")),  # main archive: these differ (out-of-fold branch) ...
          all(grepl("cf|CF|strat_folds|^ESTS$", ENG$object[!in_mn])),                    # ... and the out-of-fold objects are absent
          same_mn[ENG$object == "seed0"], same_mn[ENG$object == "regular_plasmode"],
          same_mn[ENG$object == "sample_treatment_plasmode"], same_mn[ENG$object == "build_generator"])
def("nEngineObjects", nrow(ENG), "engine_tree_comparison.csv", "top-level objects in the engine files and the worker script")
def("nEngineFunctions", sum(ENG$is_function), "engine_tree_comparison.csv", "functions among them")
def("nEngineAbsentMain", sum(!in_mn), "engine_tree_comparison.csv", "objects absent from the main-run engine copy")
def("nEngineDifferMain", c("one", "two", "three", "four", "five")[sum(in_mn & !same_mn)], "engine_tree_comparison.csv",
    "objects present in the main-run engine copy that differ from the repository")
def("maxFailPerCell", max(FAIL$n_attempt - FAIL$n_est), "failures.csv", "largest number of missing estimates in a row")
reg <- VER[VER$check == "regenerated_from_seed", ]
stopifnot(all(reg$n_one_missing == 0), max(reg$max_abs_diff) < 1e-8)
def("regenNCells", length(unique(reg$cell_id)), "design/verification_regeneration.csv", "cells regenerated from seeds")
def("regenNDatasets", unique(reg$n_compared), "design/verification_regeneration.csv", "datasets per cell")
def("regenMaxDiffEst", scientific(max(reg$max_abs_diff[reg$quantity %in% c("est", "se")])),
    "design/verification_regeneration.csv", "max abs difference, estimates and standard errors")
vs <- rd(opt$out, "verification_summaries.csv")
stopifnot(all(vs$pass), all(vs$rows_matched == vs$rows_canonical))
def("nSummaryRowsVerified", sum(tapply(vs$rows_matched, vs$summary, max)), "verification_summaries.csv",
    "canonical summary rows reproduced (sum over summary files)")
def("summaryMaxAbsDiff", scientific(max(vs$max_abs_diff)), "verification_summaries.csv", "max abs difference over metrics")

# ---- results quoted in Appendix D, E, F, G and in the discussion ---------------------------------------------------
sb <- P[P$key == "subclass", ]
stopifnot(nrow(sb) == 24L, sb$cell_id[which.max(abs(sb$bias))] == "c02")
def("subclassBiasMaxOther", f(ceiling(1e4 * max(abs(sb$bias[sb$cell_id != "c02"]))) / 100, 2), PA, "subclass: largest |bias| over cells other than c02, pp (rounded up)")
def("subclassBiasStNonlin", spp(sb$bias[sb$cell_id == "c02"]), PA, "c02 subclass bias")
ub <- P[P$key == "unadj", ]
stopifnot(nrow(ub) == 24L, all(ub$bias < 0))
for (oc in c("correct", "wrong")) {
  b <- ub$bias[ub$outcome == oc]; tag <- c(correct = "Add", wrong = "Nonlin")[[oc]]
  def(paste0("unadjBias", tag, "Small"), pp(max(b), 1), PA, paste("unadj: bias closest to zero over cells with outcome", oc))
  def(paste0("unadjBias", tag, "Large"), pp(min(b), 1), PA, paste("unadj: bias farthest from zero over cells with outcome", oc))
}
def("ratioStAddAipw", f(perf_get("c01", "aipw", "se_ratio"), 2), PA, "c01 aipw se_ratio")
lmc <- LIM$saved_mcse[is.finite(LIM$z)]
def("limitsMcseMin", bound(100 * lmc, 3, "lower"), "limits_vs_saved.csv", "smallest saved_mcse among the compared rows")
def("limitsMcseMax", bound(100 * lmc, 3), "limits_vs_saved.csv", "largest saved_mcse among the compared rows")
clip_mcse_pp <- 100 * CL$saved_mcse_bias_ipw[is.finite(CL$saved_mcse_bias_ipw)]
def("clipMcseMin", bound(clip_mcse_pp, 3, "lower"), "clipping_table.csv", "smallest saved_mcse_bias_ipw")
def("clipMcseMax", bound(clip_mcse_pp, 3), "clipping_table.csv", "largest saved_mcse_bias_ipw")
def("maxFailPerCellPct", bound(100 * (FAIL$n_attempt - FAIL$n_est) / FAIL$n_attempt, 1), "failures.csv", "largest share of missing estimates in a row, %")
def("nOofOnlyTmle", d1p_get("cf_ST_fine", "TMLE", "covered_out_of_fold_only"), "display1_paired.csv", "cf_ST_fine TMLE covered_out_of_fold_only")
def("nInsOnlyTmle", d1p_get("cf_ST_fine", "TMLE", "covered_in_sample_only"), "display1_paired.csv", "cf_ST_fine TMLE covered_in_sample_only")
ctl <- D1$se_ratio[D1$cell_id %in% c("cf_GT05_fine", "cf_ST_k006")]
stopifnot(length(ctl) == 10L)
def("ratioControlMin", f(min(ctl), 2), DP, "smallest se_ratio over the arms of cf_GT05_fine and cf_ST_k006")
def("ratioControlMax", f(max(ctl), 2), DP, "largest se_ratio over the arms of cf_GT05_fine and cf_ST_k006")
ntr <- coh_get("n") * 4 / 5
stopifnot(ntr == round(ntr), ntr == 4588)                                # matches the column name in design_duplicates.csv
def("nTrainRows", big(ntr), "design/design_cohort.csv", "n * 4 / 5 (training rows with five folds)")
def("nTrainRowsPlain", formatC(ntr, format = "d"), "design/design_cohort.csv", "n * 4 / 5, without separator")
gfx <- c(perf_get("c05", "aipw_sl", "coverage"), perf_get("c05", "tmle_sl", "coverage"),
         perf_get("c10", "aipw_sl", "coverage"), perf_get("c10", "tmle_sl", "coverage"))
def("covGtFlexMin", pp(min(gfx), 0), PA, "smallest coverage of aipw_sl and tmle_sl in c05 and c10")
def("covGtFlexMax", pp(max(gfx), 0), PA, "largest coverage of aipw_sl and tmle_sl in c05 and c10")
# Section 3.3 says that Section 5.3 gives generated-treatment cells with coverage below 90%
stopifnot(perf_get("c11", "ipw", "coverage") < 0.90)

source(file.path(revision_dir(),"R","10b_group_numbers.R"))
stopifnot(!anyDuplicated(names(vals)),all(grepl("^[A-Za-z]+$",names(vals))))
write_macros(vals, file.path(opt$out, "numbers.tex"),
             header = "Generated by revision/R/10_numbers.R. Do not edit: rebuild with revision/build_all.R.")
write_csv_plain(do.call(rbind, src), file.path(opt$out, "numbers.csv"))
cat(sprintf("wrote %d macros to %s\n", length(vals), file.path(opt$out, "numbers.tex")))
