# =============================================================================
# STATS 295B — build the A-learning analysis dataset from AHRF
#
# Timeline
#   Covariates X : measured 2021 or earlier (AHRF 2022-2023 county release)
#   Treatment  A : any NHSC primary-care clinician FTE as of 06/01/2022
#                  (AHRF 2022-2023 release, nhsc_fte_prim_care_provdrs_22)
#   Outcome    Y : 2023, after treatment: preventable hospital stays from County
#                  Health Rankings (default) or an AHRF 2024-2025 measure
#                  sign flipped if lower is better; A-learning maximizes Y
#   Units        : counties in the 50 states + DC (minus CT) with a primary-care
#                  HPSA active on the treatment date (HRSA HPSA detail file)
#
# Files (same folder): ahrf2023.csv, AHRF2025.csv, BCD_HPSA_FCT_DET_PC.csv,
#                      analytic_supplement_202603251.csv (County Health Rankings),
#                      clean_ahrf2025.R
# Output: analysis_data.rds = list(data, X, X_raw, settings, dropped)
#   data : fips, state, county, Y, A, raw outcome, treatment intensity
#   X    : standardized, imputed covariate matrix (rows match data)
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(stringr)

# ---- Settings -----------------------------------------------------------------
cov_path     <- '/Users/ianwhedon/R/295 Project/ahrf2023.csv'            # covariates + treatment
out_path     <- '/Users/ianwhedon/R/295 Project/AHRF2025.csv'           # outcome
hpsa_path    <- '/Users/ianwhedon/R/295 Project/BCD_HPSA_FCT_DET_PC.csv'  # HRSA primary-care HPSA detail file

trt_col      <- "nhsc_fte_prim_care_provdrs_22"
trt_date     <- as.Date("2022-06-01")      # "data as of" date in the 2022-2023 guide
cov_max_year <- 2021                       # covariates must be from this year or earlier

# Outcome: from AHRF (outcome_source = "ahrf", read from out_path) or from the
# County Health Rankings supplemental release (outcome_source = "chr", chr_path)
outcome_source   <- "chr"
chr_path         <- '/Users/ianwhedon/R/295 Project/analytic_supplement_20260325[1].csv'  # CHR&R March 2026 release
outcome_col      <- "v005_rawvalue"        # CHR measure 5: preventable hospital stays, 2023
outcome_year     <- 2023                   # (AHRF option: "ed_vists_per_1k_medcr_ffs_23")
larger_is_better <- FALSE                  # fewer preventable stays is better -> Y = -outcome
outcome_label    <- "Preventable hospital stays per 100k Medicare FFS enrollees"
output_path      <- "analysis_data.rds"

max_missing   <- 0.10   # drop covariates missing in > 10% of counties
max_abs_cor   <- 0.95   # drop one of each pair of near-duplicate covariates
count_cor_pop <- 0.70   # count-like columns this correlated with population
# are converted to per-100k rates

trt_year <- as.integer(format(trt_date, "%Y"))
if (outcome_year < trt_year) stop("Outcome is measured before the treatment.")
if (outcome_year == trt_year)
  warning("Outcome year overlaps the treatment date; treat as a sensitivity analysis.")

# ---- 1. Covariate/treatment release, cleaned --------------------------------------
path <- cov_path; states <- NULL; keep_territories <- FALSE
ct_geography <- "both"; save_clean <- FALSE
source('/Users/ianwhedon/R/295 Project/ahrf_2025_clean.R')
ahrf <- ahrf_clean |>
  filter(st_name_abbrev != "CT")          # CT county lines changed in 2022

# ---- 2. Eligible counties: primary-care HPSA active on trt_date --------------
# NHSC clinicians can only serve at sites in HPSAs, so non-HPSA counties have
# ~0 chance of treatment (positivity). The HPSA detail file keeps every
# designation with its designation and withdrawal dates, so status can be
# rebuilt as of the treatment date.
# Caveat: "HPSA Score" is each HPSA's latest score, not its score on that date.
# The header has a trailing comma (an empty 66th column), which makes readr
# warn about every row; harmless, so the warning is suppressed.
hpsa <- suppressWarnings(read_csv(hpsa_path, col_types = cols(.default = "c"),
                                  col_select = c(`HPSA ID`, `Designation Type`, `HPSA Score`,
                                                 `HPSA Status`, `HPSA Designation Date`, `Withdrawn Date`,
                                                 `HPSA Component Type Description`,
                                                 fips = `State and County Federal Information Processing Standard Code`))) |>
  transmute(fips, id = `HPSA ID`,
            type  = case_when(str_detect(`Designation Type`, "Geographic") ~ "geo",
                              `Designation Type` == "HPSA Population"      ~ "pop",
                              TRUE                                         ~ "facility"),
            score = as.numeric(`HPSA Score`),
            whole_county = `HPSA Component Type Description` == "Single County",
            start = as.Date(`HPSA Designation Date`, "%m/%d/%Y"),
            end   = as.Date(`Withdrawn Date`, "%m/%d/%Y"),
            status = `HPSA Status`) |>
  # ~0.6% are marked Withdrawn with no date; their timing is unknown, so drop them
  filter(!(status == "Withdrawn" & is.na(end))) |>
  filter(start <= trt_date, is.na(end) | end > trt_date)

hpsa_cty <- hpsa |>
  group_by(fips) |>
  summarise(hpsadet_n_active     = n_distinct(id),
            hpsadet_geo          = as.integer(any(type == "geo")),
            hpsadet_pop          = as.integer(any(type == "pop")),
            hpsadet_facility     = as.integer(any(type == "facility")),
            hpsadet_whole_county = as.integer(any(whole_county)),
            hpsadet_max_score    = max(score, na.rm = TRUE),
            hpsadet_mean_score   = mean(score[!duplicated(id)], na.rm = TRUE),
            .groups = "drop")

n_before <- nrow(ahrf)
ahrf <- inner_join(ahrf, hpsa_cty, by = "fips")
message("HPSA-eligible on ", trt_date, ": ", nrow(ahrf), " of ", n_before, " counties")

# ---- 3. Medicaid expansion by trt_date (KFF state tracker) ------------------------
medicaid <- tribble(
  ~st, ~impl,
  "AK","2015-09-01","AZ","2014-01-01","AR","2014-01-01","CA","2014-01-01",
  "CO","2014-01-01","CT","2014-01-01","DE","2014-01-01","DC","2014-01-01",
  "HI","2014-01-01","ID","2020-01-01","IL","2014-01-01","IN","2015-02-01",
  "IA","2014-01-01","KY","2014-01-01","LA","2016-07-01","ME","2019-01-10",
  "MD","2014-01-01","MA","2014-01-01","MI","2014-04-01","MN","2014-01-01",
  "MO","2021-10-01","MT","2016-01-01","NE","2020-10-01","NV","2014-01-01",
  "NH","2014-08-15","NJ","2014-01-01","NM","2014-01-01","NY","2014-01-01",
  "NC","2023-12-01","ND","2014-01-01","OH","2014-01-01","OK","2021-07-01",
  "OR","2014-01-01","PA","2015-01-01","RI","2014-01-01","SD","2023-07-01",
  "UT","2020-01-01","VT","2014-01-01","VA","2019-01-01","WA","2014-01-01",
  "WV","2014-01-01") |>
  mutate(impl = as.Date(impl))
ahrf <- ahrf |>
  left_join(medicaid, by = c("st_name_abbrev" = "st")) |>
  mutate(medicaid_expanded = as.integer(!is.na(impl) & impl <= trt_date)) |>
  dplyr::select(-impl)

# ---- 4. Outcome from the later release ---------------------------------------------
if (outcome_source == "chr") {
  # County rows only (countycode "000" = state and national totals)
  out <- read_csv(chr_path, col_select = c(fipscode, countycode, all_of(outcome_col)),
                  col_types = cols(.default = "c")) |>
    filter(countycode != "000") |>
    transmute(fips = fipscode, outcome_raw = as.numeric(.data[[outcome_col]]))
} else {
  out <- read_csv(out_path, col_select = c(fips_st_cnty, all_of(outcome_col)),
                  col_types = cols(fips_st_cnty = "c", .default = "d")) |>
    rename(fips = fips_st_cnty, outcome_raw = all_of(outcome_col))
}

# ---- 5. Assemble Y, A ----------------------------------------------------------------
ids <- c("fips", "st_name_abbrev", "cnty_name")
dat <- ahrf |>
  dplyr::select(all_of(ids), trt_intensity = all_of(trt_col)) |>
  inner_join(out, by = "fips") |>
  mutate(A = as.integer(trt_intensity > 0),
         Y = if (larger_is_better) outcome_raw else -outcome_raw) |>
  filter(!is.na(Y), !is.na(A))
ahrf <- ahrf |> semi_join(dat, by = "fips") |> arrange(match(fips, dat$fips))
stopifnot(identical(ahrf$fips, dat$fips))

# ---- 6. Covariates: pre-treatment only ---------------------------------------------
yr_of <- function(nm) {
  y <- 2000L + as.integer(str_match(nm, "_(\\d{2})$")[, 2])
  ifelse(!is.na(y) & y > 2030L, y - 100L, y)      # e.g. elevtn_feet_76 -> 1976
}
never_x <- c(ids, "fips_group", "st_name", "cnty_name_st_abbrev", "fips_st",
             "fips_cnty", "geo_type", "cens_regn", "cens_divsn", "fed_regn",
             "ssa_benfcry", "cens_regn_name")
never_pat <- paste0("^(nhsc_|comn_hlth_ctr_|hpsa_|contgs_cnty_num|cbsa_\\d{2}$|",
                    "cbsa_name_|metro_divsn_|combnd_stat_area_)")
# Geography classifiers not affected by NHSC placement, kept regardless of year
fixed_pat <- "^(rural_urban_contnm_|urban_influnc_|cbsa_ind_|cbsa_cnty_stats_)\\d{2}$"
fixed_x   <- c("metro", "cens_divsn_name", "medicaid_expanded",
               grep("^hpsadet_", names(ahrf), value = TRUE))

cand <- setdiff(names(ahrf), never_x)
cand <- cand[!str_detect(cand, never_pat)]
yrs  <- yr_of(cand)
keep <- cand %in% fixed_x | str_detect(cand, fixed_pat) |
  (!is.na(yrs) & yrs <= cov_max_year)
x_cols  <- cand[keep]
dropped <- list(after_cov_max_year = cand[!keep])
Xdf <- dplyr::select(ahrf, all_of(x_cols))

# Population for rates: last pre-treatment estimate
pop_col <- c(paste0("popn_est_", cov_max_year %% 100), "cens_popn_20")
pop_col <- pop_col[pop_col %in% names(ahrf)][1]
pop <- ahrf[[pop_col]]

# 6a. Categorical -> dummies, logical -> 0/1
Xdf <- Xdf |> mutate(across(where(is.logical), as.integer))
fac_cols <- names(Xdf)[vapply(Xdf, \(x) is.factor(x) || is.character(x), logical(1))]
for (f in fac_cols) {
  v <- factor(Xdf[[f]])
  if (nlevels(v) > 1) {
    mm <- model.matrix(~ v)[, -1, drop = FALSE]
    colnames(mm) <- paste0(f, "__", make.names(levels(v)[-1]))
    mm_full <- matrix(NA_real_, nrow(Xdf), ncol(mm), dimnames = list(NULL, colnames(mm)))
    mm_full[!is.na(v), ] <- mm
    Xdf <- bind_cols(Xdf, as_tibble(mm_full))
  }
  Xdf[[f]] <- NULL
}

# 6b. Drop sparse columns
miss <- vapply(Xdf, \(x) mean(is.na(x)), numeric(1))
dropped$too_missing <- names(miss)[miss > max_missing]
Xdf <- Xdf[, miss <= max_missing]

# 6c. Count-like columns -> per 100k population (raw counts mostly measure size)
is_count <- vapply(Xdf, function(x) {
  x <- x[!is.na(x)]
  length(x) > 10 && all(x >= 0) && all(x == round(x)) && length(unique(x)) > 10
}, logical(1))
size_cor <- vapply(Xdf, \(x) suppressWarnings(cor(x, pop, method = "spearman",
                                                  use = "pairwise.complete.obs")),
                   numeric(1))
to_rate <- names(Xdf)[is_count & !is.na(size_cor) & size_cor > count_cor_pop]
Xdf <- Xdf |> mutate(across(all_of(to_rate), ~ .x / pop * 1e5))
Xdf$log_pop <- log(pop)
dropped$converted_to_per100k <- to_rate

# 6d. Median-impute what's left
Xdf <- Xdf |> mutate(across(everything(), ~ replace(.x, is.na(.x), median(.x, na.rm = TRUE))))

# 6e. Drop (near-)constant columns
top_share <- vapply(Xdf, \(x) max(tabulate(match(x, unique(x)))) / length(x), numeric(1))
dropped$near_constant <- names(Xdf)[top_share > 0.95]
Xdf <- Xdf[, top_share <= 0.95]

# 6f. Drop near-duplicates: greedily remove the column with most |r| > cutoff
X <- as.matrix(Xdf)
C <- abs(cor(X)) > max_abs_cor; diag(C) <- FALSE   # computed once
alive <- rep(TRUE, ncol(X))
repeat {
  hits <- colSums(C[alive, alive, drop = FALSE])
  if (max(hits) == 0) break
  alive[which(alive)[which.max(hits)]] <- FALSE
}
dropped$collinear <- colnames(X)[!alive]
X_raw <- X[, alive, drop = FALSE]
X <- scale(X_raw)

# ---- 7. Report and save -------------------------------------------------------------
message("\nCounties: ", nrow(dat), " | covariates p = ", ncol(X),
        " | treated: ", sum(dat$A), " (", round(100 * mean(dat$A)), "%)")
message("Treatment: ", trt_col, " > 0   Outcome: ", outcome_col,
        if (!larger_is_better) " (negated)" else "")
message("Mean raw outcome, untreated vs treated: ",
        paste(round(tapply(dat$outcome_raw, dat$A, mean), 1), collapse = " vs "))

settings <- list(cov_path = cov_path, out_path = out_path, hpsa_path = hpsa_path,
                 outcome_source = outcome_source, chr_path = chr_path,
                 trt_col = trt_col, trt_date = trt_date, cov_max_year = cov_max_year,
                 outcome_col = outcome_col, outcome_label = outcome_label,
                 larger_is_better = larger_is_better,
                 pop_col = pop_col)
saveRDS(list(data = dat, X = X, X_raw = X_raw, settings = settings, dropped = dropped),
        output_path)

# ---- Outcome menu ------------------------------------------------------------------
# CHR&R March 2026 supplement (outcome_source = "chr"), all 2023 Medicare data:
# v005_rawvalue   preventable hospital stays per 100k Medicare FFS (default)
# v050_rawvalue   mammography screening % (larger = better)
# v155_rawvalue   flu vaccination % (larger = better)
# AHRF 2024-2025 (outcome_source = "ahrf"):
# ed_vists_per_1k_medcr_ffs_23    ED visits per 1k Medicare FFS (lower = better)
#                                 default: fully after the June 2022 treatment date
# medcr_ffs_hosp_readm_rate_23    30-day readmission % (lower = better)
# medcr_ffs_prev_hosp_rate_22     preventable hospital stays per 100k Medicare FFS
#                                 (best measure of primary-care access, but calendar
#                                 2022 overlaps the June 2022 treatment date; use as
#                                 a sensitivity analysis, set outcome_year <- 2022)

