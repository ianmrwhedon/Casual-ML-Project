# =============================================================================
# Clean an AHRF county file (2024-2025 or 2022-2023 release) (HRSA Area Health Resources File)
# Input : AHRF2025.csv  (3,235 rows x 4,352 cols, one row per county/equivalent)
# Output: ahrf_clean (tibble) + ahrf_long() helper for pulling a measure by year
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(stringr)

setwd("/Users/ianwhedon/R/295 Project")

if (!exists("path")) path <- '/Users/ianwhedon/R/295 Project/AHRF2025.csv'   # <- change to your path

# Choices ---------------------------------------------------------------------
if (!exists("states"))           states <- c("CA")  # state abbreviations to keep; NULL = all states
if (!exists("keep_territories")) keep_territories <- FALSE       # TRUE keeps PR, GU, VI
if (!exists("ct_geography"))     ct_geography <- "regions"    # "regions" = CT planning regions (data from 2023 on)
                                 # "counties" = the 8 old CT counties (data through 2022)
                                 # "both"     = keep all 17 CT rows (they overlap!)

# 1. Read ----------------------------------------------------------------------
# Geographic codes must be character, or R drops their leading zeros
# ("01001" -> 1001) and they no longer match other datasets.
# Works for any AHRF county release: geography columns carry their own year
# (cbsa_23 in 2024-2025, cbsa_20 in 2022-2023), so match them by pattern.
hdr <- names(read_csv(path, n_max = 0, show_col_types = FALSE))
code_pat <- paste0("^(fips_st_cnty|secndry_entity_file|fips_st|fips_cnty|fed_regn|",
                   "ssa_benfcry|cbsa_\\d{2}|metro_divsn_\\d{2}|combnd_stat_area_\\d{2}|",
                   "contgs_cnty_num\\d{2})$")
text_pat <- paste0("^(st_name|st_name_abbrev|cnty_name|cnty_name_st_abbrev|cens_regn_name|",
                   "cens_divsn_name|entity_file|cbsa_name_\\d{2}|cbsa_cnty_stats_\\d{2}|",
                   "metro_divsn_name_\\d{2}|combnd_stat_area_name_\\d{2})$")
chr_cols <- hdr[str_detect(hdr, code_pat) | str_detect(hdr, text_pat)]

raw <- read_csv(
  path,
  col_types = cols(.default = col_double(),
                   !!!setNames(rep(list(col_character()), length(chr_cols)), chr_cols)),
  na = c("", "NA", ".")
)
stopifnot(nrow(problems(raw)) == 0)

# 2. Drop file-admin columns ----------------------------------------------------
# blank is all NA; the rest are the same value in every row (file metadata).
# secndry_entity_file is kept: it equals the FIPS for most rows, but for 67
# (e.g. Alaska boroughs, some Virginia cities) it's a grouping code.
ahrf <- raw |>
  dplyr::select(-blank, -entity_file, -date_file, -date_cretn, -file_length) |>
  rename(fips = fips_st_cnty, fips_group = secndry_entity_file)

# 3. Flag geography types ------------------------------------------------------
territories <- c("PR", "GU", "VI")
ahrf <- ahrf |>
  mutate(
    geo_type = case_when(
      st_name_abbrev %in% territories                         ~ "territory",
      st_name_abbrev == "CT" & str_detect(cnty_name, " PR$")  ~ "ct_planning_region",
      st_name_abbrev == "CT"                                  ~ "ct_legacy_county",
      fips == "02261"                                         ~ "legacy_county",
      TRUE                                                    ~ "county"
    ),
    .after = cnty_name_st_abbrev
  )
# Notes:
# - CT: in 2022 the Census replaced CT's 8 counties with 9 planning regions.
#   AHRF keeps both sets. Old counties have data through ~2022, regions from
#   2023 on, so keeping both double-counts Connecticut.
# - 02261 Valdez-Cordova, AK was split in 2019 into Chugach (02063) and
#   Copper River (02066), which are also in the file. The old row only has
#   older-year data (~75% missing).

# 4. Apply the geography choices -----------------------------------------------
if (!keep_territories) ahrf <- filter(ahrf, geo_type != "territory")
ahrf <- switch(ct_geography,
  regions  = filter(ahrf, geo_type != "ct_legacy_county"),
  counties = filter(ahrf, geo_type != "ct_planning_region"),
  both     = ahrf)
ahrf <- filter(ahrf, geo_type != "legacy_county")   # drop old Valdez-Cordova
if (!is.null(states)) ahrf <- filter(ahrf, st_name_abbrev %in% states)

# 5. Label the coded categorical variables --------------------------------------
# Codes follow the AHRF technical documentation; check the 2024-2025 tech doc
# if you use any of these in a model.
hpsa_lab <- c(`0` = "None", `1` = "Whole county", `2` = "Part of county")

rucc_col <- grep("^rural_urban_contnm_\\d{2}$", names(ahrf), value = TRUE)[1]
ahrf <- ahrf |>
  mutate(
    across(starts_with("hpsa_"), ~ factor(hpsa_lab[as.character(.x)], levels = hpsa_lab)),
    across(matches("^cbsa_ind_\\d{2}$"),
           ~ factor(.x, levels = 0:2, labels = c("Non-CBSA", "Metropolitan", "Micropolitan"))),
    metro = .data[[rucc_col]] <= 3,                  # RUCC 1-3 = metro, 4-9 = nonmetro
    across(matches("^rural_urban_contnm_\\d{2}$"), ~ factor(.x, levels = 1:9)),
    across(matches("^urban_influnc_\\d{2}$"), ~ factor(.x, levels = 1:12)),
    across(ends_with(c("_typolgy_14", "_typolgy_15")), ~ .x == 1),   # 0/1 -> logical
    cens_regn_name  = factor(cens_regn_name),
    cens_divsn_name = factor(cens_divsn_name),
    across(matches("^cbsa_cnty_stats_\\d{2}$"), ~ factor(.x, levels = c("Central", "Outlying")))
  ) |>
  relocate(metro, .after = all_of(rucc_col))

# 6. Drop columns that are now entirely missing --------------------------------
all_na <- names(ahrf)[vapply(ahrf, \(x) all(is.na(x)), logical(1))]
if (length(all_na)) message("Dropping ", length(all_na), " all-NA columns: ",
                            paste(head(all_na, 10), collapse = ", "))
ahrf_clean <- dplyr::select(ahrf, -all_of(all_na))

# 7. Checks --------------------------------------------------------------------
stopifnot(!anyDuplicated(ahrf_clean$fips), all(nchar(ahrf_clean$fips) == 5))
message(nrow(ahrf_clean), " rows x ", ncol(ahrf_clean), " columns")
print(count(ahrf_clean, geo_type))

# 8. Helper: one measure (or several) across years, in long format ------------
# Most AHRF columns are <measure>_<yy>, e.g. popn_est_23, popn_est_24.
# ahrf_long(ahrf_clean, "popn_est")  -> fips, measure, year, value
id_cols <- c("fips", "st_name_abbrev", "cnty_name", "geo_type")
ahrf_long <- function(data, measures) {
  pat <- paste0("^(", paste(measures, collapse = "|"), ")_(\\d{2})$")
  data |>
    dplyr::select(all_of(id_cols), matches(pat)) |>
    pivot_longer(-all_of(id_cols),
                 names_to = c("measure", "year"),
                 names_pattern = "^(.*)_(\\d{2})$",
                 values_to = "value") |>
    mutate(year = 2000L + as.integer(year))
}

# Example
# ahrf_long(ahrf_clean, c("popn_est", "phys_nf_prim_care_pc_exc_rsdt"))

# Save (RDS keeps factor/logical types and the zero-padded FIPS)
if (!exists("save_clean") || save_clean) saveRDS(ahrf_clean, "ahrf2025_clean.rds")

