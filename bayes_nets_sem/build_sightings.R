# ══════════════════════════════════════════════════════════════════════
# build_sightings.R
#
# Builds the daily "seen" table used for
#   (1) the dyad denominators of the grooming networks ("days on which
#       both individuals were seen in the ad libitum data"): used by
#       bison_groom_net_script.R, script 7 (mother grooming
#       eigen-centrality) and script 8 (juvenile grooming)
#   (2) the visibility indices in script 13
#
# We calcualte the "seen" tables from both scans and adlibs (affiliative and agonistic).
#Each row records the data source, and scans and ad libitum observed data are
# never combined downstream:
#   source = "scan"              scanned animal or any proximity /
#                                nearest-neighbour partner
#   source = "adlib_affiliative" any of the six ID columns of the raw
#                                affiliative file
#   source = "adlib_agonistic"   aggressor, victim, coalition members
# The two ad libitum files are the same sampling method and are combined
# as "ad libitum" downstream.
#
# Saves data_dir/sightings.rds, a list with:
#   sightings_raw   all sightings, before the presence filter
#   sightings       sightings where the individual was present in that
#                   group on that day according to the presence matrices
#   presence_long   presence matrices in long format
#   group_obs_days  days on which each group has scan records (any_scan)
#                   and/or ad libitum records (any_adlib)
#
# ══════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(stringr)
library(purrr)

data_dir <- "/Users/alba/Library/Mobile Documents/com~apple~CloudDocs/Postdoc_UNIL/Vervet_projects/Pooja_chapter_matrank/Data"
ivp_dir  <- "/Users/alba/Library/Mobile Documents/com~apple~CloudDocs/Postdoc_UNIL/Vervet_projects/IVP_data"

# ── Load ───────────────────────────────────────────────────────────────
scans           <- read.csv(file.path(ivp_dir, "scans/scans_for_bison.csv"), stringsAsFactors = FALSE)
affiliative_raw <- read.csv(file.path(ivp_dir, "adlib/affiliative.csv"),    stringsAsFactors = FALSE)
group_presence_matrices <- readRDS(file.path(data_dir, "group_presence_matrices.rds"))

newest_aggression_data <- read.csv(file.path(ivp_dir, "adlib/agonistic.csv"), stringsAsFactors = FALSE)
newest_aggression_data$date <- as.Date(newest_aggression_data$date)
colnames(newest_aggression_data)[names(newest_aggression_data) == "idindividual1"]   <- "Aggressor"
colnames(newest_aggression_data)[names(newest_aggression_data) == "idindividual2"]   <- "Victim"
colnames(newest_aggression_data)[names(newest_aggression_data) == "behaviourindiv1"] <- "AggressorBehaviour"
colnames(newest_aggression_data)[names(newest_aggression_data) == "behaviourindiv2"] <- "VictimBehaviour"

# ── Helpers ────────────────────────────────────────────────────────────
group_abbreviations <- c("Baie Dankie" = "BD", "Noha" = "NH", "Ankhase" = "AK",
                         "Kubu" = "KB", "Lemon Tree" = "LT", "Crossing" = "CR",
                         "IFamily" = "IF")

# Long group name -> code; values that are already codes are kept as they are
to_code <- function(x) {
  x   <- trimws(as.character(x))
  out <- unname(group_abbreviations[x])
  ifelse(is.na(out), x, out)
}

clean_id <- function(x) tolower(trimws(as.character(x)))

# One row per individual x group x date from a table with `date`, `group`
# and several ID columns. Cells with several IDs ("a;b", "a, b") are split.
ids_long <- function(df, id_cols, source_label) {
  df %>%
    mutate(across(all_of(id_cols), as.character)) %>%
    pivot_longer(all_of(id_cols), names_to = "role", values_to = "individual") %>%
    filter(!is.na(individual), individual != "") %>%
    separate_rows(individual, sep = "[;,]") %>%
    mutate(individual = clean_id(individual)) %>%
    filter(individual != "") %>%
    distinct(group, date, individual) %>%
    mutate(source = source_label)
}

# ── Scans ──────────────────────────────────────────────────────────────
scan_id_cols <- intersect(c("idindividual1", "ind1m", "indarmlength", "ind2m",
                            "ind5m", "ind10m", "nnadult", "nnjuvenile"),
                          names(scans))

# group_Abbreviation is NA where script 2's name mapping failed; fall back
# to converting the raw group name
scan_prep <- scans %>%
  mutate(date  = as.Date(date),
         group = if ("group_Abbreviation" %in% names(.))
                   coalesce(na_if(as.character(group_Abbreviation), ""), to_code(group))
                 else to_code(group)) %>%
  select(date, group, all_of(scan_id_cols))
scan_seen <- ids_long(scan_prep, scan_id_cols, "scan")

# ── Affiliative ad lib ─────────────────────────────────────────────────
aff_id_cols <- intersect(paste0("idindividual", 1:6), names(affiliative_raw))
aff_prep <- affiliative_raw %>%
  mutate(date = as.Date(date), group = to_code(group)) %>%
  select(date, group, all_of(aff_id_cols))
aff_seen <- ids_long(aff_prep, aff_id_cols, "adlib_affiliative")

# ── Agonistic ad lib ───────────────────────────────────────────────────
ago_id_cols <- intersect(c("Aggressor", "Victim", paste0("idindividual", 3:6)),
                         names(newest_aggression_data))
ago_prep <- newest_aggression_data %>%
  mutate(group = to_code(group)) %>%
  select(date, group, all_of(ago_id_cols))
ago_seen <- ids_long(ago_prep, ago_id_cols, "adlib_agonistic")

# ── Combine and apply the presence filter ──────────────────────────────
sightings_raw <- bind_rows(scan_seen, aff_seen, ago_seen) %>%
  filter(!is.na(date), !is.na(group), group != "")

presence_long <- imap_dfr(group_presence_matrices, function(pm, grp) {
  pm %>%
    mutate(Date = as.Date(Date)) %>%
    pivot_longer(-Date, names_to = "individual", values_to = "present") %>%
    filter(present == 1) %>%
    transmute(group = grp, date = Date, individual = clean_id(individual))
})

sightings <- sightings_raw %>%
  semi_join(presence_long, by = c("group", "date", "individual"))

group_obs_days <- sightings %>%
  group_by(group, date) %>%
  summarise(any_scan  = any(source == "scan"),
            any_adlib = any(source != "scan"),
            .groups = "drop")

sightings_raw %>%
  count(source, name = "n_raw") %>%
  left_join(count(sightings, source, name = "n_after_presence_filter"), by = "source") %>%
  print()

saveRDS(list(sightings_raw  = sightings_raw,
             sightings      = sightings,
             presence_long  = presence_long,
             group_obs_days = group_obs_days),
        file.path(data_dir, "sightings.rds"))

cat("Saved", file.path(data_dir, "sightings.rds"), "\n")
