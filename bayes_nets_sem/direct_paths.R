# ══════════════════════════════════════════════════════════════════════
# Add total effect (c = c' + indirect) to all four mediation result sets,
# computed from already-saved pooled posteriors — no model refitting.
#
# Works for both:
#   - "flat" pooled-posterior objects: list(mediator_name = tibble(a,b,c_prime,indirect))
#     -> sem_pooled_posteriors_bayesian_joint.rds (maternal rank, script 5)
#   - "nested" pooled-posterior objects: list(predictor_name = list(mediator_name = tibble(...)))
#     -> investment / presence_parity / mother_eigen_network (scripts 6, 7, 8)
#
# For each mediator (and predictor, where applicable) it:
#   1. computes tot_k = c_prime_k + indirect_k for every pooled draw k
#      (draw-paired, so the identity c = c' + a*b holds by construction)
#   2. summarizes it the same way every other path was summarized
#   3. pulls the correct n from the matching row in the already-saved
#      summary CSV (nrow() of the pooled posterior is NOT n — it's
#      num_draws x mcmc_samples_per_draw)
#   4. writes out an updated CSV per analysis with the total-effect rows
#      appended, alongside a combined table across all four analyses
# ══════════════════════════════════════════════════════════════════════

library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(stringr)

data_dir <- "/Users/alba/Library/Mobile Documents/com~apple~CloudDocs/Postdoc_UNIL/Vervet_projects/Pooja_chapter_matrank/Data"

# ── Summarizer (same as used throughout scripts 5-8) ────────────────────
summarize_network_draws <- function(estimates) {
  tibble(
    estimate_mean   = mean(estimates),
    estimate_median = median(estimates),
    network_q025    = quantile(estimates, 0.025, names = FALSE),
    network_q975    = quantile(estimates, 0.975, names = FALSE),
    prop_positive   = mean(estimates > 0),
    prop_negative   = mean(estimates < 0)
  )
}

# ── Detect whether a pooled-posterior object is "flat" or "nested" ──────
# Flat:   top-level elements are data.frames (one per mediator)
# Nested: top-level elements are lists (one per predictor), each
#         containing data.frames (one per mediator)
is_flat_pooled <- function(pooled_list) {
  all(map_lgl(pooled_list, is.data.frame))
}

# ── Core: compute the total-effect summary row for ONE mediator's
#    pooled posterior tibble ──────────────────────────────────────────
total_effect_row <- function(post, mediator_name, predictor_name = NA) {
  stopifnot(all(c("c_prime", "indirect") %in% names(post)))
  tot <- post$c_prime + post$indirect
  summarize_network_draws(tot) %>%
    mutate(
      mediator  = mediator_name,
      predictor = predictor_name,
      path      = "c (total effect, c' + indirect)",
      .before   = 1
    )
}

# ── Wrapper: process a flat or nested pooled-posterior object into one
#    tidy table of total-effect rows (n NOT filled in yet) ─────────────
compute_total_effects <- function(pooled_list) {
  if (is_flat_pooled(pooled_list)) {
    imap_dfr(pooled_list, function(post, mediator_name) {
      total_effect_row(post, mediator_name, predictor_name = NA)
    })
  } else {
    imap_dfr(pooled_list, function(predictor_post_list, predictor_name) {
      imap_dfr(predictor_post_list, function(post, mediator_name) {
        total_effect_row(post, mediator_name, predictor_name = predictor_name)
      })
    })
  }
}

# ── Pull the correct n from an already-saved summary CSV, matching on
#    mediator (and predictor, if that CSV has a predictor column) ──────
attach_n <- function(total_effects_tbl, summary_csv_path) {
  summ <- read.csv(summary_csv_path, stringsAsFactors = FALSE)
  
  if ("predictor" %in% names(summ)) {
    n_lookup <- summ %>% distinct(predictor, mediator, n)
    total_effects_tbl %>%
      left_join(n_lookup, by = c("predictor", "mediator"))
  } else {
    n_lookup <- summ %>% distinct(mediator, n)
    total_effects_tbl %>%
      select(-predictor) %>%
      left_join(n_lookup, by = "mediator")
  }
}

# ── Reorder columns to match the existing summary CSVs ─────────────────
tidy_cols <- function(df) {
  keep <- intersect(
    c("predictor", "mediator", "n", "num_draws", "estimate_mean",
      "estimate_median", "network_q025", "network_q975",
      "prop_positive", "prop_negative", "path"),
    names(df)
  )
  df %>% select(all_of(keep))
}

cat(strrep("=", 70), "\n")
cat("Loading pooled posteriors and computing total effects...\n")
cat(strrep("=", 70), "\n\n")

# ══════════════════════════════════════════════════════════════════════
# 1. Maternal rank (script 5) — flat structure
# ══════════════════════════════════════════════════════════════════════
pooled_rank <- readRDS(file.path(data_dir, "sem_pooled_posteriors_bayesian_joint.rds"))
cat("Maternal rank pooled posteriors — mediators found:\n")
print(names(pooled_rank))

total_rank <- compute_total_effects(pooled_rank) %>%
  attach_n(file.path(data_dir, "rank_mediation_results_bayesian_joint.csv")) %>%
  tidy_cols()

cat("\nTotal effect rows (maternal rank):\n")
print(as.data.frame(total_rank), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════
# 2. Maternal investment (script 6) — nested (grooming / proximity)
# ══════════════════════════════════════════════════════════════════════
pooled_investment <- readRDS(file.path(data_dir, "investment_pooled_posteriors_bayesian.rds"))
cat("\n\nInvestment pooled posteriors — top-level names found:\n")
print(names(pooled_investment))
cat("(Confirm these match the 'predictor' values in investment_mediation_bayesian.csv:\n")
print(unique(read.csv(file.path(data_dir, "investment_mediation_bayesian.csv"))$predictor))
cat("If the names printed above don't match, edit the `investment_name_map` below.)\n")

# ── EDIT IF NEEDED: map pooled-posterior top-level list names to the
#    exact predictor strings used in investment_mediation_bayesian.csv ──
investment_name_map <- c(
  "groom" = "Maternal grooming investment",
  "prox"  = "Maternal proximity investment"
)
# Only remap if the raw names don't already match the CSV's predictor column
if (!all(names(pooled_investment) %in%
         unique(read.csv(file.path(data_dir, "investment_mediation_bayesian.csv"))$predictor))) {
  names(pooled_investment) <- recode(names(pooled_investment), !!!investment_name_map)
}

total_investment <- compute_total_effects(pooled_investment) %>%
  attach_n(file.path(data_dir, "investment_mediation_bayesian.csv")) %>%
  tidy_cols()

cat("\nTotal effect rows (maternal investment):\n")
print(as.data.frame(total_investment), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════
# 3. Maternal presence & parity (script 8) — nested (presence / parity)
# ══════════════════════════════════════════════════════════════════════
pooled_presence_parity <- readRDS(file.path(data_dir, "presence_parity_pooled_posteriors_bayesian.rds"))
cat("\n\nPresence/parity pooled posteriors — top-level names found:\n")
print(names(pooled_presence_parity))
cat("Confirm these match the 'predictor' values in presence_parity_mediation_bayesian.csv:\n")
print(unique(read.csv(file.path(data_dir, "presence_parity_mediation_bayesian.csv"))$predictor))

# ── EDIT IF NEEDED ───────────────────────────────────────────────────
presence_parity_name_map <- c(
  "presence" = "Maternal presence (proportion of juvenile period)",
  "parity"   = "Maternal parity (n earlier offspring)"
)
if (!all(names(pooled_presence_parity) %in%
         unique(read.csv(file.path(data_dir, "presence_parity_mediation_bayesian.csv"))$predictor))) {
  names(pooled_presence_parity) <- recode(names(pooled_presence_parity), !!!presence_parity_name_map)
}

total_presence_parity <- compute_total_effects(pooled_presence_parity) %>%
  attach_n(file.path(data_dir, "presence_parity_mediation_bayesian.csv")) %>%
  tidy_cols()

cat("\nTotal effect rows (presence/parity):\n")
print(as.data.frame(total_presence_parity), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════
# 4. Mother network position / eigen-centrality (script 7) — nested
# ══════════════════════════════════════════════════════════════════════
pooled_mom_eigen <- readRDS(file.path(data_dir, "sem_mother_eigen_network_pooled_posteriors_bayesian.rds"))
cat("\n\nMother eigen-network pooled posteriors — top-level names found:\n")
print(names(pooled_mom_eigen))
cat("Confirm these match the 'predictor' values in sem_mother_eigen_network_results_bayesian.csv:\n")
print(unique(read.csv(file.path(data_dir, "sem_mother_eigen_network_results_bayesian.csv"))$predictor))

# ── EDIT IF NEEDED ───────────────────────────────────────────────────
mom_eigen_name_map <- c(
  "groom" = "Mother grooming eigen-centrality",
  "prox"  = "Mother proximity eigen-centrality"
)
if (!all(names(pooled_mom_eigen) %in%
         unique(read.csv(file.path(data_dir, "sem_mother_eigen_network_results_bayesian.csv"))$predictor))) {
  names(pooled_mom_eigen) <- recode(names(pooled_mom_eigen), !!!mom_eigen_name_map)
}

total_mom_eigen <- compute_total_effects(pooled_mom_eigen) %>%
  attach_n(file.path(data_dir, "sem_mother_eigen_network_results_bayesian.csv")) %>%
  tidy_cols()

cat("\nTotal effect rows (mother eigen-network):\n")
print(as.data.frame(total_mom_eigen), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════
# 5. Sanity check: flag any total-effect rows with a missing n
#    (means the predictor/mediator name-matching above failed silently)
# ══════════════════════════════════════════════════════════════════════
all_totals <- bind_rows(
  total_rank            %>% mutate(analysis = "maternal_rank"),
  total_investment      %>% mutate(analysis = "investment"),
  total_presence_parity %>% mutate(analysis = "presence_parity"),
  total_mom_eigen       %>% mutate(analysis = "mother_eigen_network")
)

missing_n <- all_totals %>% filter(is.na(n))
if (nrow(missing_n) > 0) {
  cat("\n\n", strrep("!", 70), "\n", sep = "")
  cat("WARNING: the following total-effect rows have no matching n —\n")
  cat("the predictor/mediator name-matching failed for these. Check the\n")
  cat("name_map objects above against the actual names printed for each\n")
  cat("pooled-posterior object.\n")
  print(as.data.frame(missing_n), row.names = FALSE)
  cat(strrep("!", 70), "\n")
} else {
  cat("\n\nAll total-effect rows matched successfully to an n. Good.\n")
}

# ══════════════════════════════════════════════════════════════════════
# 6. Write updated CSVs: original results + total-effect row appended,
#    per analysis, plus one combined file across all four
# ══════════════════════════════════════════════════════════════════════
write_with_total <- function(original_csv_path, total_tbl, out_path) {
  orig <- read.csv(original_csv_path, stringsAsFactors = FALSE)
  combined <- bind_rows(orig, total_tbl %>% select(-any_of("analysis")))
  if ("predictor" %in% names(combined)) {
    combined <- combined %>% arrange(predictor, mediator)
  } else {
    combined <- combined %>% arrange(mediator)
  }
  write.csv(combined, out_path, row.names = FALSE)
  cat("Saved:", out_path, "\n")
}

write_with_total(
  file.path(data_dir, "rank_mediation_results_bayesian_joint.csv"),
  total_rank,
  file.path(data_dir, "rank_mediation_results_bayesian_joint_with_total.csv")
)
write_with_total(
  file.path(data_dir, "investment_mediation_bayesian.csv"),
  total_investment,
  file.path(data_dir, "investment_mediation_bayesian_with_total.csv")
)
write_with_total(
  file.path(data_dir, "presence_parity_mediation_bayesian.csv"),
  total_presence_parity,
  file.path(data_dir, "presence_parity_mediation_bayesian_with_total.csv")
)
write_with_total(
  file.path(data_dir, "sem_mother_eigen_network_results_bayesian.csv"),
  total_mom_eigen,
  file.path(data_dir, "sem_mother_eigen_network_results_bayesian_with_total.csv")
)

write.csv(all_totals,
          file.path(data_dir, "all_total_effects_combined.csv"),
          row.names = FALSE)
cat("Saved combined total-effects-only table:",
    file.path(data_dir, "all_total_effects_combined.csv"), "\n")

cat("\n", strrep("=", 70), "\n", sep = "")
cat("Done. No models were refit — everything above was computed directly\n")
cat("from the saved pooled posteriors (c_prime + indirect per draw).\n")
cat(strrep("=", 70), "\n")

