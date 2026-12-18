# ══════════════════════════════════════════════════════════════════════
# both_seen_helpers.R
#
# Dyad denominators for the grooming networks: the number of days on which
# BOTH individuals of a dyad were recorded in the AD LIBITUM data
# (affiliative or agonistic) in that group during the window. Grooming
# events come from the ad libitum data, so numerator and denominator come
# from the same sampling method; scans are not used.
#
# Replaces the old denominator (days with affiliative data in the group,
# identical for every dyad), which assumed every individual was seen on
# every observation day.
#
# Requires data_dir/sightings.rds from build_sightings.R. Uses
# `sightings_raw` (before the presence filter): any day on which an animal
# was actually recorded counts, even if the life history says it was
# elsewhere. Every grooming record is itself in the affiliative data, so a
# grooming day is always a "both seen" day and event <= duration by
# construction.
# ══════════════════════════════════════════════════════════════════════

adlib_sources <- c("adlib_affiliative", "adlib_agonistic")

# Ad libitum seen days as a nested list: group -> individual -> sorted
# unique dates (stored as numbers for fast intersection)
load_seen_days <- function(data_dir) {
  s <- readRDS(file.path(data_dir, "sightings.rds"))$sightings_raw
  s <- s[s$source %in% adlib_sources, ]
  lapply(split(s, s$group), function(g)
    lapply(split(as.numeric(g$date), g$individual), function(x) sort(unique(x))))
}

# Adds `duration` = days both individuals were recorded in the ad libitum
# data in [start, end].
#   dyadic_data : one row per dyad, with an `event` column
#   id_a, id_b  : names of the two ID columns (e.g. "groomer", "groomee")
# Returns dyadic_data with `duration`; attribute "n_capped" counts dyads
# where event > both-seen days (should be 0; such dyads are capped at event).
# If the group has no ad libitum records at all, duration is NA (skip).
add_both_seen_duration <- function(dyadic_data, seen_days, group_name, start, end,
                                   id_a, id_b, event_col = "event") {
  seen_g <- seen_days[[group_name]]
  if (is.null(seen_g)) {
    dyadic_data$duration <- NA_integer_
    attr(dyadic_data, "n_capped") <- NA_integer_
    return(dyadic_data)
  }
  s <- as.numeric(as.Date(start)); e <- as.numeric(as.Date(end))
  in_window <- function(id) {
    x <- seen_g[[id]]
    if (is.null(x)) numeric(0) else x[x >= s & x <= e]
  }
  window_days <- lapply(setNames(nm = unique(c(dyadic_data[[id_a]], dyadic_data[[id_b]]))), in_window)

  dur <- mapply(function(a, b) length(intersect(window_days[[a]], window_days[[b]])),
                dyadic_data[[id_a]], dyadic_data[[id_b]], USE.NAMES = FALSE)

  n_capped <- sum(dyadic_data[[event_col]] > dur)
  dyadic_data$duration <- as.integer(pmax(dur, dyadic_data[[event_col]]))
  attr(dyadic_data, "n_capped") <- n_capped
  dyadic_data
}
