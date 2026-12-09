# Download (or reuse cached) national NHSN and ILI+ data from Delphi Epidata.
#
# The raw downloads are cached as CSV in `cache_dir`.  With refresh = TRUE the
# API is queried and the cache overwritten; if the query fails (e.g. no
# network) the cache is used with a warning.  With refresh = FALSE the cache
# is used when present.  This makes the real-data scripts re-runnable offline
# and reproducible against a fixed data snapshot.
#
#' Download (or reuse cached) national weekly NHSN flu admissions and ILI+.
#'
#' Queries Delphi Epidata via epidatr::epidata_snapshot(): NHSN confirmed_admissions_flu_ew (nation),
#' and ILI+ = fluview_ilinet `ili` x fluview_resp_lab_clinical `pct_positive` / 100 (nation, merged by
#' date).  Caching: files nhsn_national.csv, ili_plus_national.csv and downloaded_at.txt in cache_dir
#' (created if missing).  The API is queried when refresh = TRUE or when either CSV is missing; a
#' successful download overwrites the cache and the timestamp.  If the download fails, the cache is used
#' with a warning, or an error is raised when no cache exists.  With refresh = FALSE and a cache present,
#' no network access occurs.
#'
#' @param cache_dir  Character, directory for the CSV cache (default "data", relative to the working dir).
#' @param refresh  Logical; TRUE (default) tries the API first and falls back to the cache; FALSE uses
#'   the cache when both files exist (downloads only if the cache is missing).
#' @param historical_ili  Logical; TRUE (default) prepends pre-Delphi ILI+ weeks (1997-2016) from
#'   fetch_historical_ili_plus() for dates before the first Delphi ILI+ week.  The Delphi cache file
#'   ili_plus_national.csv stays Delphi-only; the merge happens after loading.
#' @param historical_exclude  Character vector of season labels dropped from the historical weeks
#'   (default the pandemic seasons c("2008-09", "2009-10")).
#' @return A list with elements:
#'     - `nhsn`  data.frame sorted by date with columns `date` (Date, Epidata reference_time) and
#'       `value` (weekly national confirmed flu admissions).
#'     - `ili_plus`  data.frame sorted by date with columns `date` (Date), `value` (ILI+ =
#'       ili * pct_positive / 100), `ili` (weighted ILI, percent), `pct_positive` (percent of
#'       specimens positive for influenza) and `source` ("delphi" or "iddata_s3").
#'     - `downloaded_at`  character(1), timestamp "%Y-%m-%d %H:%M:%S %Z" of the cached download read
#'       from downloaded_at.txt, or NULL (element absent) if that file does not exist.
fetch_flu_data <- function(cache_dir = "data", refresh = TRUE, historical_ili = TRUE,
                           historical_exclude = c("2008-09", "2009-10")) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  f_nhsn <- file.path(cache_dir, "nhsn_national.csv")
  f_ili <- file.path(cache_dir, "ili_plus_national.csv")
  have_cache <- file.exists(f_nhsn) && file.exists(f_ili)

  # download(): no input -> list(nhsn = data.frame(date, value),
  #   ili_plus = data.frame(date, value, ili, pct_positive)), both sorted by date; errors on API failure.
  download <- function() {
    suppressMessages({ requireNamespace("epidatr"); requireNamespace("dplyr") })
    nhsn <- epidatr::epidata_snapshot(source = "nhsn", signals = "confirmed_admissions_flu_ew", geo_type = "nation")
    nhsn <- data.frame(date = as.Date(nhsn$reference_time), value = nhsn$value)
    ili <- epidatr::epidata_snapshot(source = "fluview_ilinet", signals = "ili", geo_type = "nation")
    pos <- epidatr::epidata_snapshot(source = "fluview_resp_lab_clinical", signals = "pct_positive", geo_type = "nation")
    ili <- data.frame(date = as.Date(ili$reference_time), ili = ili$value)
    pos <- data.frame(date = as.Date(pos$reference_time), pct = pos$value)
    ip <- merge(ili, pos, by = "date")
    ili_plus <- data.frame(date = ip$date, value = ip$ili * ip$pct / 100, ili = ip$ili, pct_positive = ip$pct)
    list(nhsn = nhsn[order(nhsn$date), ], ili_plus = ili_plus[order(ili_plus$date), ])
  }

  out <- NULL
  if (refresh || !have_cache) {
    out <- tryCatch(download(), error = function(e) {
      if (!have_cache) stop("Download failed and no cache exists: ", conditionMessage(e), call. = FALSE)
      warning("Download failed (", conditionMessage(e), "); using cached data in ", cache_dir, call. = FALSE)
      NULL
    })
    if (!is.null(out)) {
      utils::write.csv(out$nhsn, f_nhsn, row.names = FALSE)
      utils::write.csv(out$ili_plus, f_ili, row.names = FALSE)
      writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), file.path(cache_dir, "downloaded_at.txt"))
    }
  }
  if (is.null(out)) {
    out <- list(nhsn = utils::read.csv(f_nhsn), ili_plus = utils::read.csv(f_ili))
    out$nhsn$date <- as.Date(out$nhsn$date); out$ili_plus$date <- as.Date(out$ili_plus$date)
  }
  out$downloaded_at <- if (file.exists(file.path(cache_dir, "downloaded_at.txt"))) readLines(file.path(cache_dir, "downloaded_at.txt"))
  out$ili_plus$source <- "delphi"
  if (historical_ili) {
    hist <- fetch_historical_ili_plus(cache_dir, exclude_seasons = historical_exclude)
    hist <- hist[hist$date < min(out$ili_plus$date), ]
    out$ili_plus <- rbind(hist[, names(out$ili_plus)], out$ili_plus)
  }
  out
}

#' Download (or reuse cached) pre-2016 national ILI+ from the Reich Lab iddata S3 bucket.
#'
#' Delphi's clinical-lab percent positive (used by fetch_flu_data()) starts in Oct 2016.  Earlier ILI+ is
#' built the way reichlab/iddata's ILINetDataSource(scale_to_positive = TRUE) does it: national weighted
#' ILI (influenza-ilinet/ilinet.csv) x WHO/NREVSS percent positive (influenza-who-nrevss/who-nrevss.csv)
#' / 100, joined on iddata's season and season_week.  Before 2015/16 the percent positive is the
#' combined WHO + NREVSS lab figure; from 2015/16 on it matches Delphi's clinical-lab series exactly.
#' iddata's out-of-season filter is applied (1997/98-2001/02 keep season weeks 10-42, 2002/03 keeps
#' 10-52; off-season reporting was unreliable).  Dates are the week-ending Saturday (week_start + 6),
#' matching Delphi's reference_time.  Rows are then relabelled with this project's season_of() (Sep 1
#' start, via split_seasons()), and seasons in exclude_seasons are dropped by those labels.
#' The S3 files are static (they end Sept 2023), so they are downloaded once and cached in
#' ili_plus_national_historical.csv; delete that file to force a re-download.
#'
#' @param cache_dir  Character, cache directory (default "data"; created if missing).
#' @param exclude_seasons  Character vector of project season labels to drop (default the pandemic
#'   seasons c("2008-09", "2009-10")).
#' @return data.frame sorted by date with columns `date` (Date), `value` (ILI+), `ili` (weighted ILI,
#'   percent), `pct_positive` (percent) and `source` ("iddata_s3").
fetch_historical_ili_plus <- function(cache_dir = "data", exclude_seasons = c("2008-09", "2009-10")) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(cache_dir, "ili_plus_national_historical.csv")
  if (file.exists(f)) {
    h <- utils::read.csv(f); h$date <- as.Date(h$date)
  } else {
    base <- "https://infectious-disease-data.s3.amazonaws.com/data-raw/"
    ili <- utils::read.csv(paste0(base, "influenza-ilinet/ilinet.csv"), fileEncoding = "latin1")
    pos <- utils::read.csv(paste0(base, "influenza-who-nrevss/who-nrevss.csv"), fileEncoding = "latin1")
    ili <- ili[ili$region_type == "National", c("season", "season_week", "week_start", "weighted_ili")]
    pos <- pos[pos$region_type == "National", c("season", "season_week", "percent_positive")]
    early <- sprintf("%d/%02d", 1997:2001, (1998:2002) %% 100)
    ili <- ili[(ili$season %in% early & ili$season_week %in% 10:42) |
                 (ili$season == "2002/03" & ili$season_week %in% 10:52) |
                 !(ili$season %in% c(early, "2002/03")), ]
    m <- merge(ili, pos, by = c("season", "season_week"))
    h <- data.frame(date = as.Date(m$week_start) + 6, value = m$weighted_ili * m$percent_positive / 100,
                    ili = m$weighted_ili, pct_positive = m$percent_positive, source = "iddata_s3")
    h <- h[order(h$date), ]
    utils::write.csv(h, f, row.names = FALSE)
  }
  h <- do.call(rbind, split_seasons(h))   # relabel by project season (Sep 1 start)
  h <- h[!h$season %in% exclude_seasons, c("date", "value", "ili", "pct_positive", "source")]
  rownames(h) <- NULL
  h[order(h$date), ]
}

#' Download (or reuse cached) state-level weekly NHSN flu admissions (Extension 2).
#'
#' State-level NHSN, cached like fetch_flu_data(): queries confirmed_admissions_flu_ew for ALL states
#' (geo_values = "*") and caches them in nhsn_states.csv (+ timestamp states_downloaded_at.txt).  The
#' API is queried when refresh = TRUE or the CSV is missing; on failure the cache is used with a
#' warning (error if no cache).  The requested states are selected after loading.
#'
#' @param states  Character vector of Epidata state codes (lower-case two-letter, e.g. c("ca", "fl")).
#'   Requested states that are not in the data are reported with a warning and omitted.
#' @param cache_dir  Character, cache directory (default "data"; created if missing).
#' @param refresh  Logical; TRUE (default) tries the API first, FALSE uses the cache when it exists.
#' @return Named list (names = requested state codes found in the data, in the order requested) of
#'   data.frames with columns `date` (Date) and `value` (weekly confirmed flu admissions), sorted by date.
fetch_state_nhsn <- function(states, cache_dir = "data", refresh = TRUE) {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(cache_dir, "nhsn_states.csv")
  out <- NULL
  if (refresh || !file.exists(f)) {
    out <- tryCatch({
      x <- epidatr::epidata_snapshot(source = "nhsn", signals = "confirmed_admissions_flu_ew",
                                     geo_type = "state", geo_values = "*")
      x <- data.frame(geo = x$geo_value, date = as.Date(x$reference_time), value = x$value)
      utils::write.csv(x, f, row.names = FALSE)
      writeLines(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), file.path(cache_dir, "states_downloaded_at.txt"))
      x
    }, error = function(e) {
      if (!file.exists(f)) stop("State download failed and no cache exists: ", conditionMessage(e), call. = FALSE)
      warning("State download failed (", conditionMessage(e), "); using cache.", call. = FALSE)
      NULL
    })
  }
  if (is.null(out)) { out <- utils::read.csv(f); out$date <- as.Date(out$date) }
  missing_states <- setdiff(states, unique(out$geo))
  if (length(missing_states)) {
    warning("Requested state(s) not found in the NHSN data and omitted: ", paste(missing_states, collapse = ", "),
            call. = FALSE)
  }
  out <- out[out$geo %in% states, ]
  out <- out[order(out$geo, out$date), ]
  res <- split(out[, c("date", "value")], out$geo)
  res[intersect(states, names(res))]
}

#' Identify the current (in-progress) season among a geography's seasons.
#'
#' The latest season is the current season only if it is genuinely in progress: it has fewer than
#' min_weeks_complete weekly rows, is not in exclude_seasons, and has at least min_observed non-missing
#' values.  Otherwise there is no current season (NULL).
#'
#' @param ss  Named list of season data.frames (date, value, ...) as returned by split_seasons(), sorted
#'   by season label.
#' @param min_weeks_complete  Integer, number of weekly rows that makes a season complete (default 52).
#' @param exclude_seasons  Character vector of season labels that can never be the current season.
#' @param min_observed  Integer, minimum number of non-missing values required to forecast (default 2).
#' @return Character(1) label of the current season, or NULL if the latest season is not in progress.
current_season_label <- function(ss, min_weeks_complete = 52, exclude_seasons = character(0), min_observed = 2) {
  if (!length(ss)) return(NULL)
  last <- tail(names(ss), 1)
  d <- ss[[last]]
  if (nrow(d) < min_weeks_complete && !last %in% exclude_seasons && sum(!is.na(d$value)) >= min_observed) last
}

#' Map dates to influenza season labels.
#'
#' A season runs from 1 September through 31 August: dates in September-December belong to the season
#' starting that year, dates in January-August to the season starting the previous year.
#'
#' @param d  Date vector.
#' @return Character vector (same length as d) of season labels "YYYY-YY", e.g. "2023-24".
season_of <- function(d) {
  y <- as.integer(format(d, "%Y")) - (as.integer(format(d, "%m")) < 9)
  sprintf("%d-%02d", y, (y + 1) %% 100)
}

#' Split a weekly time series into seasons.
#'
#' Sorts by date, labels each row with season_of(date) and splits by season.
#'
#' @param df  data.frame with at least a `date` column (Date); other columns (e.g. `value`) are kept.
#' @return Named list (names = season labels "YYYY-YY", sorted) of data.frames: the rows of df for that
#'   season, sorted by date, with an added character column `season`.
split_seasons <- function(df) {
  df <- df[order(df$date), ]
  df$season <- season_of(df$date)
  split(df, df$season)
}

#' Build per-geography complete-season matrices and current partial seasons.
#'
#' Per-geography complete-season matrices (52-point grid) + current partial season, for the
#' hierarchical extension.  For each geography: split into seasons, keep seasons >= first_season
#' (string comparison of "YYYY-YY" labels) and not in exclude_seasons.  A season is complete (a
#' training season) if it has at least min_weeks_complete rows and -- unless allow_missing = TRUE -- no
#' missing values, the same rule as the national data (prepare_real_data()).  Complete seasons are
#' resampled with build_season_matrix().  The current season is chosen by current_season_label().
#'
#' @param series  Named list (names = geographies) of data.frames with columns `date` (Date) and `value`.
#' @param first_season  Character, earliest season label kept (default "2022-23").
#' @param exclude_seasons  Character vector of season labels dropped (default "2020-21").
#' @param min_weeks_complete  Integer, minimum number of weekly rows for a season to count as complete
#'   (default 52).
#' @param allow_missing  Logical, default FALSE.  If TRUE, full-length seasons with missing weeks are
#'   kept as training seasons (with NA), and validate_curves() later interpolates short interior gaps
#'   or excludes the season, with a warning; useful for geographies with reporting gaps (e.g. MN).
#' @return A list with elements:
#'     - `curves`  named list (per geography with >= 1 complete season) of matrices (52 x n_g complete
#'       seasons) on the 52-point grid; colnames = season labels.
#'     - `current`  named list (per geography with an in-progress latest season, see
#'       current_season_label()) of data.frames (date, value, season) with the observed weeks.
#'     - `date_maps`  named list (per geography in curves) of build_season_matrix() date maps: a list per
#'       season of data.frames (grid_index, grid_time, original_week, date).
#'     - `incomplete`  named list (per geography) of character labels of full-length seasons that were
#'       not used because they contain missing values (empty if none).
build_geo_matrices <- function(series, first_season = "2022-23", exclude_seasons = "2020-21",
                               min_weeks_complete = 52, allow_missing = FALSE) {
  curves <- list(); current <- list(); date_maps <- list(); incomplete <- list()
  for (g in names(series)) {
    ss <- split_seasons(series[[g]])
    ss <- ss[names(ss) >= first_season & !names(ss) %in% exclude_seasons]
    full <- Filter(function(d) nrow(d) >= min_weeks_complete, ss)
    comp <- if (allow_missing) full else Filter(function(d) !anyNA(d$value), full)
    incomplete[[g]] <- setdiff(names(full), names(comp))
    if (length(incomplete[[g]])) {
      warning(sprintf("%s: season(s) %s have missing weeks and were not used (set allow_missing = TRUE to keep them).",
                      g, paste(incomplete[[g]], collapse = ", ")), call. = FALSE)
    }
    if (length(comp)) {
      b <- build_season_matrix(lapply(comp, `[[`, "value"), lapply(comp, `[[`, "date"))
      curves[[g]] <- b$curves; date_maps[[g]] <- b$date_map
    }
    cur <- current_season_label(ss, min_weeks_complete, exclude_seasons)
    if (!is.null(cur)) current[[g]] <- ss[[cur]]
  }
  list(curves = curves, current = current, date_maps = date_maps, incomplete = incomplete)
}

#' Build national NHSN and ILI+ training matrices and identify the current season.
#'
#' Training matrices + current season, using the conventions of run_real_data.R: complete seasons
#' (>= min_weeks_complete weeks and no NA) are training seasons, exclude_seasons are dropped, NHSN
#' training starts at first_nhsn_season (earlier NHSN reporting was voluntary/partial), and each source
#' is resampled to the 52-point grid with build_season_matrix().
#'
#' @param dat  List as returned by fetch_flu_data(): `nhsn` and `ili_plus` data.frames (date, value, ...).
#' @param exclude_seasons  Character vector of season labels excluded from training (default "2020-21").
#' @param min_weeks_complete  Integer, minimum weekly rows for a complete season (default 52).
#' @param first_nhsn_season  Character, earliest NHSN training season (default "2022-23"; ILI+ is not
#'   restricted).
#' @return A list with elements:
#'     - `nhsn`  build_season_matrix() result for NHSN training seasons: list(curves = matrix 52 x n_H,
#'       seasons = character labels, date_map = per-season data.frames, n_weeks = named integer).
#'     - `ili`  the same structure for ILI+ training seasons.
#'     - `nhsn_seasons_all`  split_seasons(dat$nhsn): named list of ALL NHSN season data.frames.
#'     - `ili_seasons_all`  split_seasons(dat$ili_plus): named list of ALL ILI+ season data.frames.
#'     - `current`  character(1) label of the latest NHSN season if it is genuinely in progress (fewer
#'       than min_weeks_complete weeks, not excluded, >= 2 observed values; see current_season_label()),
#'       otherwise NULL.
prepare_real_data <- function(dat, exclude_seasons = "2020-21", min_weeks_complete = 52,
                              first_nhsn_season = "2022-23") {
  nhsn_s <- split_seasons(dat$nhsn)
  ili_s <- split_seasons(dat$ili_plus)
  # complete(s): named list of season data.frames -> sub-list with >= min_weeks_complete rows and no NA.
  complete <- function(s) Filter(function(d) nrow(d) >= min_weeks_complete && !anyNA(d$value), s)
  nhsn_hist <- complete(nhsn_s); ili_hist <- complete(ili_s)
  nhsn_hist <- nhsn_hist[setdiff(names(nhsn_hist), exclude_seasons)]
  ili_hist <- ili_hist[setdiff(names(ili_hist), exclude_seasons)]
  nhsn_hist <- nhsn_hist[names(nhsn_hist) >= first_nhsn_season]
  bH <- build_season_matrix(lapply(nhsn_hist, `[[`, "value"), lapply(nhsn_hist, `[[`, "date"))
  bL <- build_season_matrix(lapply(ili_hist, `[[`, "value"), lapply(ili_hist, `[[`, "date"))
  list(nhsn = bH, ili = bL, nhsn_seasons_all = nhsn_s, ili_seasons_all = ili_s,
       current = current_season_label(nhsn_s, min_weeks_complete, exclude_seasons))
}
