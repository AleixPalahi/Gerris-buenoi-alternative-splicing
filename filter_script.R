
# R script to filter out events with low or uneven support from junction counts. 

# ---- Configuration/ Threshold settings  -----------------------------------------

# Depth requirement for a library to count toward observability
OBS_MIN_COUNT      <- 20       # per-library minimum: (IJC + SJC) must be > OBS_MIN_COUNT

# Observability fraction and floor (per condition)
OBS_PCT_LIBS       <- 0.50     # e.g., 0.50 = require >= 50% of libraries in the condition
OBS_MIN_LIBS_FLOOR <- 1L       # at least this many libraries must pass (even if n_libs is small)

# Contestability (minor isoform) per-library thresholds
CONT_INC_MIN_COUNT <- 10        # IJC threshold for inclusion evidence (>=)
CONT_SKIP_MIN_COUNT<- 10        # SJC threshold for skipping evidence (>=)

# Contestability fraction and floor (per condition)
MINOR_PCT_LIBS       <- 0.50   # e.g., 0.50 = minor isoform must be seen in >= 50% of libs
MINOR_MIN_LIBS_FLOOR <- 2L     # at least this many libraries must support the minor isoform

# I/O
INPUT_DIRS <- c("photoperiod-comparisons", "tissue-comparison","stage-comparison")
FILE_REGEX <- "\\.txt$"        # refine if needed (e.g., ".*_SE\\.MATS\\.JC\\.txt$")

# -----------------------------------------------------------------------------


suppressWarnings({
  suppressPackageStartupMessages({
    # base R only
  })
})

# ---- Helpers ----------------------------------------------------------------

# Function to split comma-separated junction counts
split_ints <- function(x) {
  if (is.na(x) || x == "") return(integer(0))
  parts <- strsplit(as.character(x), ",", fixed = TRUE)[[1]]
  parts_trim <- trimws(parts)
  out <- integer(length(parts_trim))
  for (i in seq_along(parts_trim)) {
    xi <- parts_trim[i]
    if (xi == "" || toupper(xi) == "NA") {
      out[i] <- 0L
    } else {
      val <- suppressWarnings(as.numeric(xi))
      out[i] <- ifelse(is.na(val), 0L, as.integer(round(val)))
    }
  }
  out
}


get_replicate_vectors <- function(row, inc_col, skip_col) {
  ijc <- split_ints(row[[inc_col]])
  sjc <- split_ints(row[[skip_col]])
  if (length(ijc) != length(sjc)) {
    max_len <- max(length(ijc), length(sjc))
    if (length(ijc) < max_len) ijc <- c(ijc, integer(max_len - length(ijc)))
    if (length(sjc) < max_len) sjc <- c(sjc, integer(max_len - length(sjc)))
  }
  list(ijc = ijc, sjc = sjc)
}

# Count libraries where total junction support exceeds the minimum
count_supporting_libs <- function(ijc_vec, sjc_vec, min_total) {
  totals <- ijc_vec + sjc_vec
  sum(totals > min_total)   # strict '>' as per your original intent
}

# Count isoform-supporting libraries (per condition)
count_isoform_libs <- function(ijc_vec, sjc_vec, inc_min, skip_min) {
  n_inc  <- sum(ijc_vec >= inc_min)
  n_skip <- sum(sjc_vec >= skip_min)
  list(n_inc = n_inc, n_skip = n_skip, n_min = min(n_inc, n_skip))
}

# Convert a percentage requirement to an integer threshold of libraries (with floor)
required_libs_from_pct <- function(n_libs, pct, floor_min) {
  if (n_libs <= 0) return(0L)
  req <- as.integer(ceiling(pct * n_libs))
  if (req < floor_min) floor_min else req
}

# Observability: require >= obs_min_libs libraries with (IJC + SJC) > OBS_MIN_COUNT
passes_observability <- function(ijc_vec, sjc_vec, obs_min_count, obs_min_libs) {
  count_supporting_libs(ijc_vec, sjc_vec, obs_min_count) >= obs_min_libs
}

# Contestability: require minor isoform support (min of inclusion/skip counts) >= req_minor_libs
passes_contestability <- function(ijc_vec, sjc_vec, inc_min, skip_min, req_minor_libs) {
  iso <- count_isoform_libs(ijc_vec, sjc_vec, inc_min, skip_min)
  iso$n_min >= req_minor_libs
}

# ---- Core filtering for one file --------------------------------------------

process_file <- function(in_path, out_path) {
  df <- tryCatch({
    read.table(in_path, header = TRUE, sep = "\t", quote = "", comment.char = "",
               check.names = FALSE, stringsAsFactors = FALSE)
  }, error = function(e) {
    message(sprintf("Failed to read file: %s (%s)", in_path, e$message))
    return(NULL)
  })
  if (is.null(df)) return(invisible(NULL))
  
  required_cols <- c("IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2")
  missing <- setdiff(required_cols, colnames(df))
  if (length(missing) > 0) {
    message(sprintf("Skipping file (missing columns: %s): %s",
                    paste(missing, collapse = ", "), in_path))
    return(invisible(NULL))
  }
  
  n <- nrow(df)
  pass_obs_cond1  <- logical(n)
  pass_obs_cond2  <- logical(n)
  pass_cont_cond1 <- logical(n)
  pass_cont_cond2 <- logical(n)
  
  for (i in seq_len(n)) {
    row <- df[i, , drop = FALSE]
    
    # ----- Condition 1 -----
    v1 <- get_replicate_vectors(row, "IJC_SAMPLE_1", "SJC_SAMPLE_1")
    n1 <- length(v1$ijc)  # equal to length(v1$sjc) after padding
    
    obs_req_cond1   <- required_libs_from_pct(n1, OBS_PCT_LIBS,       OBS_MIN_LIBS_FLOOR)
    minor_req_cond1 <- required_libs_from_pct(n1, MINOR_PCT_LIBS,     MINOR_MIN_LIBS_FLOOR)
    
    pass_obs_cond1[i]  <- passes_observability(v1$ijc, v1$sjc, OBS_MIN_COUNT, obs_req_cond1)
    pass_cont_cond1[i] <- passes_contestability(v1$ijc, v1$sjc, CONT_INC_MIN_COUNT, CONT_SKIP_MIN_COUNT, minor_req_cond1)
    
    # ----- Condition 2 -----
    v2 <- get_replicate_vectors(row, "IJC_SAMPLE_2", "SJC_SAMPLE_2")
    n2 <- length(v2$ijc)
    
    obs_req_cond2   <- required_libs_from_pct(n2, OBS_PCT_LIBS,       OBS_MIN_LIBS_FLOOR)
    minor_req_cond2 <- required_libs_from_pct(n2, MINOR_PCT_LIBS,     MINOR_MIN_LIBS_FLOOR)
    
    pass_obs_cond2[i]  <- passes_observability(v2$ijc, v2$sjc, OBS_MIN_COUNT, obs_req_cond2)
    pass_cont_cond2[i] <- passes_contestability(v2$ijc, v2$sjc, CONT_INC_MIN_COUNT, CONT_SKIP_MIN_COUNT, minor_req_cond2)
  }
  
  # ---- Combine across conditions (Option 1: OR across conditions) ------------
  pass_obs     <- pass_obs_cond1 | pass_obs_cond2
  pass_contest <- pass_cont_cond1 | pass_cont_cond2
  pass_all     <- pass_obs & pass_contest
  
  # ---- Append flags & write output ------------------------------------------
  df$pass_obs_cond1     <- pass_obs_cond1
  df$pass_obs_cond2     <- pass_obs_cond2
  df$pass_contest_cond1 <- pass_cont_cond1
  df$pass_contest_cond2 <- pass_cont_cond2
  df$pass_obs           <- pass_obs
  df$pass_contest       <- pass_contest
  df$pass_all           <- pass_all
  
  df_filtered <- df[df$pass_all == TRUE, , drop = FALSE]
  
  dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
  write.table(df_filtered, file = out_path, sep = "\t", quote = FALSE, row.names = FALSE)
  
  message(sprintf("Processed: %s\n  Retained: %d / %d (%.1f%%)\n  Output: %s",
                  in_path,
                  nrow(df_filtered), nrow(df),
                  ifelse(nrow(df) > 0, 100 * nrow(df_filtered) / nrow(df), 0),
                  out_path))
}

# ---- Driver -----------------------------------------------------------------

main <- function() {
  wd <- getwd()
  message(sprintf("Working directory: %s", wd))
  
  for (input_dir in INPUT_DIRS) {
    in_dir_path  <- file.path(wd, input_dir)
    out_dir_path <- file.path(wd, paste0(input_dir, "_filtered"))
    
    if (!dir.exists(in_dir_path)) {
      message(sprintf("Input directory not found, skipping: %s", in_dir_path))
      next
    }
    dir.create(out_dir_path, showWarnings = FALSE, recursive = TRUE)
    
    files <- list.files(in_dir_path, pattern = FILE_REGEX, full.names = TRUE)
    if (length(files) == 0) {
      message(sprintf("No matching files found in: %s", in_dir_path))
      next
    }
    
    for (in_file in files) {
      base <- basename(in_file)
      base_noext <- sub("\\.txt$", "", base, ignore.case = TRUE)
      out_file <- file.path(out_dir_path, paste0(base_noext, "_filtered.txt"))
      process_file(in_file, out_file)
    }
  }
  
  message("All done.")
}

# Run as script
if (identical(environment(), globalenv())) {
  main()
}
