
# R script to extract significant events from the filtered files with new FDR
# for all files in multiple input directories

# ---- CONFIGURATION ----
input_dirs <- c(
  "photoperiod-comparisons_filtered_FDR",
  "stage-comparison_filtered_FDR",
  "tissue-comparison_filtered_FDR"
)

file_pattern <- NULL   # e.g. "_assessment\\.txt$"
write_empty <- TRUE

# ---- PROCESSING ----
for (input_dir in input_dirs) {
  
  # Create output directory
  output_dir <- paste0(basename(input_dir), "_significant")
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  # List files
  files <- list.files(input_dir, pattern = file_pattern, full.names = TRUE)
  if (length(files) == 0) next
  
  for (file in files) {
    
    # Read file
    data <- tryCatch(
      read.delim(
        file,
        header = TRUE,
        sep = "\t",
        quote = "\"",
        comment.char = "",
        stringsAsFactors = FALSE,
        check.names = FALSE
      ),
      error = function(e) NULL
    )
    if (is.null(data)) next
    
    # Check required columns
    required_cols <- c("FDR_new", "IncLevelDifference")
    if (!all(required_cols %in% colnames(data))) next
    
    # Coerce to numeric
    data$FDR_new <- suppressWarnings(as.numeric(data$FDR_new))
    data$IncLevelDifference <- suppressWarnings(as.numeric(data$IncLevelDifference))
    
    # ---- FILTER SIGNIFICANT EVENTS ----
    sig <- subset(
      data,
      !is.na(FDR_new) & FDR_new < 0.05 &
        !is.na(IncLevelDifference) &
        (IncLevelDifference > 0.05 | IncLevelDifference < -0.05)
    )
    
    # ---- ORDER BY ABS(IncLevelDifference), DESCENDING ----
    if (nrow(sig) > 0) {
      sig <- sig[order(abs(sig$IncLevelDifference), decreasing = TRUE), ]
    }
    
    # ---- WRITE OUTPUT ----
    out_file <- paste0(
      tools::file_path_sans_ext(basename(file)),
      "_significant.txt"
    )
    output_path <- file.path(output_dir, out_file)
    
    if (nrow(sig) > 0 || write_empty) {
      write.table(
        sig,
        file = output_path,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
      )
    }
  }
}
