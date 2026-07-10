
# Summarize significant events and unique genes across all categories
# NEW files: have headers with GeneID (auto-detected)
# OLD files: no headers; GeneID is column 2
# Writes a single combined tab-delimited file: summary_all.txt

# =========================
# CONFIGURATION
# =========================

category_prefixes <- c("photoperiod", "stage", "tissue")

# Gene column candidates for NEW files only (put the most likely first)
gene_col_candidates <- c(
  "GeneID", "gene_id", "Gene", "geneSymbol", "gene", "GeneSymbol"
)

# If gene IDs in NEW files might be comma-separated within a cell
split_gene_ids <- TRUE


# =========================
# HELPER FUNCTIONS
# =========================

# Extract pair-specific identifier
# Example bases:
#   A3SS-A-X.MATS.JCEC_filtered_FDR_significant -> A-X
#   MXE-wb-18-12_filtered_events                 -> wb-18-12
extract_pair_id <- function(filename_base) {
  x <- filename_base
  x <- sub("_filtered_FDR_significant$", "", x, ignore.case = TRUE)
  x <- sub("_filtered_events$", "", x, ignore.case = TRUE)
  x <- sub("\\.MATS\\.JCEC$", "", x, ignore.case = TRUE)
  
  tokens <- strsplit(x, "-", fixed = TRUE)[[1]]
  if (length(tokens) <= 1) return(NA_character_)
  paste(tokens[-1], collapse = "-")
}

# Detect gene column in NEW files
detect_gene_col <- function(df, candidates) {
  present <- candidates[candidates %in% colnames(df)]
  if (length(present) == 0) return(NA_character_)
  present[1]
}

# Count unique genes from a vector
count_unique_genes <- function(vec, split_commas = TRUE) {
  v <- vec[!is.na(vec)]
  if (length(v) == 0) return(0L)
  
  if (split_commas) {
    parts <- unlist(strsplit(v, ",", fixed = TRUE))
    parts <- trimws(parts)
    parts <- parts[nchar(parts) > 0]
    length(unique(parts))
  } else {
    v <- trimws(v)
    v <- v[nchar(v) > 0]
    length(unique(v))
  }
}

# Summarize NEW file (header present)
summarize_new_file <- function(path) {
  df <- tryCatch(
    read.delim(
      path,
      header = TRUE,
      sep = "\t",
      quote = "\"",
      comment.char = "",
      stringsAsFactors = FALSE,
      check.names = FALSE
    ),
    error = function(e) NULL
  )
  
  if (is.null(df)) return(list(events = NA_integer_, genes = NA_integer_))
  
  n_events <- nrow(df)
  
  gene_col <- detect_gene_col(df, gene_col_candidates)
  if (is.na(gene_col)) {
    n_genes <- NA_integer_
  } else {
    n_genes <- count_unique_genes(df[[gene_col]], split_gene_ids)
  }
  
  list(events = n_events, genes = n_genes)
}

# Summarize OLD file (NO header; GeneID = column 2)
summarize_old_file <- function(path) {
  df <- tryCatch(
    read.delim(
      path,
      header = FALSE,
      sep = "\t",
      quote = "\"",
      comment.char = "",
      stringsAsFactors = FALSE
    ),
    error = function(e) NULL
  )
  
  if (is.null(df) || ncol(df) < 2) {
    return(list(events = NA_integer_, genes = NA_integer_))
  }
  
  n_events <- nrow(df)
  genes <- df[[2]]
  
  n_genes <- count_unique_genes(genes, split_commas = FALSE)
  
  list(events = n_events, genes = n_genes)
}

# Index files in a directory by pair ID
index_files_by_pair <- function(dir_path, file_pattern) {
  files <- list.files(dir_path, pattern = file_pattern, full.names = TRUE)
  idx <- character(0)
  
  for (f in files) {
    base <- basename(f)
    base <- sub("\\.txt$", "", base, ignore.case = TRUE)
    base <- tools::file_path_sans_ext(base)
    
    pair <- extract_pair_id(base)
    if (is.na(pair)) next
    idx[pair] <- f
  }
  idx
}


# =========================
# MAIN
# =========================

all_dirs <- list.dirs(".", recursive = FALSE, full.names = FALSE)
all_rows <- list()  # collect rows for all categories

for (cat in category_prefixes) {
  
  new_dir <- grep(paste0("^", cat, ".*_filtered_FDR_significant$"),
                  all_dirs, value = TRUE)
  old_dir <- grep(paste0("^", cat, ".*_old$"),
                  all_dirs, value = TRUE)
  
  if (length(new_dir) == 0 || length(old_dir) == 0) {
    message("Skipping category '", cat, "': missing new or old directory.")
    next
  }
  
  new_dir <- new_dir[1]
  old_dir <- old_dir[1]
  
  message("\nProcessing category: ", cat)
  
  new_idx <- index_files_by_pair(
    new_dir,
    file_pattern = "_filtered_FDR_significant\\.txt$"
  )
  
  old_idx <- index_files_by_pair(
    old_dir,
    file_pattern = "_filtered_events\\.txt$"
  )
  
  common_pairs <- intersect(names(new_idx), names(old_idx))
  if (length(common_pairs) == 0) {
    message("  No matched pairs for category: ", cat)
    next
  }
  
  cat_rows <- lapply(common_pairs, function(p) {
    new_sum <- summarize_new_file(new_idx[[p]])
    old_sum <- summarize_old_file(old_idx[[p]])
    
    data.frame(
      category = cat,
      pair_id = p,
      new_events = new_sum$events,
      old_events = old_sum$events,
      new_unique_genes = new_sum$genes,
      old_unique_genes = old_sum$genes,
      stringsAsFactors = FALSE
    )
  })
  
  if (length(cat_rows) > 0) {
    all_rows[[cat]] <- do.call(rbind, cat_rows)
  }
}

# Combine all categories and write one file
if (length(all_rows) > 0) {
  summary_all <- do.call(rbind, all_rows)
  
  # Optional: add deltas (uncomment if useful)
  # summary_all$delta_events <- summary_all$new_events - summary_all$old_events
  # summary_all$delta_unique_genes <- summary_all$new_unique_genes - summary_all$old_unique_genes
  
  out_file <- "summary_all.txt"
  write.table(summary_all,
              file = out_file,
              sep = "\t",
              quote = FALSE,
              row.names = FALSE)
  
  message("\nWrote combined summary: ", out_file, " (", nrow(summary_all), " rows)")
} else {
  message("\nNo summaries generated; check directory names and file patterns.")
}

message("Done.")
