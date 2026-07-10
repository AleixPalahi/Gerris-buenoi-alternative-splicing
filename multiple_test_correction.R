
# R script to add FDR_new column using Benjamini-Hochberg correction
# for all files in multiple input directories

# ---- CONFIGURATION ----
input_dirs <- c("photoperiod-comparisons_filtered", "stage-comparison_filtered","tissue-comparison_filtered")  # Replace with your directories

# ---- PROCESSING ----
for (input_dir in input_dirs) {
  # Create output directory
  output_dir <- paste0(input_dir, "_FDR")
  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
  }
  
  # List all files in input directory
  files <- list.files(input_dir, full.names = TRUE)
  
  for (file in files) {
    # Read file
    data <- tryCatch(read.delim(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE),
                     error = function(e) NULL)
    
    # Skip if read failed
    if (is.null(data)) next
    
    # Check for PValue column
    if (!"PValue" %in% colnames(data)) next
    
    # Convert PValue to numeric
    pvals <- suppressWarnings(as.numeric(data$PValue))
    
    # Compute FDR_new using BH method
    fdr_new <- p.adjust(pvals, method = "BH")
    
    # Append new column
    data$FDR_new <- fdr_new
    
    # Create output filename
    file_name <- paste0(tools::file_path_sans_ext(basename(file)), "_FDR.txt")
    output_path <- file.path(output_dir, file_name)
    
    # Write output
    write.table(data, file = output_path, sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
