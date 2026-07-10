# Script to evaluate number of events per comparison that was retained/removed in the filtering script
# input_dirs and out_df_name need to be changed for each comparison

getwd()
setwd("/Users/erikgudmunds/Documents/Splice/min_coverage_filtering")


# ---- CONFIGURATION ----
input_dirs <- c("stage-comparison", "stage-comparison_filtered") # Which directories that should be considered. 
output_df_name <- "stage_filter_assessment"  # Name of the final data frame.

# ---- MAIN SCRIPT ----
# Initialize an empty data frame
results <- data.frame(
  directory = character(),
  file = character(),
  row_count = integer(),
  stringsAsFactors = FALSE
)

# Loop through each directory
for (d in input_dirs) {
  files <- list.files(d, full.names = TRUE)
  for (f in files) {
    count <- nrow(read.table(f, header = TRUE))  # header row is NOT counted
    results <- rbind(results, data.frame(
      directory = d,
      file = basename(f),
      row_count = count,
      stringsAsFactors = FALSE
    ))
  }
}

# ---- Construct overview data frame ----
df <- subset(results, directory == input_dirs[1])
df <- cbind(df, events_after_filtering = 
              (subset(results, directory == input_dirs[2])$row_count))
df <- cbind(df, removed_events = (df$row_count - df$events_after_filtering))
df <- cbind(df, percent_retained = (df$events_after_filtering / df$row_count * 100))

# Assign to dynamic name
assign(output_df_name, df)

# Print the final data frame
print(get(output_df_name))


# Write the final data frame to a tab-delimited file
write.table(get(output_df_name),
            file = paste0(output_df_name, ".txt"),  # File name based on data frame name
            sep = "\t",                             # Tab delimiter
            row.names = FALSE,                      # Do not include row numbers
            quote = FALSE)                          # Do not quote strings





