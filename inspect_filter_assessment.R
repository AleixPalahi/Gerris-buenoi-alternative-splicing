getwd()

# Set the directory containing the files
input_dir <- "/Users/erikgudmunds/Documents/Splice/min_coverage_filtering"


library(readr)
library(dplyr)
library(purrr)
library(stringr)


# Only files ending with "_assessment.txt"
files <- list.files(input_dir, pattern = "_assessment\\.txt$", full.names = TRUE)
if (length(files) == 0) stop("No files matching '_assessment.txt' found in: ", input_dir)

# Read all files and combine by column NAMES (more robust than base rbind)
combined_df <- files %>%
  set_names() %>% 
  map_dfr(
    ~ read_tsv(
      .x,
      col_names = TRUE,
      progress = FALSE,
      # Robust parsing options:
      quote = "\"",       # handle quoted fields
      comment = "",       # don't treat # as comment
      trim_ws = TRUE,     # trim surrounding whitespace
      na = c("", "NA"),   # standard NAs
      locale = locale(encoding = "UTF-8")  # handle BOM/encoding
    ),
    .id = "source_file"
  ) %>%
  mutate(source_file = basename(source_file))

# Inspect
glimpse(combined_df)

# Optional: write out combined table (tab-delimited)
write_tsv(combined_df, "combined_assessment.tsv")




library(ggplot2)

# Assume your data frame is called combined_df
# Columns: directory, file, row_count

# Create the plot
ggplot(combined_df, aes(x = file, y = percent_retained, fill = directory)) +
  geom_bar(stat = "identity") +
  coord_flip() +  # Horizontal bars
  facet_wrap(~ directory, scales = "free_y") +
  labs(
    title = "Row Counts per File by Directory",
    x = "File",
    y = "Percent_retained"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 8),
    strip.text = element_text(face = "bold",),
    legend.position = "none")+
  ylim(0, 100)  # Force y-axis (row_count) to go up to 100


ggsave("my_plot.pdf", width = 10, height = 6)










