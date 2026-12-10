# In RStudio: set working directory to this file's folder, then Source.
# In Terminal: cd to this folder; Rscript run_sun2954.R
source("leaf_morphometrics.R")
self_test_geometry()
result <- run_leaf_morphometrics(
  image = "Sun2954.tiff",
  output_dir = "Sun2954_R_vertical_20",
  scale_px = 301.5,
  scale_length = 0.5,
  scale_unit = "mm",
  output_unit = "mm",
  n_rows = 2L,
  leaves_per_row = 10L,
  row_labels = c("PSL", "SSL"),
  n_sections = 20L,
  threshold = 12L,
  min_area = 300L,
  landmarks_csv = NULL,
  reference_csv = "reference_Table_A1.csv"
)
print(result$summary)
print(read.csv("Sun2954_R_vertical_20/paired_comparison_summary.csv"))
