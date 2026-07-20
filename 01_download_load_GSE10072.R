# GSE10072: Download / Load GEO Data

# loads the sample metadata, and creates basic analysis variables.

# 1. Install required packages if they are not already installed

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

if (!requireNamespace("GEOquery", quietly = TRUE)) {
  BiocManager::install("GEOquery", ask = FALSE, update = FALSE)
}

if (!requireNamespace("curl", quietly = TRUE)) {
  install.packages("curl")
}

# Load GEOquery
library(GEOquery)


# 2. Create project data folders

# Data will be stored inside the project folder
raw_dir <- file.path("data", "raw")
processed_dir <- file.path("data", "processed")

dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)


# 3. Download the processed GEO Series Matrix

options(timeout = 600)

geo_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE10nnn/GSE10072/matrix/",
  "GSE10072_series_matrix.txt.gz"
)

matrix_file <- file.path(
  raw_dir,
  "GSE10072_series_matrix.txt.gz"
)

# Download only if the file is not already present
if (!file.exists(matrix_file)) {
  message("Downloading GSE10072...")

  curl::curl_download(
    url = geo_url,
    destfile = matrix_file,
    quiet = FALSE
  )
} else {
  message("GSE10072 file already exists. Skipping download.")
}


# 4. Load the GEO dataset


eset <- GEOquery::getGEO(
  filename = matrix_file,
  getGPL = FALSE
)

# Extract the main dataset components
expression_data <- Biobase::exprs(eset)
sample_data <- Biobase::pData(eset)
feature_data <- Biobase::fData(eset)


# 5. Create useful sample variables


# Classify each sample as tumor or normal tissue
sample_data$tissue_type <- ifelse(
  grepl("Tumor", sample_data$title, ignore.case = TRUE),
  "Tumor",
  "Normal"
)

sample_data$tissue_type <- factor(
  sample_data$tissue_type,
  levels = c("Normal", "Tumor")
)

# Extract the participant ID from the sample title
sample_data$participant_id <- sub(
  ".*_(GT[0-9]+)$",
  "\\1",
  sample_data$title
)

# 6. Check that the data loaded correctly


cat("\nExpression matrix dimensions:\n")
print(dim(expression_data))

cat("\nSample metadata dimensions:\n")
print(dim(sample_data))

cat("\nNumber of samples by tissue type:\n")
print(table(sample_data$tissue_type))

cat("\nFirst five samples:\n")
print(
  head(
    sample_data[, c(
      "geo_accession",
      "title",
      "tissue_type",
      "participant_id"
    )],
    5
  )
)


# 7. Save processed R objects if we want to do this!


saveRDS(
  expression_data,
  file.path(processed_dir, "GSE10072_expression_data.rds")
)

saveRDS(
  sample_data,
  file.path(processed_dir, "GSE10072_sample_data.rds")
)

saveRDS(
  feature_data,
  file.path(processed_dir, "GSE10072_feature_data.rds")
)

message(
  "\nFinished. Processed files were saved in: ",
  normalizePath(processed_dir)
)
