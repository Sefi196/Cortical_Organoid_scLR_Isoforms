### readSeurat### read in oarfish count files and add them to seurat objects ###
process_oarfish_files_to_counts_matrix <- function(sample_name, resource_table_path, output_dir, input_dir,
                                                   filter_bambu_Genes = TRUE) {

  # Load required libraries
  library(Matrix)
  library(dplyr)
  library(data.table)

  # Read in the resource table (transcript_id, gene_id, gene_symbol)
  combined_data <- fread(resource_table_path)

  # Define the file paths based on the sample name
  # Construct file paths
  count_matrix_path <- file.path(input_dir, paste0(sample_name, ".count.mtx"))
  barcodes_path <- file.path(input_dir, paste0(sample_name, ".barcodes.txt"))
  features_path <- file.path(input_dir, paste0(sample_name, ".features.txt"))

  # Read the data
  counts <- readMM(count_matrix_path)
  barcodes <- readLines(barcodes_path)
  features <- read.delim(features_path, header = FALSE)

  # Transpose the matrix if needed (for Seurat compatibility)
  counts <- t(counts)

  # Set row and column names
  rownames(counts) <- features$V1
  colnames(counts) <- barcodes

  # Convert to a data frame
  counts_df <- as.data.frame(counts)

  # Add transcript_id as the first column
  counts_df$transcript_id <- rownames(counts_df)
  counts_df <- counts_df[, c(ncol(counts_df), 1:(ncol(counts_df)-1))]

  # Merge with the resource table to add gene symbols
  df_genesymbol <- counts_df %>%
    left_join(combined_data, by = "transcript_id")

  # Optionally filter out any gene_id containing "BambuGene"
  if (filter_bambu_Genes) {
    df_genesymbol <- df_genesymbol %>%
      dplyr::filter(!grepl("BambuGene", gene_id, fixed = TRUE))
  }

  # Remove the gene_id column and reorder the columns
  df_genesymbol$gene_id <- NULL
  df_genesymbol <- df_genesymbol[, c(ncol(df_genesymbol), 1:(ncol(df_genesymbol)-1))]

  # Update row names to include gene symbol instead of transcript_id
  rownames(df_genesymbol) <- paste0(df_genesymbol$transcript_id, "_", df_genesymbol$gene_symbol)
  df_genesymbol$transcript_id <- NULL
  df_genesymbol$gene_symbol <- NULL

  # Write the output to a CSV file
  output_path <- file.path(output_dir, paste0("gene_symbol_oarfish_", sample_name, "_counts.csv"))
  fwrite(df_genesymbol, output_path, row.names = TRUE)

  cat("Processed sample:", sample_name, "\nOutput saved to:", output_path, "\n")
}

