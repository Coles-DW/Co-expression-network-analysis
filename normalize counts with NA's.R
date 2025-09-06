library(readr)

# Step 1: Read CSV
counts <- read_csv("plant-path-hyp-network-filtered.csv")

# Assume first column is gene names
gene_names <- counts[[1]]
counts_matrix <- as.matrix(counts[,-1])

# Step 2: Normalization function (zeros included, NAs ignored)
normalize_counts_with_NA <- function(counts) {
  counts <- as.matrix(counts)
  
  # Geometric mean per gene, ignore NAs but include zeros
  geom_mean <- apply(counts, 1, function(x) {
    if(all(is.na(x))) return(NA)
    exp(mean(log(x[!is.na(x)])))  # zeros included
  })
  
  # Size factors per sample, ignore NAs
  size_factors <- apply(counts, 2, function(col) {
    ratios <- col / geom_mean
    median(ratios[!is.na(ratios)], na.rm = TRUE)
  })
  
  # Normalize counts
  normalized <- sweep(counts, 2, size_factors, FUN = "/")
  
  return(normalized)
}

# Step 3: Apply normalization
normalized_matrix <- normalize_counts_with_NA(counts_matrix)

# Step 4: Add gene names back
normalized_counts <- data.frame(Gene = gene_names, normalized_matrix)

# Step 5: Save to CSV
write_csv(normalized_counts, "plant-path-hyp-network-normalized.csv")
