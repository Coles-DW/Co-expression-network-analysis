library(readr)

# Step 1: Read normalized counts
normalized_counts <- read_csv("plant-path-hyp-network-normalized.csv")

# Step 2: Extract only numeric count matrix (exclude gene names)
gene_names <- normalized_counts[[1]]
counts_matrix <- as.matrix(normalized_counts[,-1])

# Step 3: Compute Spearman correlations, ignoring NAs
spearman_corr <- cor(counts_matrix, method = "spearman", use = "pairwise.complete.obs")

# Step 4: Optional - convert to data frame with gene names
spearman_corr_df <- as.data.frame(spearman_corr)
rownames(spearman_corr_df) <- gene_names
colnames(spearman_corr_df) <- gene_names

# Step 5: Save to CSV
write_csv(spearman_corr_df, "plant-path-hyp-spearman-correlation.csv")
