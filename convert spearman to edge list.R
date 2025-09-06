library(dplyr)
library(tidyr)

# Step 1: Convert correlation matrix to data frame
spearman_corr_df <- as.data.frame(spearman_corr)
spearman_corr_df$Gene1 <- rownames(spearman_corr_df)

# Step 2: Pivot to long format (edge list)
edge_list <- spearman_corr_df %>%
  pivot_longer(-Gene1, names_to = "Gene2", values_to = "Correlation") %>%
  filter(Gene1 != Gene2)  # remove self-correlations

# Step 3: Optional: filter by correlation threshold
threshold <- 0.6
edge_list_filtered <- edge_list %>%
  filter(abs(Correlation) >= threshold)

# Step 4: Save to CSV
write_csv(edge_list_filtered, "plant-path-hyp-spearman-edge-list.csv")
