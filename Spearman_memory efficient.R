library(readr)
library(dplyr)
library(future.apply)
library(progressr)

# Step 1: Read file
df <- read_csv("plant-path-hyp-network-normalized.csv")
genes <- df$Gene
mat <- as.matrix(df[,-1])  # numeric matrix only

threshold <- 0.6
n_genes <- nrow(mat)

# Step 2: Set up parallel plan
library(future)
n_cores <- parallel::detectCores() - 1
plan(multisession, workers = n_cores)

# Step 3: Enable progress reporting
handlers(global = TRUE)
handlers("txtprogressbar")  # simple text progress bar in console

# Step 4: Function to compute edges for a single gene i
compute_edges <- function(i) {
  g1 <- mat[i, ]
  edges_i <- list()
  
  for(j in (i+1):n_genes) {
    g2 <- mat[j, ]
    
    overlap_idx <- !is.na(g1) & !is.na(g2)
    n_overlap <- sum(overlap_idx)
    
    if(n_overlap > 0) {
      cor_val <- suppressWarnings(cor(g1[overlap_idx], g2[overlap_idx], method = "spearman"))
      
      if(!is.na(cor_val) && abs(cor_val) >= threshold) {
        edges_i[[length(edges_i) + 1]] <- data.frame(
          Gene1 = genes[i],
          Gene2 = genes[j],
          Correlation = cor_val,
          Sign = ifelse(cor_val > 0, "Positive", "Negative"),
          n_overlap = n_overlap,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  
  if(length(edges_i) > 0) do.call(rbind, edges_i) else NULL
}

# Step 5: Run in parallel with progress bar
edge_list <- progressr::with_progress({
  p <- progressor(along = 1:(n_genes-1))
  future_lapply(1:(n_genes-1), function(i) {
    p()  # update progress bar
    compute_edges(i)
  }, future.seed = TRUE)
})

# Step 6: Combine all edges
edge_list_df <- do.call(rbind, edge_list)

# Step 7: Save edge list
write_csv(edge_list_df, "spearman_edge_list_thresholded_0.6_parallel_windows_with_progress.csv")
