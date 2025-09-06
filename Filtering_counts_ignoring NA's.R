install.packages("usethis")
expdata <- read.csv("plant-path-hyp-network.csv")
str(expdata)

# Build the matrix
mat <- as.matrix(expdata[, -1])
rownames(mat) <- expdata[, 1]
str(mat)

# Step 1: Zero out counts less than 10, but ignore NAs
mat[mat < 10 & !is.na(mat)] <- 0

# Step 2: Convert positives to 1, still ignoring NAs
mat[mat > 0 & !is.na(mat)] <- 1

# Now counts remain accurate even if some values were NA
sum(rowSums(mat, na.rm = TRUE) >= 1)
sum(rowSums(mat, na.rm = TRUE) >= 3)

# Filter rows based on threshold logic
expdata.fil <- expdata[rowSums(mat, na.rm = TRUE) >= 1, ]

# Output filtered dataset
write.csv(expdata.fil, "plant-path-hyp-network-filtered.csv", row.names = FALSE)
write.table(expdata.fil, "filteredcounts1.csv", row.names = FALSE, sep = ";")
