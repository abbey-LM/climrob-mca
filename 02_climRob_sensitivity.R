# =============================================================================
# Spatial MCA of climate robustness in the Aa catchment: code for sensitivity to weighting
#
# Author:      Abbey L. Marcotte
# Affiliation: Netherlands Institute of Ecology (NIOO-KNAW), Wageningen, the Netherlands
# Contact:     abbeymarcotte@gmail.com
# Date:        December 2026
#
# Associated manuscript:
#   Marcotte, A.L., et al. Mapping climate robustness in human-impacted sandy
#   catchments under alternative land-use futures. (in review, as of Dec. 2026)
#
# Description:
#   Checks how much the climate-robustness maps depend on the weighting scheme.
#   For each scenario, the 15 maps from 01_climRob_WLC.R are used to calculate
#   the median and median absolute deviation (MAD) per cell, and the Spearman
#   correlation between maps. The maps are then clustered, and for the baseline
#   (ssp0) one representative map is picked per cluster.
#
# Inputs:  the 15 climate-robustness maps produced per scenario from 01_climRob_WLC.R
# Outputs: median and MAD maps, a summary table, correlation heatmaps and
#          matrices, and the representative maps (printed in the console)
#
# Requirements: R (>= 4.0), terra, dplyr and corrplot packages
# =============================================================================


library(terra)
library(dplyr)
library(corrplot)

# PATHS #####################
input_folder  <- "path/to/output"            # these are your outputs (the output folder of 01_climRob_WLC.R)
output_folder <- "path/to/sensitivity_output"

dir.create(output_folder, showWarnings = FALSE)

scenarios <- c("ssp0", "ssp1", "ssp3", "ssp4", "ssp5")



# LOAD MAPS #####################
# Function to load the 15 maps of one scenario as one stack
load_ssp_stack <- function(in_path, ssp_name) {
  files <- list.files(
    path = in_path,
    pattern = paste0("^w_", ssp_name, "_(0[0-9]|1[0-4])\\.tif$"),
    full.names = TRUE
  )
  if (length(files) == 0) stop(paste("No files found for", ssp_name))
  r <- rast(files)
  names(r) <- gsub(paste0("^w_", ssp_name, "_|\\.tif$"), "", basename(files))
  r
}

stacks <- list()
for (ssp in scenarios) {
  stacks[[ssp]] <- load_ssp_stack(file.path(input_folder, ssp), ssp)
}

# Resample all stacks to the first scenario (baseline)
for (ssp in scenarios[-1]) {
  stacks[[ssp]] <- resample(stacks[[ssp]], stacks[[1]], method = "bilinear")
}


# MEDIAN AND MAD #####################
# Function to calculate median and MAD (median absolute deviation) per cell
calculate_median_mad <- function(stack) {
  median_map <- app(stack, median, na.rm = TRUE)
  mad_map    <- app(stack, mad, na.rm = TRUE)
  return(list(median = median_map, mad = mad_map))
}

# Function to extract summary statistics
extract_stats <- function(ssp_stats, ssp_name) {
  data.frame(
    SSP = ssp_name,
    Median_Min = min(values(ssp_stats$median), na.rm = TRUE),
    Median_Max = max(values(ssp_stats$median), na.rm = TRUE),
    Median_Avg = mean(values(ssp_stats$median), na.rm = TRUE),
    MAD_Avg = mean(values(ssp_stats$mad), na.rm = TRUE),
    MAD_Max = max(values(ssp_stats$mad), na.rm = TRUE)
  )
}

median_mad_folder <- file.path(output_folder, "median_mad")
dir.create(median_mad_folder, showWarnings = FALSE)

stats_table <- data.frame()

for (ssp in scenarios) {
  ssp_stats <- calculate_median_mad(stacks[[ssp]])
  writeRaster(ssp_stats$median, file.path(median_mad_folder, paste0(ssp, "_median.tif")), overwrite = TRUE)
  writeRaster(ssp_stats$mad,    file.path(median_mad_folder, paste0(ssp, "_mad.tif")),    overwrite = TRUE)
  stats_table <- bind_rows(stats_table, extract_stats(ssp_stats, ssp))
}

print(stats_table)
write.csv(stats_table, file.path(median_mad_folder, "median_mad_summary.csv"), row.names = FALSE)


# SPEARMAN CORRELATION + CLUSTERING #####################
run_correlation_analysis <- function(stack, ssp_name, output_dir) {

  # 1. Extract raster values and remove NA rows
  values_mat <- values(stack, mat = TRUE)
  values_mat <- na.omit(values_mat)

  # 2. Spearman correlation matrix
  cor_matrix <- cor(values_mat, method = "spearman")
  print(round(cor_matrix, 2))

  # 3. Hierarchical clustering
  cor_dist <- as.dist(1 - cor_matrix)
  hc <- hclust(cor_dist, method = "average")

  # 4. Save heatmap
  png(
    filename = file.path(output_dir, paste0(ssp_name, "_spearman_heatmap.png")),
    width = 2200, height = 1800, res = 300
  )
  corrplot(
    cor_matrix,
    method = "color",
    type = "upper",
    order = "hclust",
    hclust.method = "average",
    tl.cex = 0.7,
    tl.col = "black",
    addrect = 4,
    diag = FALSE
  )
  dev.off()

  # 5. Save correlation matrix
  write.csv(round(cor_matrix, 3), file.path(output_dir, paste0(ssp_name, "_spearman_matrix.csv")))

  return(list(correlation_matrix = cor_matrix, clustering = hc))
}

cor_folder <- file.path(output_folder, "spearman_correlation")
dir.create(cor_folder, showWarnings = FALSE)

cor_results <- list()
for (ssp in scenarios) {
  cor_results[[ssp]] <- run_correlation_analysis(stacks[[ssp]], ssp, cor_folder)
}


# CLUSTER REPRESENTATIVES (baseline SSP - NOT future scenarios) #####################
# Cut the dendrogram into 4 groups and pick, per group, the map with the
# highest mean correlation with the other maps in that group (this is the k)
k <- 4
cor_mat <- cor_results[["ssp0"]]$correlation_matrix
groups  <- cutree(cor_results[["ssp0"]]$clustering, k = k)
print(groups)

plot(cor_results[["ssp0"]]$clustering, main = "ssp0 - Hierarchical clustering", xlab = "", sub = "")
rect.hclust(cor_results[["ssp0"]]$clustering, k = k, border = 2:5)

representatives <- character(k)
names(representatives) <- paste0("group_", 1:k)

for (g in 1:k) {
  idx <- which(groups == g)
  if (length(idx) == 1) {
    representatives[g] <- names(stacks[["ssp0"]])[idx]
  } else {
    mats <- cor_mat[idx, idx]
    diag(mats) <- NA
    score <- colMeans(mats, na.rm = TRUE)
    best <- idx[which.max(score)]
    representatives[g] <- names(stacks[["ssp0"]])[best]
  }
}

print(representatives)

#round(cor_mat[representatives, representatives], 2)



#frog