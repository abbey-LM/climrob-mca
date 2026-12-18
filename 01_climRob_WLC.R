# =============================================================================
# Spatial MCA of climate robustness in the Aa catchment: code for normalisation and weighting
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
#   Maps relative climate-robustness scores for the Aa catchment (the Netherlands)
#   using a spatial multi-criteria analysis. Four indicators (integrated soil water
#   retention, land use, mean lowest groundwater level, soil organic matter) are
#   clipped to the catchment, normalised to a 1-100 scale, and combined using 15
#   weighting schemes, for the present-day baseline (ssp0) and four 2050 SSP
#   land-use scenarios (ssp1, ssp3, ssp4, ssp5).
#
# Inputs:  1 km indicator rasters and the catchment boundary (see README for sources)
# Outputs: normalised indicator maps, and 15 climate-robustness maps per scenario
#
# Note: The original analysis was run in ArcGIS Pro (arcpy)! This R script
#   follows the same steps.
#
# Requirements: R (>= 4.0), terra package
# =============================================================================


#install.packages('terra')
library(terra)

# File paths ------------------------------------------------------------------
## change these to the locations on your own computer
input_folder   <- "path/to/1km_rasters"           # folder with the 1 km indicator and land-use rasters
output_folder  <- "path/to/output"                # results are written here (created if it does not exist)
catchment_file <- "path/to/catchment_aa_1km.shp"  # catchment boundary (here a shapefile), for clipping rasters

dir.create(output_folder, showWarnings = FALSE)
catchment <- vect(catchment_file)

# Clip and normalise -----------------------------------------------------
clip_to_catchment <- function(file) {
  r <- rast(file.path(input_folder, file))
  catch <- project(catchment, crs(r))   # put the catchment in the raster's coordinate system
  r <- crop(r, catch)
  mask(r, catch, touches = TRUE)
}

# Min-max normalisation from 1 - 100, using min and max values only within the catchment
# Groundwater (GLG) is flipped: deeper groundwater = lower score
normalise <- function(r, flip = FALSE) {
  v_min <- global(r, "min", na.rm = TRUE)[1, 1]
  v_max <- global(r, "max", na.rm = TRUE)[1, 1]
  if (flip) 1 + 99 * (v_max - r) / (v_max - v_min) # this line is for GLG
  else      1 + 99 * (r - v_min) / (v_max - v_min)
}

# Normalise the continuous indicators ---------------------------------------
norm_bofek <- normalise(clip_to_catchment("whc1km_NL.tif"))                # soil IWR
norm_som   <- normalise(clip_to_catchment("som1km_NL.tif"))                # soil organic matter
norm_glg   <- normalise(clip_to_catchment("glg1km_NL.tif"), flip = TRUE)   # groundwater

# Save the normalised maps
norm_folder <- file.path(output_folder, "normalised")
dir.create(norm_folder, showWarnings = FALSE)

writeRaster(norm_bofek, file.path(norm_folder, "norm_bofek.tif"), overwrite = TRUE)
writeRaster(norm_som,   file.path(norm_folder, "norm_som.tif"),   overwrite = TRUE)
writeRaster(norm_glg,   file.path(norm_folder, "norm_glg.tif"),   overwrite = TRUE)

# Land-use scores (original values: 0 urban, 1 pasture, 2 crops, 3 forest, 4 non-forested nature)
lulc_scores <- matrix(c(0, 15,  1, 55,  2, 25,  3, 75,  4, 85), ncol = 2, byrow = TRUE)

# Weighting schemes (order of rasters in equation: bofek, LGN, GLG, SOM) ------------------------
weights <- list(
  "00" = c(25, 25, 25, 25),
  "01" = c(55, 15, 15, 15), "02" = c(15, 55, 15, 15),
  "03" = c(15, 15, 55, 15), "04" = c(15, 15, 15, 55),
  "05" = c(40, 20, 20, 20), "06" = c(20, 40, 20, 20),
  "07" = c(20, 20, 40, 20), "08" = c(20, 20, 20, 40),
  "09" = c(10, 30, 30, 30), "10" = c(30, 10, 30, 30),
  "11" = c(30, 30, 10, 30), "12" = c(30, 30, 30, 10),
  "13" = c(40, 40, 10, 10), "14" = c(10, 10, 40, 40)
)

# MCA: loop over the baseline (ssp0) and the four SSP land-use maps ------------------
  # Scenario names: each must match the start of a land-use file in input_folder,
  # e.g. "ssp0" -> ssp0_rast.tif (2018 baseline), "ssp1" -> ssp1_rast.tif (2050 SSP1), etc.
scenarios <- c("ssp0", "ssp1", "ssp3", "ssp4", "ssp5")

for (ssp in scenarios) {
  lgn <- classify(clip_to_catchment(paste0(ssp, "_rast.tif")), lulc_scores, others = NA)
  lgn <- project(lgn, norm_bofek, method = "near")   # align to the same grid as the other indicators
  writeRaster(lgn, file.path(norm_folder, paste0("norm_", ssp, ".tif")), overwrite = TRUE)
  
  ssp_folder <- file.path(output_folder, ssp)
  dir.create(ssp_folder, showWarnings = FALSE)
  
  for (num in names(weights)) {
    w <- weights[[num]]
    result <- (norm_bofek * w[1] + lgn * w[2] + norm_glg * w[3] + norm_som * w[4]) / 100
    writeRaster(result, file.path(ssp_folder, paste0("w_", ssp, "_", num, ".tif")), overwrite = TRUE)
  }
  cat("Finished", ssp, "\n")
}


#frog