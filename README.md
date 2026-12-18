# Spatial MCA of climate robustness in the Aa catchment

Code for the spatial multi-criteria analysis (MCA) used in:

> Marcotte, A.L., et al. Mapping climate robustness in human-impacted sandy catchments under alternative land-use futures. Manuscript in review (as of December 2026).

**Author:** Abbey L. Marcotte, Netherlands Institute of Ecology (NIOO-KNAW), Wageningen, the Netherlands
**Contact:** abbeymarcotte@gmail.com

## What the code does

The code maps relative climate-robustness scores for the Aa catchment (the Netherlands), based on landscape conditions that support water retention and drought buffering. `01_climRob_WLC.R`:

1. clips four indicator rasters to the catchment;
2. normalises the three continuous indicators to a 1–100 scale (min–max within the catchment; groundwater is flipped so that deeper groundwater scores lower);
3. assigns fixed scores to the land-use classes;
4. combines the indicators with a weighted linear combination, using 15 weighting schemes, for the present-day baseline and four 2050 land-use scenarios.

`02_climRob_sensitivity.R` then checks how much these maps depend on the weighting scheme.

## Files

| File | Description |
|---|---|
| `01_climRob_WLC.R` | Normalisation and weighted linear combination |
| `02_climRob_sensitivity.R` | Sensitivity to indicator weighting: median, MAD, correlation and clustering of the output maps |

## Requirements

- R (≥ 4.0)
- R package `terra`
- R packages `dplyr` and `corrplot` (only for `02_climRob_sensitivity.R`)

## Input data

All input data are publicly available from the original providers:

| Indicator | File name expected by the script | Source |
|---|---|---|
| Integrated soil water retention (IWR) | `whc1km_NL.tif` | BOFEK2020 soil map and profile data, Bodemdata.nl: https://bodemdata.nl/themakaarten/bodemeigenschappen/bofek |
| Soil organic matter (SOM) | `som1km_NL.tif` | BIS-4D: https://doi.org/10.4121/0c934ac6-2e95-4422-8360-d3a802766c71 |
| Mean lowest groundwater level (GLG) | `glg1km_NL.tif` | Klimaateffectatlas, 2025 release, current climate: https://www.klimaateffectatlas.nl/en/ |
| Land use, 2018 baseline (SSP0) and 2050 SSP scenarios | `ssp0_rast.tif`, `ssp1_rast.tif`, `ssp3_rast.tif`, `ssp4_rast.tif`, `ssp5_rast.tif` | Dellar et al. (2024), Dryad: https://doi.org/10.5061/dryad.sj3tx96bs |

### Preparing the input rasters

Before running the script, make sure that:

- all rasters are at **your desired spatial resolution** (resample them first, if necessary) and in the same coordinate system. The catchment boundary can be in another coordinate system - the script reprojects it.
- the land-use map is coded as 0 = urban, 1 = pasture, 2 = crops, 3 = forest, 4 = non-forested nature. If your land-use map has other classes or you want other scores, change `lulc_scores` in the script.

## How to run

1. Put the input rasters in one folder, with the file names listed above, and have a polygon shapefile of your own catchment.
2. Open `01_climRob_WLC.R` and change the three paths at the top (`input_folder`, `output_folder`, `catchment_file`).
3. Run the whole script.
4. To check the sensitivity to weighting, run `02_climRob_sensitivity.R` (see below).

To use other land-use scenarios, change the names in `scenarios`. Each name must match the start of a land-use file in the input folder (e.g. `"ssp0"` → `ssp0_rast.tif`).

## Outputs

Written to `output_folder`:

- `normalised/`: the normalised indicator maps (`norm_bofek.tif`, `norm_som.tif`, `norm_glg.tif`) and the scored land-use maps (`norm_ssp0.tif` … `norm_ssp5.tif`)
- `ssp0/`, `ssp1/`, `ssp3/`, `ssp4/`, `ssp5/`: 15 climate-robustness maps per scenario, one per weighting scheme (`w_ssp0_00.tif` … `w_ssp0_14.tif`)

The weighting schemes (00–14) are listed in the script and in Table 3 of the associated manuscript. The order of the weights is: integrated soil water retention, land use, groundwater, soil organic matter.

## Sensitivity to weighting (`02_climRob_sensitivity.R`)

This script uses the output maps of `01_climRob_WLC.R` to check how much the results depend on the weighting scheme. Set `input_folder` to the output folder of `01_climRob_WLC.R` and choose an `output_folder`. Per scenario it:

1. calculates the median and the median absolute deviation (MAD) of the 15 maps in each cell;
2. calculates the Spearman correlation between the 15 maps and clusters them (average linkage);
3. for the baseline (`ssp0`), cuts the clustering into 4 groups and picks one representative map per group (the map with the highest mean correlation with the other maps in its group).

Outputs:

- `median_mad/`: median and MAD maps per scenario, and a summary table (`median_mad_summary.csv`)
- `spearman_correlation/`: a correlation heatmap and correlation matrix per scenario
- the cluster groups and representative maps are printed in the R console

## Notes

- The analysis in 01 the manuscript was run in ArcGIS Pro (arcpy). The R scripts follow the same steps. Because cells along the catchment boundary can be clipped slightly differently, scores may differ slightly from the manuscript's maps; the spatial patterns are the same.
- Scores are relative to the catchment, because the normalisation uses the minimum and maximum values within the catchment. Scores from different catchments are therefore not directly comparable.
- About the weighting schemes in 01 code: if you want more or less than 15 variations, then you can add them or remove them accordingly.

## How to cite

Please cite the associated manuscript (details will be added once published) and this code (see "Cite this repository" on the GitHub page).
