# House finch habitat suitability

This is a RasterStack containing data on habitat suitability for the
house finch in North America from 1994 to 2016. This habitat suitability
stack was generated using a species distribution model. The predictors
for the SDM were the 12 bioclimatic variables, plus an urbanization
index (proportion of each grid cell with urban land use.) The
occurrences for the SDM came from quality-checked GBIF records.

## Usage

``` r
habitat_suitability
```

## Format

A RasterStack with 17066 cells and 23 layers.

## Details

The raster has the same resolution and projection as the
[finch_region](https://viralemergence.github.io/epizootic/reference/finch_region.md).
Habitat suitability ranges from 0 to 1, with 1 being the most suitable.
