# EMODnetBathymetry

A small Julia module for downloading and preparing EMODnet bathymetry data as GeoTIFF and ESRI .asc format.

## Overview

The module exports:

- `prepare_bathymetry(λ1, λ2, φ1, φ2; outfile, res, h_min, smooth_iter, land_level)`
  - Downloads EMODnet bathymetry for a longitude/latitude bounding box.
  - Resamples and normalizes shallow depths.
  - Removes isolated inland water bodies.
  - Smooths the bathymetry and writes the final GeoTIFF to `outfile`.

- `download_emodnet(λ1, λ2, φ1, φ2; outfile, connect_timeout, read_idle_timeout)`
  - Downloads a WCS `GetCoverage` result from EMODnet for the requested bounding box.
  - Writes the raw TIFF to `outfile` and removes partial output on failure.

- `download_emodnet_tiled(λ1, λ2, φ1, φ2; Δλ, Δφ, outfile, workdir)`
  - Downloads the requested box in tiles and merges them into a single GeoTIFF.

- `remove_isolated_water!(h::Array{T,2}; i_start=missing, j_start=missing)`
  - Flood-fills from a starting ocean cell and converts disconnected wet regions to land.
  - Wet cells are defined by `h < -0.01`.

- `smooth_bathymetry!(h::Array{T,2}; land_value=0, n_iter=1)`
  - Applies an in-place smoothing filter to wet bathymetry cells.
  - Preserves land cells by excluding values `>= land_value`.

- `write_asc(outfile, raster)`
  - Writes an ASCII grid copy of a raster.

## Example

```julia
using EMODnetBathymetry

prepare_bathymetry(
    17.3814,
    17.4784,
    58.7261,
    58.7965;
    outfile = "tvaren_ready.tif",
    res = (0.000520835, 0.0002604175),
    h_min = -1.0,
    smooth_iter = 5,
    land_level = 0.0,
)
```

## Notes

- The module depends on `HTTP`, `Rasters`, and `ArchGDAL`.
- `ArchGDAL` must be imported to satisfy `Rasters` backend requirements.
- `prepare_bathymetry` writes the final raster to disk and returns `nothing`.
- `download_emodnet` uses a safe file stream and removes partial output on failure.

## Installing dependencies

Use Julia's package manager in the project environment:

```julia
using Pkg
Pkg.instantiate()
```

This will install the dependencies listed in `Project.toml`.

## License

No license is specified in this repository. Add a license file if you want to make reuse terms explicit.
