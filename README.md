# EMODnetBathymetry

EMODnetBathymetry is a Julia package for preparing bathymetric grids for
coastal and regional hydrodynamic models using EMODnet Bathymetry data.

The package downloads EMODnet Bathymetry Digital Terrain Model (DTM) data and
transforms it into model-ready grids through tiling, resampling, shallow-water
processing, isolated-water removal, smoothing, and export to GeoTIFF and ESRI
ASCII Grid formats.

The primary exported function and entry point is
`prepare_bathymetry(λ1, λ2, φ1, φ2; ...)`. It provides the complete
processing workflow from data retrieval to final grid generation.

`prepare_bathymetry` is the recommended high-level interface. The other
functions listed below provide lower-level utilities used by this workflow and
are primarily intended for advanced use cases.

## Features

- `prepare_bathymetry(λ1, λ2, φ1, φ2; ...)`
  - Download EMODnet bathymetry data for the requested longitude/latitude
    bounding box.
  - Resample the data to the requested output resolution using bilinear
    interpolation.
  - Clamp very shallow water depths to a shallow-water threshold and classify
    cells close to the surface as land.
  - Remove isolated inland water bodies by flood-filling from a selected ocean
    cell and converting disconnected wet cells to `land_level`.
  - Smooth the wet bathymetry in-place and write both GeoTIFF and ESRI ASCII
    Grid output files.

- `download_emodnet(λ1, λ2, φ1, φ2; outfile, connect_timeout, read_idle_timeout)`
  - Build a WCS `GetCoverage` request for the EMODnet mean bathymetry layer.
  - Stream the TIFF response directly to disk and remove partial output files
    if the download fails.

- `download_emodnet_tiled(λ1, λ2, φ1, φ2; Δλ, Δφ, outfile, workdir)`
  - Split the requested geographic domain into smaller longitude/latitude
    tiles.
  - Download each tile separately, load them as `Raster` objects, and merge
    them using `mosaic(first, tiles...)`.
  - Write the merged output and clean up intermediate tile files.

- `remove_isolated_water!(h::Array{T,2}; i_start=missing, j_start=missing, ...)`
  - Identify wet cells based on `h < water_threshold` and flood-fill from the
    selected ocean seed cell.
  - Replace wet cells not reached by the flood-fill with `land_level`.
  - Note: `j_start` follows raster row ordering and counts from north to south
    (`j = 1` is the northernmost row).

- `smooth_bathymetry!(h::Array{T,2}; land_value=0, n_iter=1)`
  - Apply repeated weighted-neighbor smoothing to wet cells only.
  - Preserve land cells (`h >= land_value`) and exclude them from the
    averaging operation.
  - Increase the center-cell weight when neighboring cells are missing or land,
    preventing smoothing across land boundaries.

- `write_asc(path::String, r::Raster)`
  - Write a 2D raster to ESRI ASCII Grid format.
  - Requires square raster cells and writes the required headers:
    `ncols`, `nrows`, `xllcorner`, `yllcorner`, `cellsize`, and `nodata_value`.

## Examples

Runnable examples are provided in the `examples/` directory. They are kept
separate from the package source code and can be executed directly.

Current examples:

- [examples/prepare_tvaren_examples.jl](examples/prepare_tvaren_examples.jl)
  — Tvären area examples. This file contains two runs: a degree-based run
  (`res = 0.000520835`) and a `:meter`-resolution run (`res = 30.0`).

- [examples/prepare_western_baltic_example.jl](examples/prepare_western_baltic_example.jl)
  — Western Baltic example.

Run an example with:

```bash
julia --project=. examples/prepare_western_baltic_example.jl
```

or run the Tvären examples:

```bash
julia --project=. examples/prepare_tvaren_examples.jl
```

Note: examples download data from EMODnet and may require significant time
and bandwidth depending on the requested domain.

## Installation and setup

Activate the project and install dependencies:

```julia
using Pkg
Pkg.instantiate()
```

This installs the packages listed in `Project.toml`.

## License

This package is distributed under the MIT License. See the
[LICENSE](LICENSE) file for details.

The short version: you're free to use, modify, and share it. If it causes
unexpected results, please don't blame the author.

## Acknowledgements

This package was developed at the Baltic Sea Centre, Stockholm University, Sweden.
