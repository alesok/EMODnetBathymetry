# EMODnetBathymetry

Small Julia utilities to download and prepare EMODnet bathymetry as GeoTIFF
and ESRI ASCII Grid files.

## What it provides

- `prepare_bathymetry(λ1, λ2, φ1, φ2; ...)`
  - Download tiled EMODnet coverage, resample, clamp shallow depths, remove
    isolated inland water bodies, smooth, and write GeoTIFF + `.asc`.
- `download_emodnet(...)`, `download_emodnet_tiled(...)`
  - Low-level WCS `GetCoverage` downloader and a tiled downloader+merge.
- `remove_isolated_water!(h; ...)`
  - Flood-fill from a starting ocean cell and set disconnected wet regions to
    a land value (in-place). Note: `j_start` (the Y index) is in raster row
    order and runs north → south (`j = 1` is the northernmost row).
- `smooth_bathymetry!(h; ...)` — in-place Tukey-style smoothing that preserves
  land cells.
- `write_asc(path, r::Raster)` — write an ESRI ASCII Grid from a `Raster`.

## Examples

There are runnable examples under the `examples/` directory. They are kept
separate from the package source, so they can be executed directly. Current
examples:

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

Note: examples download data from EMODnet and may take time or bandwidth.

## Install and setup

Activate the project and install dependencies:

```julia
using Pkg
Pkg.instantiate()
```

This installs the packages listed in `Project.toml`.

## Contact

Author: Alexander Sokolov <alexander.sokolov@su.se>

