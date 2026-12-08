include("../src/EMODnetBathymetry.jl")
using .EMODnetBathymetry

λ1, λ2 = 17.3814, 17.4784
φ1, φ2 = 58.7261, 58.7965
Nx, Ny = 256, 256
Δλ = (λ2 - λ1) / Nx
Δφ = (φ2 - φ1) / Ny


# Tvären area
prepare_bathymetry(
    17.3814,
    17.4784,
    58.7261,
    58.7965;
    resolution=(Δλ, Δφ),
    λ_start=17.42,
    φ_start=58.77,
    unit=:degree,
    outfile="output/tvaren_256x256_arcmin_99.tif",
    land_level=99.0,
)

# Tvären area
prepare_bathymetry(
    17.3814,
    17.4784,
    58.7261,
    58.7965;
    resolution=(native_cellsize/4, native_cellsize/8), # resolution can be a one number or tuple(x_res, y_res)
    λ_start=17.42,
    φ_start=58.77,
    unit=:degree,
    outfile="output/tvaren_15m_latlon_99.tif",
    land_level=99.0,
)

# Tvären area
prepare_bathymetry(
    17.3814,
    17.4784,
    58.7261,
    58.7965;
    resolution=(native_cellsize/2, native_cellsize/4), # resolution can be a one number or tuple(x_res, y_res)
    λ_start=17.42,
    φ_start=58.77,
    unit=:degree,
    outfile="output/tvaren_2x1of64_arcmin_99.tif",
    land_level=99.0,
)

# Tvären area
prepare_bathymetry(
    17.3814,
    17.4784,
    58.7261,
    58.7965;
    resolution=30.0,
    λ_start=17.42,
    φ_start=58.77,
    unit=:meter,
    outfile="output/tvaren_30x30m.tif",
    land_level=NaN, # to combine with the Google map on QGIS
)

println("done")
