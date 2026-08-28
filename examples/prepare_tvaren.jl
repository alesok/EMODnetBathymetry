include("../src/EMODnetBathymetry.jl")
using .EMODnetBathymetry
# Tvären area
prepare_bathymetry(
    17.3814,
    17.4784,
    58.7261,
    58.7965;
    resolution=(native_cellsize/2, native_cellsize/4), 
    λ_start=17.42,
    φ_start=58.77,
    unit=:degree,
    outfile="output/tvaren_2x1of32_arcmin_99.tif",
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
