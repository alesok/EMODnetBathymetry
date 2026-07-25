include("../src/EMODnetBathymetry.jl")
using .EMODnetBathymetry

# Tvären area
prepare_bathymetry(
    17.3814,
    17.4784,
    58.7261,
    58.7965;
    resolution = 0.000520835,
    unit = :degree,
    outfile = "output/tvaren_1of32_arcmin.tif",
    land_level = NaN,
)


# Tvären area
r = prepare_bathymetry(
    17.3814,
    17.4784,
    58.7261,
    58.7965;
    resolution = 30.0,
    unit = :meter,
    outfile = "output/tvaren_30x30m.tif",
    land_level=NaN, # to combine with the Google map on QGIS
)

println("done")
