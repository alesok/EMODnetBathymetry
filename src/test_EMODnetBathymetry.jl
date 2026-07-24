
include("EMODnetBathymetry.jl")
using .EMODnetBathymetry

# Tvären area
r = prepare_bathymetry(
    9.3497,
    17.8584,
    53.8523,
    57.7458,
    res=0.00104166667, # actual cellsize
    unit=:degree, # or :degree
    λ_start=13.69,
    φ_start=54.94,
    outfile="output/sounds_degree.tif",
    workdir="output",
    land_level=NaN, # to combine with the Google map on QGIS
)

# r = prepare_bathymetry(
#     17.3814,
#     17.4784,
#     58.7261,
#     58.7965;
#     # res = 30.0, # (0.000520835, 0.0002604175),
#     res = 0.000520835,
#     unit = :degree, # or :degree
#     outfile = "tvaren_degree.tif",
#     land_level=NaN, # to combine with the Google map on QGIS
# )

println("done")
