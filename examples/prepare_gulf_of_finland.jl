include("../src/EMODnetBathymetry.jl")
using .EMODnetBathymetry: prepare_bathymetry

# Gulf of Finland
prepare_bathymetry(
    22.04,
    30.234,
    58.9154,
    60.69;
    resolution=(4*0.00104166667, 2*0.00104166667), # it can be a tuple (res_x, res_y)
    unit=:degree,
    λ_start=25.7476,
    φ_start=59.9034,
    outfile="output/gof_4x2of16_arcmin.tif",
    workdir="output",
    land_level=NaN, # to combine with the Google map on QGIS
)

println("done")
