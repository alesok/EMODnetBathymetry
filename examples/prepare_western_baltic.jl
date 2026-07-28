include("../src/EMODnetBathymetry.jl")
using .EMODnetBathymetry

# Western Baltic
#=
prepare_bathymetry(
    9.3497,
    17.8584,
    53.8523,
    57.7458;
    resolution=0.00104166667, # actual cellsize of EMODnet bathymetry
    unit=:degree,
    λ_start=13.69,
    φ_start=54.94,
    outfile="output/western_baltic_1of16_arcmin.tif",
    workdir="output",
    land_level=NaN, # to combine with the Google map on QGIS
)
=#

prepare_bathymetry(
    9.3497,
    17.8584,
    53.8523,
    57.7458;
    resolution=(4*0.00104166667, 2*0.00104166667), # it can be a tuple (res_x, res_y)
    unit=:degree,
    λ_start=13.69,
    φ_start=54.94,
    land_boxes=[((15.8879, 56.1611), (17.8584, 57.7458)),],
    outfile="output/western_baltic_4x2of16_arcmin.tif",
    workdir="output",
    land_level=NaN, # to combine with the Google map on QGIS
)

println("done")
