using Test

# Load the package source so tests work in a local checkout
include("../src/EMODnetBathymetry.jl")
using .EMODnetBathymetry

@testset "EMODnetBathymetry API" begin
    @test isa(prepare_bathymetry, Function)
    @test isa(download_emodnet, Function)
    @test isa(remove_isolated_water!, Function)
    @test isa(smooth_bathymetry!, Function)
    @test isa(write_asc, Function)
end
