module EMODnetBathymetry

import HTTP
import ArchGDAL
import Rasters
using Rasters: Raster
using Printf: @printf

export prepare_bathymetry, native_cellsize,
    download_emodnet, remove_isolated_water!, smooth_bathymetry!, write_asc

const native_cellsize = 0.00104166667 # 1/16 arc_minute
"""
Download EMODnet Bathymetry for a rectangular lon/lat box as a tiff file.

Arguments:
    λ1, λ2  - longitude limits (degrees east)
    φ1, φ2  - latitude limits (degrees north)

Keyword arguments:
    outfile           - output .tif filename
    connect_timeout   - timeout for connection establishment (seconds)
    read_idle_timeout - timeout for idle read operations (seconds)
"""
function _download_emodnet(
    λ1::Real,
    λ2::Real,
    φ1::Real,
    φ2::Real;
    outfile = "bathymetry.tif",
    connect_timeout = 300,
    read_idle_timeout = 300,
)
    base = "https://ows.emodnet-bathymetry.eu/wcs"

    params = [
        "service=WCS",
        "version=2.0.1",
        "request=GetCoverage",
        "coverageId=emodnet__mean",
        "subset=Long($λ1,$λ2)",
        "subset=Lat($φ1,$φ2)",
        "format=image/tiff",
    ]
    url = base * "?" * join(params, "&")

    try
        open(outfile, "w") do io
            response = HTTP.get(
                url;
                connect_timeout = connect_timeout,     # allow up to 2 minutes to establish connection
                read_idle_timeout = read_idle_timeout, # allow up to 5 minutes to receive the response
                response_stream = io,
            )

            if response.status != 200
                error("Request failed: HTTP $(response.status)")
            end
        end
    catch err
        isfile(outfile) && rm(outfile)
        rethrow(err)
    end
    return outfile
end

"""
    download_emodnet(λ1, λ2, φ1, φ2; Δλ=2.0, Δφ=2.0, outfile="bathymetry.tif", workdir=mktempdir())

Download EMODnet bathymetry data over a rectangular geographic region by splitting
requests into tiles and merging the results.

Arguments:
    λ1, λ2 - longitude bounds of the requested region.
    φ1, φ2 - latitude bounds of the requested region.

Keyword arguments:
    Δλ - tile width in degrees of longitude.
    Δφ - tile height in degrees of latitude.
    outfile - output filename for the merged GeoTIFF.
    workdir - temporary directory used to store intermediate tiles.

The function downloads tiled bathymetry coverage for each subregion, merges the
tiles into a single raster, writes the merged result to `outfile`, and removes
temporary tile files.
"""
function download_emodnet(
    λ1::Real,
    λ2::Real,
    φ1::Real,
    φ2::Real;
    Δλ = 2.0,
    Δφ = 2.0,
    outfile = "bathymetry.tif",
    workdir = mktempdir(),
)
    λ_edges = collect(λ1:Δλ:λ2)
    φ_edges = collect(φ1:Δφ:φ2)
    # make sure final edge reaches the boundary
    λ_edges[end] != λ2 && push!(λ_edges, λ2)
    φ_edges[end] != φ2 && push!(φ_edges, φ2)

    tiles = Raster[]
    tile_files = String[]
    for i in eachindex(λ_edges[1:(end-1)]), j in eachindex(φ_edges[1:(end-1)])
        filename = joinpath(workdir, "tile_$(i)_$(j).tif")
        _download_emodnet(
            λ_edges[i],
            λ_edges[i+1],
            φ_edges[j],
            φ_edges[j+1];
            outfile = filename,
        )
        push!(tile_files, filename)
        push!(tiles, Raster(filename))
    end
    merged = Rasters.mosaic(first, tiles...)
    Rasters.write(outfile, merged)
    # Remove temporary tile files
    for f in tile_files
        isfile(f) && rm(f)
    end
    return nothing
end

"""
    remove_isolated_water!(h::Array{T,2}; i_start=missing, j_start=missing, 
                           water_threshold=-0.01, land_level=0.0) where {T<:Real}

Performs a flood-fill starting from a specified ocean cell and converts any wet
cells not connected to the main basin into land. Isolated inland water bodies
are filled by setting their values to the land level. Wet cells are
considered those with h < water_threshold, and land cells those with h >= water_threshold.

This function modifies `h` in-place.

Arguments:
    h - 2D array of bathymetry (depth/elevation) values to be processed. The
        array is modified in-place: isolated wet cells will be set to
        `land_level`.

Keyword arguments:
    i_start, j_start - optional starting indices for the main ocean basin. If missing,
        defaults to the center of `h`.
        Note: the Y index `j_start` follows the raster row order and is directed
        from north to south (i.e. `j = 1` corresponds to the northernmost row).
    water_threshold - threshold for determining wet cells.
    land_level - value to assign to isolated water bodies.
"""
function remove_isolated_water!(
    h::Array{T,2},
    i_start = missing,
    j_start = missing;
    water_threshold = -0.01,
    land_level = 0.0,
) where {T<:Real}
    UNVISITED = Int8(-1)
    DRY = Int8(0)
    WET = Int8(1)

    nx, ny = size(h)
    i_start = coalesce(i_start, nx ÷ 2 + 1)
    j_start = coalesce(j_start, ny ÷ 2 + 1)

    # Bounds check
    if !(1 ≤ i_start ≤ nx && 1 ≤ j_start ≤ ny)
        error("Starting indices out of bounds")
    end

    # Check that starting point is actually wet
    if h[i_start, j_start] >= water_threshold
        error(
            "Starting cell (i=$i_start, j=$j_start) is not wet! " *
            "h = $(h[i_start, j_start]). Please choose a cell in the main ocean basin.",
        )
    end

    mask = fill(UNVISITED, nx, ny)
    # Iterative flood-fill (stack-based)
    stack = [(i_start, j_start)]
    mask[i_start, j_start] = WET

    directions = [(0, 1), (0, -1), (1, 0), (-1, 0)]
    while !isempty(stack)
        i, j = pop!(stack)
        if mask[i, j] == WET
            for (di, dj) in directions
                ni, nj = i + di, j + dj
                if 1 <= ni <= nx && 1 <= nj <= ny && mask[ni, nj] == UNVISITED
                    if h[ni, nj] < water_threshold
                        mask[ni, nj] = WET
                        push!(stack, (ni, nj))
                    else
                        mask[ni, nj] = DRY
                    end
                end
            end
        end
    end

    # Set isolated water bodies to land
    h[mask .!= WET] .= land_level
    return nothing
end

"""
        smooth_bathymetry!(h::Array{T,2}; land_value::Real=0, n_iter::Int=1) where {T<:Real}

Apply a Tukey (weighted neighbor) smoothing filter to the bathymetry array `h` in-place.

Arguments
- h: 2D array of numeric bathymetry values. Wet cells are those with h < land_value.
- land_value: threshold value considered as land. Cells with h >= land_value are left unchanged.
- n_iter: number of smoothing iterations to perform.

Behavior
- For each wet cell, the filter combines the centre value with available cardinal and diagonal
    neighbors using fixed weights. Missing (land or out-of-bounds) neighbours increase the
    centre weight so that land is not averaged into wet cells.

The operation is done in-place on `h`.
"""
function smooth_bathymetry!(
    h::Array{T,2};
    land_value::Real = 0,
    n_iter::Int = 1,
) where {T<:Real}
    nx, ny = size(h)
    # Four cardinal neighbours and four diagonal neighbours
    cardinal = ((-1, 0), (1, 0), (0, -1), (0, 1))
    diagonal = ((-1, -1), (-1, 1), (1, -1), (1, 1))

    wc = T(0.13)   # cardinal weight
    wd = T(0.05)   # diagonal weight
    w0 = T(0.28)   # centre weight
    h_temp = copy(h)
    for iter = 1:n_iter
        for i = 2:(nx-1), j = 2:(ny-1)
            if h[i, j] < land_value
                sum_card, sum_diag = zero(T), zero(T)
                ncard, ndiag = 0, 0
                # Cardinal neighbours
                for (di, dj) in cardinal
                    val = h[i+di, j+dj]
                    if val < land_value
                        sum_card += val
                        ncard += 1
                    end
                end
                # Diagonal neighbours
                for (di, dj) in diagonal
                    val = h[i+di, j+dj]
                    if val < land_value
                        sum_diag += val
                        ndiag += 1
                    end
                end
                # Missing neighbours increase the centre weight
                center_weight = w0 + wc * (4 - ncard) + wd * (4 - ndiag)
                h_temp[i, j] = center_weight * h[i, j] + wc * sum_card + wd * sum_diag
            end
        end
        copyto!(h, h_temp)
    end
    return nothing
end

# One LandBox is two points SW and NE ((λ_sw, φ_sw), (λ_ne, φ_ne))
const LandBox = Tuple{Tuple{<:Real,<:Real},Tuple{<:Real,<:Real}}

"""
Prepare EMODnet bathymetry for a rectangular lon/lat box and write the
processed raster to a GeoTIFF and ESRI ASCII Grid file.

Arguments:
    λ1, λ2 - longitude limits (degrees east)
    φ1, φ2 - latitude limits (degrees north)

Keyword arguments:
    outfile     - output GeoTIFF filename for the prepared bathymetry
    resolution  - output resolution in projection units (degrees for :degree,
                  meters for :meter)
    unit        - output coordinate units, either :degree or :meter
    h_min       - shallow-water depth clamp threshold. Values shallower than h_min/2
                  are set to land_level, and values between h_min and h_min/2 are set to h_min.
    λ_start     - optional longitude start coordinate for isolated water removal
    φ_start     - optional latitude start coordinate for isolated water removal
    land_boxes::AbstractVector{<:LandBox} - an array of tuple of two tuples with coordinates of SW and NE corners 
                  [((λ_sw, φ_sw),(λ_ne, φ_ne)),] to describe rectangular areas which should be considered as land
    smooth_iter - number of smoothing iterations
    water_threshold - threshold for determining wet cells.
    land_level  - value to assign to land areas (areas above water_threshold)
    workdir     - working directory for temporary files.
"""
function prepare_bathymetry(
    λ1::Real,
    λ2::Real,
    φ1::Real,
    φ2::Real;
    outfile::String = "bathymetry.tif",
    resolution::Union{Real,Tuple{Real,Real}} = native_cellsize,
    unit::Symbol = :degree, # or :meter
    h_min::Real = -1.0,
    λ_start::Real = missing,
    φ_start::Real = missing,
    land_boxes::AbstractVector{<:LandBox} = LandBox[],
    smooth_iter::Int = 5,
    water_threshold::Real = -0.01,
    land_level::Real = 0.0,
    workdir = missing,
)
    (λ1 >= λ2) && error("λ1 must be less than λ2")
    (φ1 >= φ2) && error("φ1 must be less than φ2")
    λ_start !== missing &&
        !(λ1 < λ_start < λ2) &&
        error("λ_start must lie between λ1 and λ2")
    φ_start !== missing &&
        !(φ1 < φ_start < φ2) &&
        error("φ_start must lie between φ1 and φ2")

    cleanup_workdir = false
    if workdir === missing
        workdir = mktempdir()
        cleanup_workdir = true
    end
    source_crs = Rasters.EPSG(4326) # WGS 84
    # 3035 - Lambert Azimuthal Equal Area (LAEA) for :meter
    raster_crs = unit == :meter ? Rasters.EPSG(3035) : Rasters.EPSG(4326)

    tmpfile = tempname() * ".tif"
    try
        download_emodnet(λ1, λ2, φ1, φ2; workdir = workdir, outfile = tmpfile)
        Rasters.checkmem!(false)
        r = Raster(tmpfile; missingval = land_level)

        kwargs = (res = resolution, method = :bilinear)
        if unit == :meter
            kwargs = (; kwargs..., crs = raster_crs)
        end
        r = Rasters.resample(r; kwargs...)

        r.data[r.data .> h_min/2] .= land_level
        r.data[(h_min .< r.data) .& (r.data .<= h_min/2)] .= h_min

        x_coord = Rasters.lookup(r, Rasters.X)
        y_coord = Rasters.lookup(r, Rasters.Y)

        function get_indexes(λ, φ)
            if λ !== missing && φ !== missing
                # Reproject WGS 84 coordinates to the coordinate system of the raster
                y, x = ArchGDAL.reproject((φ, λ), source_crs, raster_crs; order = :compliant)
                i = argmin(abs.(x_coord .- x))
                j = argmin(abs.(y_coord .- y))
            else
                i, j = missing, missing
            end
            return i, j
        end

        for (sw, ne) in land_boxes
            i1, j1 = get_indexes(sw...)
            i2, j2 = get_indexes(ne...)
            i1, i2 = min(i1, i2), max(i1, i2)
            j1, j2 = min(j1, j2), max(j1, j2)
            r.data[i1:i2, j1:j2] .= land_level
        end

        remove_isolated_water!(r.data, get_indexes(λ_start, φ_start)...)

        smooth_bathymetry!(r.data; n_iter = smooth_iter)

        r.data[r.data .> water_threshold] .= land_level

        isfile(outfile) && rm(outfile)
        Rasters.write(outfile, r)
        base, ext = splitext(outfile)
        write_asc(base * ".asc", r)
    finally
        isfile(tmpfile) && rm(tmpfile)
        cleanup_workdir && rm(workdir)
    end
    return nothing
end

"""
    write_asc(path::String, r::Raster)

Write a 2D `Raster` to an ESRI ASCII Grid file.

Arguments:
- `path`: output `.asc` filename
- `r`: 2D raster object

All grid metadata is derived from the raster.
"""
function write_asc(path::String, r::Raster)
    data = r.data
    nx, ny = size(data)
    xcoord = Rasters.lookup(r, Rasters.X)
    ycoord = Rasters.lookup(r, Rasters.Y)
    dx = xcoord[2] - xcoord[1]
    dy = ycoord[ny-1] - ycoord[ny]
    cellsize = dx
    xcellsize = dx
    ycellsize = dy
    xllcorner = xcoord[1]
    yllcorner = ycoord[ny]
    is_square = isapprox(dx, dy; atol = 1.0e-8)

    nodata_value = hasproperty(r, :missingval) ? getfield(r, :missingval) : 0.0
    nodata_value = isnan(nodata_value) ? 0.0 : nodata_value

    if !is_square
        println("Warning. Raster cell is not a square to write ESRI ASCII Grid,")
        println("so data will be written as txt file with xcellsize and ycellsize")
        base, ext = splitext(path)
        path = base * ".txt"
    end
    open(path, "w") do f
        println(f, "ncols ", nx)
        println(f, "nrows ", ny)
        println(f, "xllcorner ", xllcorner)
        println(f, "yllcorner ", yllcorner)
        if is_square
            println(f, "cellsize ", cellsize)
        else
            println(f, "xcellsize ", xcellsize)
            println(f, "ycellsize ", ycellsize)
        end
        println(f, "nodata_value ", nodata_value)

        for j = 1:ny # Y[1] is a nothern edge of the raster
            for i = 1:nx
                v = data[i, j]
                if isnan(v)
                    @printf(f, "%8.2f", nodata_value)
                else
                    @printf(f, "%8.2f", v)
                end
            end
            println(f)
        end
    end
    return nothing
end

function read_asc(path::String)
     # "ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "nodata_value" for .asc file
     # "ncols", "nrows", "xllcorner", "yllcorner", "xcellsize", "ycellsize", "nodata_value" for .txt file
     base, ext = splitext(path)
     n = ext == ".asc" ? 6 : 7
     open(path) do f
          header = Dict{String,Float64}()
          for i = 1:n
               line = strip(readline(f))
               key, val = split(line)
               header[key] = parse(Float64, val)
          end
          ncols = Int(header["ncols"])
          nrows = Int(header["nrows"])
          data = zeros(Float64, ncols, nrows)
          n = 0
          for line in eachline(f)
               for strval in split(strip(line))
                    depth = parse(Float64, strval)
                    n += 1
                    i = mod(n - 1, ncols) + 1
                    j = nrows - div(n - 1, ncols)
                    data[i, j] = depth
               end
          end
          return header, data
     end
end

end
