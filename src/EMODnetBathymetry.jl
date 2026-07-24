
module EMODnetBathymetry

using HTTP
using Rasters
import ArchGDAL
using Printf

export prepare_bathymetry,
    download_emodnet, remove_isolated_water!, smooth_bathymetry!, write_asc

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
function download_emodnet(
    λ1::Real,
    λ2::Real,
    φ1::Real,
    φ2::Real;
    outfile="bathymetry.tif",
    connect_timeout=300,
    read_idle_timeout=300,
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
                url,
                connect_timeout=connect_timeout,     # allow up to 2 minutes to establish connection
                read_idle_timeout=read_idle_timeout, # allow up to 5 minutes to receive the response
                response_stream=io,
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

function download_emodnet_tiled(
    λ1::Real,
    λ2::Real,
    φ1::Real,
    φ2::Real;
    Δλ=2.0,
    Δφ=2.0,
    outfile="bathymetry.tif",
    workdir=mktempdir(),
)
    λ_edges = collect(λ1:Δλ:λ2)
    φ_edges = collect(φ1:Δφ:φ2)

    # make sure final edge reaches the boundary
    λ_edges[end] != λ2 && push!(λ_edges, λ2)
    φ_edges[end] != φ2 && push!(φ_edges, φ2)

    tile_files = String[]
    for i in eachindex(λ_edges[1:(end-1)]), j in eachindex(φ_edges[1:(end-1)])
        filename = joinpath(workdir, "tile_$(i)_$(j).tif")
        download_emodnet(
            λ_edges[i],
            λ_edges[i+1],
            φ_edges[j],
            φ_edges[j+1];
            outfile=filename,
        )
        push!(tile_files, filename)
    end

    # Load rasters
    tiles = Raster[]
    for f in tile_files
        push!(tiles, Raster(f))
    end

    # Merge
    merged = mosaic(first, tiles...)

    write(outfile, merged)

    # Remove temporary tile files
    for f in tile_files
        rm(f)
    end

    return outfile
end

"""
    remove_isolated_water!(h::Array{T,2}; i_start=missing, j_start=missing) where {T<:Real}

Performs a flood-fill starting from a specified ocean cell and converts any wet
cells not connected to the main basin into land. Isolated inland water bodies
are filled by setting their values to the land level (0.0). Wet cells are
considered those with h < -0.01, and land cells those with h >= -0.01.


Keyword arguments:
    i_start, j_start - optional starting indices for the main ocean basin. If missing,
        defaults to the center of `h`.
"""
function remove_isolated_water!(
    h::Array{T,2};
    i_start=missing,
    j_start=missing,
) where {T<:Real}

    UNVISITED = Int8(-1)
    DRY = Int8(0)
    WET = Int8(1)
    WATER_THRESHOLD = -0.01
    LAND_LEVEL = 0.0

    nx, ny = size(h)
    i_start = coalesce(i_start, nx ÷ 2 + 1)
    j_start = coalesce(j_start, ny ÷ 2 + 1)

    # Bounds check
    if !(1 ≤ i_start ≤ nx && 1 ≤ j_start ≤ ny)
        error("Starting indices out of bounds")
    end

    # Check that starting point is actually wet
    if h[i_start, j_start] >= WATER_THRESHOLD
        error(
            "Starting cell (i=$i_start, j=$j_start) is not wet! " *
            "h = $(h[i_start, j_start]). Please choose a cell in the main ocean basin.",
        )
    end

    # Create mask and start flood-fill
    mask = fill(UNVISITED, nx, ny)

    # Iterative DFS
    stack = [(i_start, j_start)]
    mask[i_start, j_start] = WET

    directions = [(0, 1), (0, -1), (1, 0), (-1, 0)]

    while !isempty(stack)
        i, j = pop!(stack)

        if mask[i, j] == WET
            for (di, dj) in directions
                ni, nj = i + di, j + dj
                if 1 <= ni <= nx && 1 <= nj <= ny && mask[ni, nj] == UNVISITED
                    if h[ni, nj] < WATER_THRESHOLD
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
    for i = 1:nx, j = 1:ny
        if mask[i, j] != WET
            h[i, j] = LAND_LEVEL
        end
    end
    return nothing
end


"""
        smooth_bathymetry!(h::Array{T,2}; land_value::Real=0, n_iter::Int=1) where {T<:Real}

Apply a Tukey (weighted neighbor) smoothing filter to the bathymetry array `h` in-place.

Arguments
- h: 2D array of numeric bathymetry values. Wet cells are those with h < land_value.
- land_value: threshold value considered as land (default 0). Cells with h >= land_value are left unchanged.
- n_iter: number of smoothing iterations to perform (default 1).

Behavior
- For each wet cell, the filter combines the centre value with available cardinal and diagonal
    neighbors using fixed weights. Missing (land or out-of-bounds) neighbours increase the
    centre weight so that land is not averaged into wet cells.

The operation is done in-place on `h`.
"""
function smooth_bathymetry!(
    h::Array{T,2};
    land_value::Real=0,
    n_iter::Int=1,
) where {T<:Real}

    nx, ny = size(h)

    # Four cardinal neighbours and four diagonal neighbours
    cardinal = ((-1, 0), (1, 0), (0, -1), (0, 1))
    diagonal = ((-1, -1), (-1, 1), (1, -1), (1, 1))

    wc = T(0.13)   # cardinal weight
    wd = T(0.05)   # diagonal weight
    w0 = T(0.28)   # centre weight
    h_temp = similar(h)
    for iter = 1:n_iter
        copy!(h_temp, h)

        # First pass: compute smoothed values
        for i = 2:(nx-1), j = 2:(ny-1)
            if h[i, j] < land_value
                sum_card = zero(T)
                sum_diag = zero(T)
                ncard = 0
                ndiag = 0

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
                center_weight = w0 + wc*(4 - ncard) + wd*(4 - ndiag)
                h_temp[i, j] = center_weight*h[i, j] + wc*sum_card + wd*sum_diag
            end
        end
        copyto!(h, h_temp)
    end
    return nothing
end


"""
Prepare EMODnet bathymetry for a rectangular lon/lat box and write the
processed raster to a GeoTIFF and ESRI ASCII Grid file.

Arguments:
    λ1, λ2 - longitude limits (degrees east)
    φ1, φ2 - latitude limits (degrees north)

Keyword arguments:
    outfile     - output GeoTIFF filename for the prepared bathymetry
    res         - output resolution in projection units (degrees for :degree,
                  meters for :meter)
    unit        - output coordinate units, either :degree or :meter
    h_min       - minimum depth threshold for shallow-water normalization
    λ_start     - optional longitude start coordinate for isolated water removal
    φ_start     - optional latitude start coordinate for isolated water removal
    smooth_iter - number of smoothing iterations
    land_level  - value to assign to land areas (areas above -0.01)
"""
function prepare_bathymetry(
    λ1::Real,
    λ2::Real,
    φ1::Real,
    φ2::Real;
    outfile="bathymetry_ready.tif",
    res=30.0, # (0.000520835, 0.0002604175),
    unit=:meter, # or :degree
    h_min=-1.0,
    λ_start=missing,
    φ_start=missing,
    smooth_iter=5,
    land_level=0.0,
    workdir=mktempdir(),
)
    cellsize = 0.00104166667 # default in EMODnet Bathymetry
    tmpfile = tempname() * ".tif"
    try
        download_emodnet_tiled(λ1, λ2, φ1, φ2; workdir=workdir, outfile=tmpfile)

        Rasters.checkmem!(false)
        r = Raster(tmpfile; missingval=NaN)

        kwargs = (res=res, method=:bilinear)
        if unit == :meter
            kwargs = (; kwargs..., crs=EPSG(3035))
        end
        r = resample(r; kwargs...)

        r.data[r.data .> h_min/2] .= 0.0
        r.data[(h_min .< r.data) .& (r.data .< 0.0)] .= h_min

        i_start = λ_start === missing ? missing : Int(round((λ_start-λ1) / cellsize))
        j_start = φ_start === missing ? missing : Int(round((φ2-φ_start) / cellsize))

        remove_isolated_water!(r.data, i_start=i_start, j_start=j_start)
        smooth_bathymetry!(r.data; n_iter=smooth_iter)

        r.data[r.data .> -0.01] .= land_level

        isfile(outfile) && rm(outfile)
        write(outfile, r)
        write_asc(outfile * ".asc", r)
    finally
        isfile(tmpfile) && rm(tmpfile)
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
    xcoord = lookup(r, X)
    ycoord = lookup(r, Y)

    dx = xcoord[2] - xcoord[1]
    dy = ycoord[ny-1] - ycoord[ny]
    if !isapprox(dx, dy; atol=1e-6)
        error("Raster cell size must be square to write ESRI ASCII Grid")
    end
    cellsize = dx
    xllcorner = xcoord[1]
    yllcorner = ycoord[ny]

    nodata_value = hasproperty(r, :missingval) ? getfield(r, :missingval) : 0.0
    nodata_value = isnan(nodata_value) ? 0.0 : nodata_value

    open(path, "w") do f
        println(f, "ncols ", nx)
        println(f, "nrows ", ny)
        println(f, "xllcorner ", xllcorner)
        println(f, "yllcorner ", yllcorner)
        println(f, "cellsize ", cellsize)
        println(f, "nodata_value ", nodata_value)

        for j = 1:ny # Y[1] is a nothern edge of the rastere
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

end
