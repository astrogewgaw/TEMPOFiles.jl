# TEMPO's binary residuals (resid2.tmp). Each TOA is one Fortran unformatted
# record of nine float64 values (TEMPO's src/fit.f), framed by 4- or 8-byte
# length markers.

const RESIDUALCOLUMNS = (
    :barytoas, :postfitphz, :postfittime, :orbitphz, :baryfreq, :weight, :uncertainty,
    :prefitphz, :ddm,
)
const RECORD = 9 * 8

# The uncertainty is stored in μs, and loaded in seconds. Converting back, use
# the double nearest to seconds × 1e6 that maps back to exactly `seconds`, so
# that a file loaded and saved again is unchanged.
function tomicroseconds(seconds)
    guess = seconds / 1.0e-6
    guess * 1.0e-6 == seconds && return guess
    below = above = guess
    for _ in 1:4
        below, above = prevfloat(below), nextfloat(above)
        below * 1.0e-6 == seconds && return below
        above * 1.0e-6 == seconds && return above
    end
    return guess
end

"""
    loadresiduals(f)

Load TEMPO's binary residuals, as an `OrderedDict` of column vectors: the
barycentric TOAs (MJD), the postfit residuals (`:postfitphz` in turns,
`:postfittime` in seconds), `:orbitphz`, `:baryfreq` (MHz), `:weight`,
`:uncertainty` (seconds), `:prefitphz` and `:prefittime` (turns and seconds)
and `:ddm`. `:endian` and `:markersize` (4 or 8 bytes) are detected.
"""
function loadresiduals(f::AbstractString)
    return open(f) do s
        return loadresiduals(s)
    end
end

function loadresiduals(s::IO)
    bytes = read(s)
    marker(at, size, endian) = begin
        T = size == 4 ? Int32 : Int64
        v = only(reinterpret(T, bytes[(at + 1):(at + size)]))
        endian == :big ? ntoh(v) : ltoh(v)
    end
    found = nothing
    for size in (4, 8), endian in (:little, :big)
        found === nothing || break
        length(bytes) ≥ RECORD + 2size || continue
        marker(0, size, endian) == RECORD && marker(size + RECORD, size, endian) == RECORD &&
            (found = (size, endian))
    end
    found === nothing && throw(ArgumentError("not a TEMPO residuals file"))
    size, endian = found
    record = RECORD + 2size
    length(bytes) % record == 0 || throw(EOFError())
    ntoas = length(bytes) ÷ record
    conv = endian == :big ? ntoh : ltoh
    columns = [Vector{Float64}(undef, ntoas) for _ in 1:9]
    for i in 1:ntoas
        start = (i - 1) * record
        for at in (start, start + size + RECORD)
            marker(at, size, endian) == RECORD ||
                throw(ArgumentError("corrupt record marker in record $(i - 1)"))
        end
        values = conv.(reinterpret(Float64, bytes[(start + size + 1):(start + size + RECORD)]))
        for j in 1:9
            columns[j][i] = values[j]
        end
    end
    res = OrderedDict{Symbol, Any}(:endian => endian, :markersize => size, :ntoas => ntoas)
    for (j, key) in enumerate(RESIDUALCOLUMNS)
        res[key] = columns[j]
    end
    res[:uncertainty] = columns[7] .* 1.0e-6
    # Prefit residuals in seconds: scaled by the pulse period, which follows
    # from the postfit residuals, stored in both turns and seconds.
    i = findfirst(!=(0), columns[2])
    period = i === nothing ? NaN : columns[3][i] / columns[2][i]
    res[:prefittime] = columns[8] .* period
    return res
end

"""
    saveresiduals(f, res)

Save TEMPO's binary residuals, in the byte order and marker size of `res`
(little-endian and 4 bytes if absent). The file is written atomically.
"""
function saveresiduals(f::AbstractString, res)
    endian = Symbol(get(res, :endian, :little))
    size = Int(get(res, :markersize, 4))
    size ∈ (4, 8) || throw(ArgumentError("record markers must be 4 or 8 bytes"))
    n = length(res[:barytoas])
    columns = [k == :uncertainty ? tomicroseconds.(res[k]) : get(res, k, zeros(n)) for k in RESIDUALCOLUMNS]
    all(c -> length(c) == n, columns) ||
        throw(DimensionMismatch("every column must have $n values"))
    conv = endian == :big ? hton : htol
    mark = conv(size == 4 ? Int32(RECORD) : Int64(RECORD))
    s = IOBuffer()
    for i in 1:n
        write(s, mark)
        for c in columns
            write(s, conv(Float64(c[i])))
        end
        write(s, mark)
    end
    bytes = take!(s)
    return atomically(io -> write(io, bytes), f)
end
