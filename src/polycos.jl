# TEMPO polyco files: polynomial ephemerides, block by block. A block that is
# loaded and not changed is written back exactly.

# Parse the block starting at lines[start]. Returns (meta, coeffs, nlines).
function parsepolyco(lines, start)
    t1 = split(lines[start])
    if length(t1) == 6
        # Doppler and log10(rms) can run together: "0.605-10.064".
        last = t1[end]
        minus = findlast('-', last)
        if minus !== nothing && minus > 1
            t1 = [t1[1:(end - 1)]; last[1:(minus - 1)]; last[minus:end]]
        end
    end
    length(t1) ≥ 5 || throw(ArgumentError("a polyco header line needs at least 5 fields"))
    start + 1 ≤ length(lines) || throw(ArgumentError("polyco block is truncated"))
    t2 = split(lines[start + 1])
    length(t2) ≥ 6 || throw(ArgumentError("a polyco header line needs at least 6 fields"))
    ncoeff = tryparse(Int, t2[5])
    (ncoeff === nothing || ncoeff < 0) && throw(ArgumentError("cannot parse ncoeff `$(t2[5])`"))
    nlines = (ncoeff + 2) ÷ 3
    start + 1 + nlines ≤ length(lines) || throw(ArgumentError("polyco coefficients are truncated"))
    coeffs = Float64[number(c, "coefficient") for i in 1:nlines for c in split(lines[start + 1 + i])]
    length(coeffs) == ncoeff ||
        throw(ArgumentError("expected $ncoeff coefficients, found $(length(coeffs))"))
    tmid = parsemjd(t1[4])
    tmid === nothing && throw(ArgumentError("cannot parse TMID `$(t1[4])`"))
    rphase = parsemjd(t2[1])
    rphase === nothing && throw(ArgumentError("cannot parse phase `$(t2[1])`"))
    span = tryparse(Int, t2[4])
    (span === nothing || span < 0) && throw(ArgumentError("cannot parse span `$(t2[4])`"))
    meta = OrderedDict{Symbol, Any}(
        :psr => String(t1[1]),
        :date => String(t1[2]),
        :utc => String(t1[3]),
        :tmidi => tmid[1],
        :tmidf => tmid[2],
        :tmid => tmid[1] + tmid[2],
        :dm => number(t1[5], "DM"),
        # The file holds 1e4 times the Doppler shift.
        :doppler => length(t1) > 5 ? number(t1[6], "doppler") * 1.0e-4 : nothing,
        :log10rms => length(t1) > 6 ? number(t1[7], "log10(rms)") : nothing,
        :refphzi => rphase[1],
        :refphzf => rphase[2],
        :refphz => rphase[1] + rphase[2],
        :f0 => number(t2[2], "F0"),
        :obs => String(t2[3]),
        :dataspan => span,
        :ncoeff => ncoeff,
        :obsfreq => number(t2[6], "frequency"),
        :binphz => length(t2) > 6 ? number(t2[7], "binary phase") : nothing,
        :binfreq => length(t2) > 7 ? number(t2[8], "binary frequency") : nothing,
        :raw => lines[start:(start + 1 + nlines)],
    )
    return meta, coeffs, 2 + nlines
end

const POLYCOFIELDS = (
    :psr, :date, :utc, :tmidi, :tmidf, :dm, :doppler, :log10rms, :refphzi, :refphzf,
    :f0, :obs, :dataspan, :obsfreq, :binphz, :binfreq,
)

# An integer day and a fraction, from `meta`: from the split keys, unless the
# combined key (e.g. :tmid) has been changed.
function splitmjd(meta, i, f, combined)
    if haskey(meta, combined) && meta[combined] != meta[i] + meta[f]
        x = Float64(meta[combined])
        return floor(Int64, x), x - floor(x)
    end
    return Int64(meta[i]), Float64(meta[f])
end

function polycolines(meta, coeffs)
    tmidi, tmidf = splitmjd(meta, :tmidi, :tmidf, :tmid)
    refi, reff = splitmjd(meta, :refphzi, :refphzf, :refphz)
    fields = merge(meta, Dict(:tmidi => tmidi, :tmidf => tmidf, :refphzi => refi, :refphzf => reff))
    raw = get(meta, :raw, nothing)
    if raw !== nothing
        unchanged = try
            m, c, n = parsepolyco(raw, 1)
            n == length(raw) && c == coeffs &&
                all(k -> isequal(m[k], get(fields, k, nothing)), POLYCOFIELDS)
        catch e
            e isa ArgumentError || rethrow()
            false  # The raw lines no longer parse: format afresh.
        end
        unchanged && return raw
    end
    isempty(coeffs) && throw(ArgumentError("a polyco block needs coefficients"))
    # The site needs a space before it.
    ncodeunits(fields[:obs]) ≤ 4 ||
        throw(ArgumentError("polyco site `$(fields[:obs])` is wider than 4 columns"))
    l1 = rpad(fields[:psr], 10) * lpad(fields[:date], 10) * lpad(fields[:utc], 11) *
        lpad(formatmjd(tmidi, tmidf, 11), 20) * @sprintf("%21.6f", fields[:dm])
    doppler, log10rms = get(fields, :doppler, nothing), get(fields, :log10rms, nothing)
    if doppler !== nothing
        l1 *= @sprintf("%7.3f", doppler * 1.0e4)
        log10rms === nothing || (l1 *= @sprintf("%7.3f", log10rms))
    end
    l2 = lpad(formatmjd(refi, reff, 6), 20) * @sprintf("%18.12f", fields[:f0]) *
        lpad(fields[:obs], 5) *
        @sprintf("%5d%5d%15.3f", fields[:dataspan], length(coeffs), fields[:obsfreq])
    binphz, binfreq = get(fields, :binphz, nothing), get(fields, :binfreq, nothing)
    if binphz !== nothing
        l2 *= lpad(display(Float64(binphz)), 10)
        binfreq === nothing || (l2 *= " " * display(Float64(binfreq)))
    end
    out = [l1, rpad(l2, 79)]
    for i in 1:3:length(coeffs)
        push!(out, join(lpad(@sprintf("%.16E", c), 25) for c in coeffs[i:min(i + 2, end)]))
    end
    return out
end

"""
    loadpolycos(f)

Load a TEMPO polyco file, as a vector of `(meta, coeffs)` blocks. `meta` holds
the block's header: the epoch (`:tmidi`, `:tmidf`, and `:tmid` their sum), the
reference phase (`:refphzi`, `:refphzf`, `:refphz`), `:f0`, `:dm`, `:obs`, and
so on; `:raw` holds its lines, and `:crlf` and `:final_newline` the file's line
endings. Blank lines between blocks are skipped.
"""
function loadpolycos(f::AbstractString)
    return open(f) do s
        return loadpolycos(s)
    end
end

function loadpolycos(s::IO)
    lines, crlf, final = splitlines(read(s, String))
    blocks = Tuple{OrderedDict{Symbol, Any}, Vector{Float64}}[]
    i = 1
    while i ≤ length(lines)
        if isempty(strip(lines[i]))
            i += 1
            continue
        end
        meta, coeffs, n = parsepolyco(lines, i)
        meta[:crlf], meta[:final_newline] = crlf, final
        push!(blocks, (meta, coeffs))
        i += n
    end
    return blocks
end

"""
    savepolycos(f, blocks)

Save a TEMPO polyco file. Blocks loaded with [`loadpolycos`](@ref) and not
changed are written back exactly; others are formatted as TEMPO does. The file
is written atomically.
"""
function savepolycos(f::AbstractString, blocks)
    lines = String[]
    for (meta, coeffs) in blocks
        append!(lines, polycolines(meta, coeffs))
    end
    first = isempty(blocks) ? Dict() : blocks[1][1]
    text = joinlines(lines, get(first, :crlf, false), get(first, :final_newline, true))
    return atomically(s -> write(s, text), f)
end
