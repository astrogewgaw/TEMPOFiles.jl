# Times of arrival (.tim files) in the Princeton, Parkes, ITOA and TEMPO2
# formats. Every line is kept, so that loading and saving a file reproduces
# it byte for byte; line types are told apart as PINT does.

const COMMANDS = (
    "DITHER", "EFAC", "EMAX", "EMAP", "EMIN", "EQUAD", "FMAX", "FMIN", "INCLUDE",
    "INFO", "JUMP", "MODE", "NOSKIP", "PHA1", "PHA2", "PHASE", "SEARCH", "SIGMA",
    "SIM", "SKIP", "TIME", "TRACK", "ZAWGT", "FORMAT", "END",
)

isprinceton(l) = length(l) ≥ 2 && l[2] == ' ' && (isdigit(l[1]) || 'a' ≤ l[1] ≤ 'z' || l[1] == '@')
iscomment(l) = startswith(l, "C ") || startswith(l, "c ") || startswith(l, '#') ||
    startswith(l, "CC ") || l == "C"
function iscommand(l)
    t = split(l)
    return !isempty(t) && uppercase(t[1]) ∈ COMMANDS
end

# Bytes [a, b) of `line` (0-based, as the column numbers of toa.txt), clamped.
cols(line, a, b) = String(line[(a + 1):min(b, lastindex(line))])

function opt(s, what)
    isempty(strip(s)) && return nothing
    x = tryparse(Float64, strip(s))
    x === nothing && throw(ArgumentError("cannot parse $what `$(strip(s))`"))
    return x
end

function req(s, what)
    x = opt(s, what)
    x === nothing && throw(ArgumentError("cannot parse $what `$(strip(s))`"))
    return x
end

function setmjd!(t, s)
    m = parsemjd(s)
    m === nothing && throw(ArgumentError("cannot parse TOA `$(strip(s))`"))
    t[:toamjdi], t[:toamjdf] = m
    t[:decimals] = decimalsof(s)
    return t
end

"""
    parsetoa(line, format)

Parse a TOA line in a known format (`:princeton`, `:parkes`, `:itoa` or
`:tempo2`), as an `OrderedDict` with `:kind => :toa`, `:format`, `:name`,
`:freq` (MHz), `:toamjdi` and `:toamjdf` (the TOA as an integer day and a
fraction), `:toaerr` (μs), `:obs`, `:dm` and `:phase` (`nothing` if absent),
`:flags` (TEMPO2 flags, without their `-`), `:decimals` (digits after the
point of the TOA) and `:raw`, the line itself.
"""
function parsetoa(l, format::Symbol)
    t = OrderedDict{Symbol, Any}(
        :kind => :toa, :format => format, :name => "", :freq => 0.0, :toamjdi => 0,
        :toamjdf => 0.0, :toaerr => 0.0, :obs => "", :dm => nothing, :phase => nothing,
        :flags => OrderedDict{String, String}(), :decimals => 0, :raw => String(l),
    )
    if format == :princeton
        t[:obs] = cols(l, 0, 1)
        t[:name] = strip(cols(l, 2, 15))
        t[:freq] = req(cols(l, 15, 24), "frequency")
        setmjd!(t, cols(l, 24, 44))
        t[:toaerr] = req(cols(l, 44, 53), "uncertainty")
        t[:dm] = opt(cols(l, 68, 78), "DM correction")
    elseif format == :parkes
        t[:name] = strip(cols(l, 1, 25))
        t[:freq] = req(cols(l, 25, 34), "frequency")
        setmjd!(t, cols(l, 34, 55))
        t[:phase] = opt(cols(l, 55, 63), "phase offset")
        t[:toaerr] = req(cols(l, 63, 71), "uncertainty")
        t[:obs] = cols(l, 79, 80)
    elseif format == :itoa
        t[:name] = strip(cols(l, 0, 9))
        setmjd!(t, cols(l, 9, 28))
        t[:toaerr] = req(cols(l, 28, 34), "uncertainty")
        t[:freq] = req(cols(l, 34, 45), "frequency")
        t[:dm] = opt(cols(l, 45, 55), "DM correction")
        t[:obs] = strip(cols(l, 57, 59))
    elseif format == :tempo2
        tok = split(l)
        length(tok) ≥ 5 || throw(ArgumentError("a TEMPO2 TOA needs at least 5 fields"))
        t[:name] = String(tok[1])
        t[:freq] = req(tok[2], "frequency")
        setmjd!(t, tok[3])
        t[:toaerr] = req(tok[4], "uncertainty")
        t[:obs] = String(tok[5])
        for i in 6:2:length(tok)
            k = tok[i]
            (length(k) ≥ 2 && startswith(k, '-') && parsenumber(k) === nothing) ||
                throw(ArgumentError("expected a -flag, found `$k`"))
            t[:flags][String(k[2:end])] = i + 1 ≤ length(tok) ? String(tok[i + 1]) : ""
        end
    else
        throw(ArgumentError("unknown TOA format `$format`"))
    end
    t[:name] = String(t[:name])
    t[:obs] = String(t[:obs])
    return t
end

const TOAFIELDS = (:format, :name, :freq, :toamjdi, :toamjdf, :toaerr, :obs, :dm, :phase, :flags, :decimals)
sametoa(a, b) = all(k -> isequal(get(a, k, nothing), get(b, k, nothing)), TOAFIELDS)

function fits(s, width, what)
    length(s) ≤ width || throw(ArgumentError("$what `$s` is wider than $width columns"))
    return s
end

"""
    formattoa(t)

Format a TOA: as it was loaded, if unchanged; otherwise afresh, throwing an
`ArgumentError` rather than shifting columns if a field does not fit.
"""
function formattoa(t)
    raw = get(t, :raw, nothing)
    if raw !== nothing
        unchanged = try
            sametoa(parsetoa(raw, t[:format]), t)
        catch e
            e isa ArgumentError || rethrow()
            false  # The raw line no longer parses: format afresh.
        end
        unchanged && return raw
    end
    m = formatmjd(t[:toamjdi], t[:toamjdf], max(t[:decimals], 1))
    function fixed(width)
        ip, fp = occursin('.', m) ? split(m, '.') : (m, "")
        fits(ip, width, "TOA")
        return lpad(ip, width) * "." * rpad(fp[1:min(13, end)], 13)
    end
    name, obs = t[:name], t[:obs]
    format = t[:format]
    if format == :princeton
        isempty(obs) && throw(ArgumentError("a Princeton TOA needs a site code"))
        fits(obs, 1, "site")
        fits(name, 13, "name")
        fits(m, 20, "TOA")
        s = obs * " " * rpad(name, 13) * @sprintf("%9.3f", t[:freq]) * lpad(m, 20) *
            @sprintf("%9.2f", t[:toaerr])
        t[:dm] === nothing || (s *= " "^15 * @sprintf("%10.4f", t[:dm]))
        return s
    elseif format == :parkes
        fits(obs, 1, "site")
        fits(name, 24, "name")
        return " " * rpad(name, 24) * @sprintf("%9.3f", t[:freq]) * fixed(7) *
            @sprintf("%8.2f%8.2f", something(t[:phase], 0.0), t[:toaerr]) * " "^8 * obs
    elseif format == :itoa
        fits(obs, 2, "site")
        fits(name, 9, "name")
        return rpad(name, 9) * fixed(5) *
            @sprintf("%6.2f%11.4f%10.6f  ", t[:toaerr], t[:freq], something(t[:dm], 0.0)) *
            rpad(obs, 2)
    else
        (isempty(name) || isempty(obs)) &&
            throw(ArgumentError("TEMPO2 TOAs need a name and a site"))
        s = name * @sprintf(" %.6f ", t[:freq]) * m * @sprintf(" %.3f ", t[:toaerr]) * obs
        for (k, v) in t[:flags]
            s *= " -" * k * " " * v
        end
        return s
    end
end

"""
    loadtoas(f)

Load a `.tim` file, as a vector of its lines, in order. Each is an
`OrderedDict` whose `:kind` is `:toa` (see [`parsetoa`](@ref)), `:command`,
`:comment` or `:blank`; lines that are not TOAs hold their `:text`. `:eol` is
the line's terminator ("\\n", "\\r\\n", or "" for a last line without one).
`INCLUDE`d files are not read.
"""
function loadtoas(f::AbstractString)
    return open(f) do s
        return loadtoas(s)
    end
end

function loadtoas(s::IO)
    lines, crlf, final = splitlines(read(s, String))
    entries = OrderedDict{Symbol, Any}[]
    tempo2 = false
    for (i, l) in enumerate(lines)
        e = try
            if isprinceton(l)
                parsetoa(l, :princeton)
            elseif iscomment(l)
                OrderedDict{Symbol, Any}(:kind => :comment, :text => l)
            elseif iscommand(l)
                t = split(l)
                uppercase(t[1]) == "FORMAT" && (tempo2 = length(t) > 1 && t[2] == "1")
                OrderedDict{Symbol, Any}(:kind => :command, :text => l)
            elseif isempty(strip(l))
                OrderedDict{Symbol, Any}(:kind => :blank, :text => l)
            elseif startswith(l, ' ') && length(l) > 41 && l[42] == '.'
                parsetoa(l, :parkes)
            elseif tempo2 || length(l) > 80
                parsetoa(l, :tempo2)
            elseif !isspace(l[1]) && length(l) > 14 && !isspace(l[2]) && l[15] == '.'
                parsetoa(l, :itoa)
            else
                throw(ArgumentError("unrecognised line `$l`"))
            end
        catch err
            err isa ArgumentError || rethrow()
            throw(ArgumentError("line $i: $(err.msg)"))
        end
        e[:eol] = (i < length(lines) || final) ? (crlf ? "\r\n" : "\n") : ""
        push!(entries, e)
    end
    return entries
end

"""
    savetoas(f, toas; format = nothing)

Save a `.tim` file. Lines loaded with [`loadtoas`](@ref) are written back
byte for byte; an edited TOA is formatted afresh. With `format`, every TOA is
converted to it (a `FORMAT 1` command is added when converting to TEMPO2).
Nothing is written if a TOA cannot be formatted, and the file is written
atomically.
"""
function savetoas(f::AbstractString, toas; format = nothing)
    entries = collect(toas)
    if format !== nothing
        fmt = Symbol(format)
        entries = map(entries) do e
            e[:kind] == :toa || return e
            c = copy(e)
            c[:format] = fmt
            haskey(c, :decimals) || (c[:decimals] = fmt == :tempo2 ? 15 : 13)
            c
        end
        if fmt == :tempo2 && !any(e -> e[:kind] == :command && uppercase(strip(e[:text])) == "FORMAT 1", entries)
            # The new line ends as the file's lines do.
            i = findfirst(e -> get(e, :eol, "") != "", entries)
            eol = i === nothing ? "\n" : entries[i][:eol]
            pushfirst!(entries, OrderedDict{Symbol, Any}(:kind => :command, :text => "FORMAT 1", :eol => eol))
        end
    end
    s = IOBuffer()
    for e in entries
        print(s, e[:kind] == :toa ? formattoa(e) : e[:text], get(e, :eol, "\n"))
    end
    text = take!(s)
    return atomically(io -> write(io, text), f)
end
