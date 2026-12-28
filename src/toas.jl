# Times of arrival (.tim files) in the Princeton, Parkes, ITOA and TEMPO2
# formats. Every line is kept, so that loading and saving a file reproduces
# it byte for byte; line types are told apart as PINT does.

const COMMANDS = (
    "DITHER", "EFAC", "EMAX", "EMAP", "EMIN", "EQUAD", "FMAX", "FMIN", "INCLUDE",
    "INFO", "JUMP", "MODE", "NOSKIP", "PHA1", "PHA2", "PHASE", "SEARCH", "SIGMA",
    "SIM", "SKIP", "TIME", "TRACK", "ZAWGT", "FORMAT", "END",
)

# Byte `i` of a line, as columns are bytes; a space past its end.
byte(l, i) = i ≤ ncodeunits(l) ? Char(codeunit(l, i)) : ' '

isprinceton(l) = ncodeunits(l) ≥ 2 && byte(l, 2) == ' ' &&
    (isdigit(byte(l, 1)) || 'a' ≤ byte(l, 1) ≤ 'z' || byte(l, 1) == '@')
iscomment(l) = startswith(l, "C ") || startswith(l, "c ") || startswith(l, '#') ||
    startswith(l, "CC ") || l == "C"
function iscommand(l)
    t = split(l)
    return !isempty(t) && uppercase(t[1]) ∈ COMMANDS
end

# Bytes [a, b) of `line` (0-based, as the column numbers of toa.txt), clamped.
cols(line, a, b) = String(codeunits(line)[(a + 1):min(b, end)])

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
    ncodeunits(s) ≤ width || throw(ArgumentError("$what `$s` is wider than $width columns"))
    return s
end

# `s` padded to `width` bytes.
padto(s, width) = s * " "^(width - ncodeunits(s))

# `x` in a column of a fixed-column format. A value that does not fit, or an
# uncertainty that would become zero, is an error.
function column(x, width, decimals, what)
    s = fits(@sprintf("%*.*f", width, decimals, x), width, what)
    what == "uncertainty" && x != 0 && parse(Float64, s) == 0 &&
        throw(ArgumentError("uncertainty $x is too small for this TOA format"))
    return s
end

function token(s, what)
    isempty(s) && throw(ArgumentError("a TEMPO2 TOA needs a $what"))
    any(isspace, s) && throw(ArgumentError("TEMPO2 $what `$s` has a space"))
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
    # As many decimals as fit: any number in TEMPO2, 14 in 20 columns, or 13.
    most = t[:format] == :tempo2 ? typemax(Int) : t[:format] == :princeton ? 14 : 13
    m = formatmjd(t[:toamjdi], t[:toamjdf], clamp(t[:decimals], 1, most))
    function fixed(width)
        ip, fp = split(m, '.')
        fits(ip, width, "TOA")
        return lpad(ip, width) * "." * rpad(fp, 13)
    end
    name, obs = t[:name], t[:obs]
    format = t[:format]
    if format == :princeton
        isempty(obs) && throw(ArgumentError("a Princeton TOA needs a site code"))
        fits(obs, 1, "site")
        fits(name, 13, "name")
        fits(m, 20, "TOA")
        s = obs * " " * padto(name, 13) * column(t[:freq], 9, 3, "frequency") * lpad(m, 20) *
            column(t[:toaerr], 9, 2, "uncertainty")
        t[:dm] === nothing || (s *= " "^15 * column(t[:dm], 10, 4, "DM correction"))
        return s
    elseif format == :parkes
        fits(obs, 1, "site")
        fits(name, 24, "name")
        return " " * padto(name, 24) * column(t[:freq], 9, 3, "frequency") * fixed(7) *
            column(something(t[:phase], 0.0), 8, 2, "phase offset") *
            column(t[:toaerr], 8, 2, "uncertainty") * " "^8 * obs
    elseif format == :itoa
        fits(obs, 2, "site")
        fits(name, 9, "name")
        return padto(name, 9) * fixed(5) * column(t[:toaerr], 6, 2, "uncertainty") *
            column(t[:freq], 11, 4, "frequency") *
            column(something(t[:dm], 0.0), 10, 6, "DM correction") * "  " * rpad(obs, 2)
    else
        s = join(
            (token(name, "name"), atleast(t[:freq], 6), m, atleast(t[:toaerr], 3), token(obs, "site")),
            " ",
        )
        for (i, (k, v)) in enumerate(t[:flags])
            s *= " -" * token(k, "flag") * " "
            # Only the last flag may lack a value.
            isempty(v) && i == length(t[:flags]) || (s *= token(v, "value of flag `$k`"))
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
            # After FORMAT 1, every TOA is a TEMPO2 one.
            if !tempo2 && isprinceton(l)
                parsetoa(l, :princeton)
            elseif iscomment(l)
                OrderedDict{Symbol, Any}(:kind => :comment, :text => l)
            elseif iscommand(l)
                t = split(l)
                uppercase(t[1]) == "FORMAT" && (tempo2 = length(t) > 1 && t[2] == "1")
                OrderedDict{Symbol, Any}(:kind => :command, :text => l)
            elseif isempty(strip(l))
                OrderedDict{Symbol, Any}(:kind => :blank, :text => l)
            elseif !tempo2 && startswith(l, ' ') && byte(l, 42) == '.'
                parsetoa(l, :parkes)
            elseif tempo2 || ncodeunits(l) > 80
                parsetoa(l, :tempo2)
            elseif !isspace(byte(l, 1)) && !isspace(byte(l, 2)) && byte(l, 15) == '.'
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
converted to it (a `FORMAT 1` command is added when converting to TEMPO2), and
loses what that format has no place for: flags outside TEMPO2, and the DM and
phase offset in it.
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
