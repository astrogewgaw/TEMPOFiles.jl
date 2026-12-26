# TEMPO and TEMPO2 parameter (.par) files, kept line by line, so that loading
# and saving a file reproduces it byte for byte.

const MASKS = (
    "JUMP", "EFAC", "EQUAD", "T2EFAC", "T2EQUAD", "ECORR", "T2ECORR", "TNECORR",
    "TNEF", "TNEQ", "DMJUMP", "DMEFAC", "DMEQUAD",
)

# Parameters that take a selector (the TOAs they apply to) before their value.
function ismask(name)
    n = uppercase(name)
    return n ∈ MASKS || (length(n) ≥ 6 && startswith(n, "FD") && endswith(n, "JUMP"))
end

"""
    parseparam(line)

Parse a parameter line, `NAME [selector] VALUE [FIT [ERROR]] [extra...]`, as
an `OrderedDict` with `:kind => :param`, `:name`, `:selector`, `:value`, `:fit`
and `:err` (`nothing` if absent), `:extra`, and `:raw`, the line itself.
"""
function parseparam(line)
    t = split(line)
    p = OrderedDict{Symbol, Any}(
        :kind => :param, :name => "", :selector => String[], :value => "",
        :fit => nothing, :err => nothing, :extra => String[], :raw => String(line),
    )
    isempty(t) && return p
    p[:name] = String(t[1])
    next = 2
    if ismask(p[:name]) && next ≤ length(t)
        first = t[next]
        n = if (startswith(first, '-') && parsenumber(first) === nothing) ||
                uppercase(first) ∈ ("TEL", "NAME")
            2
        elseif uppercase(first) ∈ ("MJD", "FREQ")
            3
        else
            0
        end
        n = min(n, length(t) - next + 1)
        p[:selector] = String.(t[next:(next + n - 1)])
        next += n
    end
    if next ≤ length(t)
        p[:value] = String(t[next])
        next += 1
    end
    more = length(t) - next + 1
    if more == 1
        x = String(t[next])
        length(x) == 1 && isdigit(x[1]) ? (p[:fit] = x) : (p[:err] = x)
    elseif more ≥ 2
        p[:fit], p[:err] = String(t[next]), String(t[next + 1])
        p[:extra] = String.(t[(next + 2):end])
    end
    return p
end

const FIELDS = (:name, :selector, :value, :fit, :err, :extra)
samefields(a, b) = all(k -> isequal(get(a, k, nothing), get(b, k, nothing)), FIELDS)

"""
    formatparam(p)

Format a parameter line: as it was loaded, if its fields are unchanged.
"""
function formatparam(p)
    raw = get(p, :raw, nothing)
    raw !== nothing && samefields(parseparam(raw), p) && return raw
    head = join([p[:name]; get(p, :selector, String[])], " ")
    line = rpad(head, 15) * " " * lpad(p[:value], 25)
    fit, err = get(p, :fit, nothing), get(p, :err, nothing)
    if fit !== nothing
        line *= " " * lpad(fit, 2)
    elseif err !== nothing
        line *= "   "
    end
    err === nothing || (line *= " " * lpad(err, 20))
    for x in get(p, :extra, String[])
        line *= " " * x
    end
    return line
end

# The typed value of a parameter: a number if it is one, else its text.
typedvalue(v) = something(parsenumber(v), String(v))

# The text of a typed value written back into a line.
partext(x::AbstractString) = String(x)
partext(x::Integer) = string(x)
partext(x::Real) = display(Float64(x))

function classify(line)
    s = lstrip(line)
    isempty(s) && return OrderedDict{Symbol, Any}(:kind => :blank, :text => String(line))
    (startswith(s, '#') || line == "C" || startswith(line, "C ")) &&
        return OrderedDict{Symbol, Any}(:kind => :comment, :text => String(line))
    return parseparam(line)
end

"""
    loadpar(f)

Load a TEMPO or TEMPO2 `.par` file, as an `OrderedDict`. For every parameter
without a selector, its typed value (a number, or its text) is under its name
as written, e.g. `meta[:F0]`; the first occurrence of a name wins. `:lines`
holds every line, in order: parameters (see [`parseparam`](@ref)), comments
and blank lines, verbatim. `:crlf` and `:final_newline` record the line
endings.
"""
function loadpar(f::AbstractString)
    return open(f) do s
        return loadpar(s)
    end
end

function loadpar(s::IO)
    lines, crlf, final = splitlines(read(s, String))
    meta = OrderedDict{Symbol, Any}()
    entries = [classify(l) for l in lines]
    for e in entries
        e[:kind] == :param && !ismask(e[:name]) || continue
        key = Symbol(e[:name])
        haskey(meta, key) || (meta[key] = typedvalue(e[:value]))
    end
    meta[:lines] = entries
    meta[:crlf] = crlf
    meta[:final_newline] = final
    return meta
end

const PARKEYS = (:lines, :crlf, :final_newline)

# The lines to write: each typed value changed since loading is written into
# the first line with its name; the lines of a removed name are dropped, and a
# new name is added at the end.
function parlines(meta)
    out = String[]
    seen = Set{Symbol}()
    for e in get(meta, :lines, [])
        if e[:kind] != :param
            push!(out, e[:text])
            continue
        end
        p = e
        if !ismask(e[:name])
            key = Symbol(e[:name])
            haskey(meta, key) || continue
            if key ∉ seen
                push!(seen, key)
                typed = meta[key]
                if !isequal(typed, typedvalue(e[:value]))
                    p = copy(e)
                    p[:value] = partext(typed)
                end
            end
        end
        push!(out, formatparam(p))
    end
    for (key, value) in meta
        (key ∈ PARKEYS || key ∈ seen) && continue
        p = OrderedDict{Symbol, Any}(:name => String(key), :value => partext(value))
        push!(out, formatparam(p))
    end
    return out
end

"""
    savepar(f, meta)

Save a `.par` file. A file loaded with [`loadpar`](@ref) is written back byte
for byte; only the parameters that changed are reformatted. The file is
written atomically.
"""
function savepar(f::AbstractString, meta)
    text = joinlines(parlines(meta), get(meta, :crlf, false), get(meta, :final_newline, true))
    return atomically(s -> write(s, text), f)
end
