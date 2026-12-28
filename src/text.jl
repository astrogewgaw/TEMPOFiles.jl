# Helpers for TEMPO's text formats: line styles, numbers and precise MJDs.

# Write the file at `path` with `f(io)`, atomically: to a temporary file next
# to it, renamed over `path` once complete. On any error, nothing is left. A
# link is followed, and an existing file must be writable, and keeps its mode.
function atomically(f, path::AbstractString)
    if ispath(path) && !isfile(path)
        # A device or a pipe cannot be replaced. A directory is an error.
        open(f, path, "w")
        return nothing
    end
    exists = isfile(path)
    # A rename would replace even a file that may not be written.
    exists && close(open(path, "r+"))
    target = path
    for _ in 1:40  # As in Linux; ends a loop of links.
        islink(target) || break
        target = joinpath(dirname(target), readlink(target))
    end
    tmp = tempname(dirname(abspath(target)); cleanup = false)
    try
        open(tmp, "w") do io
            exists && chmod(tmp, filemode(path) & 0o7777)
            f(io)
        end
        # Not `mv`, which first deletes what is there, even a directory.
        Base.Filesystem.rename(tmp, target)
    catch
        rm(tmp; force = true)
        rethrow()
    end
    return nothing
end

"""
Split text into lines without terminators, returning the lines, whether they
end in "\\r\\n", and whether the last one has a terminator.
"""
function splitlines(text::AbstractString)
    crlf = occursin("\r\n", text)
    final = endswith(text, '\n')
    isempty(text) && return String[], crlf, final
    body = final ? chop(text) : text
    lines = String[crlf ? String(chopsuffix(l, "\r")) : String(l) for l in split(body, '\n')]
    return lines, crlf, final
end

function joinlines(lines, crlf, final)
    eol = crlf ? "\r\n" : "\n"
    text = join(lines, eol)
    return final && !isempty(lines) ? text * eol : text
end

# A number, which may have a Fortran exponent ("1.5D-3"); nothing if not one.
parsenumber(s) = tryparse(Float64, replace(strip(s), r"[dD]" => "e"))

function number(s, what)
    x = parsenumber(s)
    x === nothing && throw(ArgumentError("cannot parse $what `$(strip(s))`"))
    return x
end

alldigits(s) = all(isdigit, s)

"""
    parsemjd(s)

Parse an MJD written in decimal as an integer day and a fraction in [0, 1),
keeping every digit of the fraction that a `Float64` can hold. Returns
`nothing` if `s` is not one.
"""
function parsemjd(s)
    t = strip(s)
    isempty(t) && return nothing
    if occursin(r"[eEdD]", t)
        x = parsenumber(t)
        x === nothing && return nothing
        return normalize(0, x)
    end
    negative = startswith(t, '-')
    body = startswith(t, ('-', '+')) ? t[2:end] : t
    parts = split(body, '.'; limit = 2)
    ip = parts[1]
    fp = length(parts) == 2 ? parts[2] : ""
    (isempty(ip) && isempty(fp)) && return nothing
    (alldigits(ip) && alldigits(fp)) || return nothing
    day = isempty(ip) ? 0 : parse(Int64, ip)
    frac = isempty(fp) ? 0.0 : parse(Float64, "0." * fp)
    return negative ? normalize(-day, -frac) : normalize(day, frac)
end

# A day and a fraction, with the fraction moved into [0, 1).
function normalize(day, frac)
    whole = floor(frac)
    day, frac = day + Int64(whole), frac - whole
    frac ≥ 1 && return day + 1, 0.0
    return Int64(day), Float64(frac)
end

# An MJD with exactly `decimals` digits after the point, rounding the
# fraction and carrying into the day if needed.
function formatmjd(day, frac, decimals)
    0 ≤ frac < 1 || throw(ArgumentError("the fraction of an MJD must be in [0, 1), got $frac"))
    f = @sprintf("%.*f", decimals, frac)
    if startswith(f, '1')
        day += 1
        f = @sprintf("%.*f", decimals, 0.0)
    end
    return string(day) * f[2:end]
end

# `x` with at least `decimals` digits after the point, and as many more as it
# takes to read back the same number.
function atleast(x, decimals)
    for d in decimals:17
        s = @sprintf("%.*f", d, x)
        parse(Float64, s) == x && return s
    end
    return display(Float64(x))
end

decimalsof(s) = (t = strip(s); dot = findfirst('.', t); dot === nothing ? 0 : length(t) - dot)

"""
The shortest decimal that reads back as `x`, in positional notation (never
with an exponent), as Rust's `Display` for `f64` prints it.
"""
function display(x::Float64)
    isnan(x) && return "NaN"
    isinf(x) && return x < 0 ? "-inf" : "inf"
    x == 0 && return signbit(x) ? "-0" : "0"
    e = ""
    for digits in 1:17
        e = @sprintf("%.*e", digits - 1, x)
        parse(Float64, e) == x && break
    end
    negative = startswith(e, '-')
    negative && (e = e[2:end])
    mantissa, exponent = split(e, 'e')
    exponent = parse(Int, exponent)
    digits = replace(mantissa, "." => "")
    out = if exponent ≥ 0
        point = exponent + 1
        length(digits) ≤ point ? digits * "0"^(point - length(digits)) :
            digits[1:point] * "." * digits[(point + 1):end]
    else
        "0." * "0"^(-exponent - 1) * digits
    end
    return negative ? "-" * out : out
end
