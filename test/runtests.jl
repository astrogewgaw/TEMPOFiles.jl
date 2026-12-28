using Aqua
using TEMPOFiles
using Test

include("common.jl")

# TOA files longer than this are summarised rather than listed in full.
const MAXLISTED = 100

# The records of TEMPO files, in the Python priwo's keys.
function parrecord(meta)
    lines = map(meta[:lines]) do e
        e[:kind] == :param || return Dict("kind" => String(e[:kind]), "text" => e[:text])
        Dict(
            "kind" => "param", "name" => e[:name], "selector" => e[:selector],
            "value" => e[:value], "fit" => e[:fit], "err" => e[:err], "extra" => e[:extra],
        )
    end
    return Dict("lines" => lines, "crlf" => meta[:crlf], "final_newline" => meta[:final_newline])
end

toarecord(t) = Dict(
    "format" => String(t[:format]), "name" => t[:name], "freq" => t[:freq],
    "toamjdi" => t[:toamjdi], "toamjdf" => t[:toamjdf], "toaerr" => t[:toaerr],
    "obs" => t[:obs], "dm" => t[:dm], "phase" => t[:phase], "decimals" => t[:decimals],
    "flags" => [Any[k, v] for (k, v) in t[:flags]],
)

function toasrecord(entries)
    found = filter(e -> e[:kind] == :toa, entries)
    others = [Any[i - 1, String(e[:kind]), e[:text]] for (i, e) in enumerate(entries) if e[:kind] != :toa]
    r = Dict{String, Any}(
        "nlines" => length(entries),
        "crlf" => any(e -> e[:eol] == "\r\n", entries),
        "final_newline" => entries[end][:eol] != "",
        "others" => others,
        "ntoas" => length(found),
    )
    if length(found) ≤ MAXLISTED
        r["toas"] = toarecord.(found)
    else
        total(f) = foldl((acc, t) -> acc + Float64(f(t)), found; init = 0.0)
        r["first"] = toarecord.(found[1:3])
        r["last"] = toarecord.(found[(end - 2):end])
        r["sums"] = Dict(
            "freq" => total(t -> t[:freq]), "toaerr" => total(t -> t[:toaerr]),
            "toamjdi" => total(t -> t[:toamjdi]), "toamjdf" => total(t -> t[:toamjdf]),
        )
    end
    return r
end

const POLYCOKEYS = (
    :psr, :date, :utc, :tmidi, :tmidf, :dm, :doppler, :log10rms, :refphzi, :refphzf,
    :f0, :obs, :dataspan, :obsfreq, :binphz, :binfreq,
)

function polycosrecord(blocks)
    return Dict(
        "crlf" => blocks[1][1][:crlf],
        "final_newline" => blocks[1][1][:final_newline],
        "blocks" => [
            merge(Dict(String(k) => meta[k] for k in POLYCOKEYS), Dict("coeffs" => coeffs))
                for (meta, coeffs) in blocks
        ],
    )
end

function residualsrecord(res)
    total(v) = foldl(+, v; init = 0.0)
    cols = TEMPOFiles.RESIDUALCOLUMNS
    return Dict(
        "endian" => String(res[:endian]), "markersize" => res[:markersize], "ntoas" => res[:ntoas],
        "first" => Dict(String(k) => res[k][1] for k in cols),
        "sums" => Dict(String(k) => total(res[k]) for k in cols),
    )
end

function record(path)
    format = expected(basename(path))["format"]
    format == "timing.par" && return parrecord(loadpar(path))
    format == "timing.toas" && return toasrecord(loadtoas(path))
    format == "timing.polycos" && return polycosrecord(loadpolycos(path))
    return residualsrecord(loadresiduals(path))
end

function rewrite(path, out)
    format = expected(basename(path))["format"]
    format == "timing.par" && return savepar(out, loadpar(path))
    format == "timing.toas" && return savetoas(out, loadtoas(path))
    format == "timing.polycos" && return savepolycos(out, loadpolycos(path))
    return saveresiduals(out, loadresiduals(path))
end

@testset "TEMPOFiles.jl" begin
    formats = ("timing.par", "timing.toas", "timing.polycos", "timing.residuals")
    @testset "Conformance: $name" for name in datafiles(formats)
        ok, identical = conforms(name, record, rewrite)
        @test ok
        @test identical
    end

    mktempdir() do dir
        @testset "par" begin
            meta = loadpar(datafile("test.par"))
            @test meta[:PSR] == "0437-4715"
            @test meta[:F0] isa Float64
            meta[:DM] = 2.65
            meta[:NEWPARAM] = "1.0"
            out = joinpath(dir, "edited.par")
            savepar(out, meta)
            back = loadpar(out)
            @test back[:DM] == 2.65 && back[:NEWPARAM] == 1.0
            @test count(e -> e[:kind] == :param, back[:lines]) ==
                count(e -> e[:kind] == :param, meta[:lines]) + 1
            # Only the edited line changed.
            old, new = readlines(datafile("test.par")), readlines(out)
            @test count(i -> old[i] != new[i], eachindex(old)) == 1
            delete!(meta, :DM)
            savepar(out, meta)
            @test !haskey(loadpar(out), :DM)

            jump = TEMPOFiles.parseparam("JUMP -fe L-wide 0.000123 1 0.00001")
            @test jump[:selector] == ["-fe", "L-wide"] && jump[:value] == "0.000123"
            @test jump[:fit] == "1" && jump[:err] == "0.00001"
            @test TEMPOFiles.parseparam("JUMP MJD 50000 51000 0.1")[:value] == "0.1"
        end

        @testset "toas" begin
            for (name, format) in (
                    "toas_princeton.tim" => :princeton, "toas_parkes.tim" => :parkes,
                    "toas_itoa.tim" => :itoa, "toas_tempo2.tim" => :tempo2,
                )
                toas = loadtoas(datafile(name))
                @test first(filter(e -> e[:kind] == :toa, toas))[:format] == format
            end

            # Converting to TEMPO2 adds a FORMAT 1 line, and keeps the TOAs.
            toas = loadtoas(datafile("toas_princeton.tim"))
            for e in toas
                e[:kind] == :toa && isempty(e[:name]) && (e[:name] = "unnamed")
            end
            out = joinpath(dir, "tempo2.tim")
            savetoas(out, toas; format = :tempo2)
            back = loadtoas(out)
            @test back[1][:kind] == :command && back[1][:text] == "FORMAT 1"
            a, b = filter(e -> e[:kind] == :toa, toas), filter(e -> e[:kind] == :toa, back)
            @test length(a) == length(b)
            @test all(t -> t[:format] == :tempo2, b)
            @test all(i -> (a[i][:toamjdi], a[i][:toamjdf]) == (b[i][:toamjdi], b[i][:toamjdf]), eachindex(a))

            # A field too wide for its column is an error, and nothing is written.
            toas = loadtoas(datafile("toas_princeton.tim"))
            first(filter(e -> e[:kind] == :toa, toas))[:name] = "a-name-much-too-long-for-princeton"
            out = joinpath(dir, "wide.tim")
            @test_throws ArgumentError savetoas(out, toas)
            @test !isfile(out)
        end

        @testset "polycos" begin
            blocks = loadpolycos(datafile("test.polycos"))
            meta, coeffs = blocks[1]
            @test meta[:psr] == "1646-2142" && meta[:tmidi] == 58678
            @test meta[:refphzi] == 30728623742 && meta[:obs] == "27"
            @test meta[:binphz] == 105.0 && meta[:binfreq] === nothing
            meta[:dm] = 30.0
            out = joinpath(dir, "edited.polycos")
            savepolycos(out, blocks)
            back = loadpolycos(out)
            @test back[1][1][:dm] == 30.0 && back[1][2] == coeffs
            @test back[1][1][:refphzf] == meta[:refphzf]
            @test back[2][1][:raw] == blocks[2][1][:raw]
        end

        @testset "residuals" begin
            res = loadresiduals(datafile("resid2.tmp"))
            @test res[:ntoas] == 5163 && res[:markersize] == 4 && res[:endian] == :little
            res[:endian], res[:markersize] = :big, 8
            out = joinpath(dir, "big.tmp")
            saveresiduals(out, res)
            back = loadresiduals(out)
            @test back[:endian] == :big && back[:markersize] == 8
            @test back[:barytoas] == res[:barytoas] && back[:uncertainty] == res[:uncertainty]
            write(joinpath(dir, "short.tmp"), read(datafile("resid2.tmp"))[1:100])
            @test_throws EOFError loadresiduals(joinpath(dir, "short.tmp"))
        end
    end

    @testset "Saving over files, links, directories and pipes" begin
        mktempdir() do dir
            save(f) = savepar(f, loadpar(datafile("test.par")))
            out = joinpath(dir, "out.par")
            save(out)
            write(joinpath(dir, "plain"), "")
            @test filemode(out) == filemode(joinpath(dir, "plain"))
            @test_throws Exception save(mkdir(joinpath(dir, "sub")))
            @test isdir(joinpath(dir, "sub"))
            if !Sys.iswindows()
                chmod(out, 0o640)
                save(out)
                @test filemode(out) & 0o777 == 0o640
                link = joinpath(dir, "link.par")
                symlink(basename(out), link)
                save(link)
                @test islink(link) && read(link) == read(out)
                locked = joinpath(dir, "locked.par")
                write(locked, "keep")
                chmod(locked, 0o444)
                # Root may write to read-only files.
                if !success(`test -w $locked`)
                    @test_throws SystemError save(locked)
                    @test read(locked, String) == "keep"
                end
                save("/dev/null")
                @test !isfile("/dev/null")
            end
        end
    end

    @testset "TOAs that would be misread" begin
        mktempdir() do dir
            out = joinpath(dir, "x.tim")
            # Small values keep their digits when another field changes.
            write(out, "FORMAT 1\na.ar 1400.12345678 55000.25 0.00012 ao\n")
            toas = loadtoas(out)
            toas[2][:obs] = "gbt"
            savetoas(out, toas)
            @test readlines(out)[2] == "a.ar 1400.12345678 55000.25 0.00012 gbt"

            # After FORMAT 1, no line is a Princeton or Parkes TOA.
            names = [[" " * "x"^n for n in 1:40]; "a"; "é.ar"]
            for name in names
                write(out, "FORMAT 1\nc a note\n$name 1400.000 55000.123456789 1.0 ao\n")
                _, note, toa = loadtoas(out)
                @test note[:kind] == :comment
                @test (toa[:format], toa[:freq], toa[:obs]) == (:tempo2, 1400.0, "ao")
            end

            toa(; fields...) = merge(
                TEMPOFiles.parsetoa("a.ar 1400 55000.25 1 1", :tempo2),
                Dict{Symbol, Any}(:raw => nothing), Dict{Symbol, Any}(fields),
            )
            rm(out)
            for (format, field) in (
                    :itoa => (:toaerr => 1000.0), :itoa => (:dm => 1000.0),
                    :parkes => (:toaerr => 1.0e5), :parkes => (:phase => 1.0e5),
                    :princeton => (:toaerr => 1.0e6), :princeton => (:freq => 1.0e5),
                    :princeton => (:toaerr => 0.004), :tempo2 => (:name => "a b"),
                    :tempo2 => (:flags => TEMPOFiles.OrderedDict("fe" => "", "be" => "x")),
                    :tempo2 => (:toamjdf => 1.25),
                )
                @test_throws ArgumentError savetoas(out, [toa(; [field]...)]; format)
                @test isempty(readdir(dir))
            end

            # An MJD is rounded, not cut, to the decimals that fit.
            savetoas(out, [toa(; toamjdf = 0.12345678901239, decimals = 15)]; format = :itoa)
            @test occursin("55000.1234567890124", read(out, String))
        end
    end

    @testset "A polyco site too wide for its column" begin
        blocks = loadpolycos(datafile("test.polycos"))
        blocks[1][1][:obs] = "arecibo"
        mktempdir() do dir
            @test_throws ArgumentError savepolycos(joinpath(dir, "x"), blocks)
        end
    end

    @testset "Aqua" begin
        Aqua.test_all(TEMPOFiles)
    end
end
