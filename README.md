<div align="center">
<h1><code>TEMPOFiles.jl</code></h1>
<h4><i>I/O for TEMPO and TEMPO2's files, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![CI][ci_badge]][ci]
[![Coverage][coverage_badge]][coverage]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

<br/>
</div>

<div align="justify">

This package reads and writes the files of the pulsar timing packages [**`TEMPO`**][tempo] and [**`TEMPO2`**][tempo2], in pure Julia:

| File         | Contents                                                                    | Functions                         |
|:------------ |:--------------------------------------------------------------------------- |:--------------------------------- |
| `.par`       | a timing model: the parameters, with their fit flags and uncertainties       | `loadpar`, `savepar`              |
| `.tim`       | times of arrival, in the Princeton, Parkes, ITOA or `TEMPO2` format          | `loadtoas`, `savetoas`            |
| `polyco.dat` | polynomial ephemerides, block by block                                      | `loadpolycos`, `savepolycos`      |
| `resid2.tmp` | `TEMPO`'s binary residuals                                                  | `loadresiduals`, `saveresiduals`  |

Install it by typing and running:

```bash
] add TEMPOFiles
```

in the Julia REPL.

## Usage

```julia
using TEMPOFiles

par = loadpar("psr.par")             # par[:F0], par[:PEPOCH], ...; par[:lines] holds every line
par[:DM] = 10.25
savepar("new.par", par)              # only the DM line changes

toas = loadtoas("psr.tim")           # every line, with its :kind (:toa, :command, :comment, :blank)
savetoas("psr_t2.tim", toas; format = :tempo2)

blocks = loadpolycos("polyco.dat")   # a vector of (meta, coeffs)
res = loadresiduals("resid2.tmp")    # res[:barytoas], res[:postfittime], ...
```

Saving what was loaded writes the same file, byte for byte: comments, blank lines and commands are kept, along with the digits of every value and the line endings. Only the values you change are formatted afresh, as `TEMPO` formats them; a value too wide for its column is an error rather than a shifted column. Mixed line endings, and blank lines between polycos, are not kept. A TOA saved in another format loses what that format has no place for: flags outside `TEMPO2`, and the DM and phase offset in it. TOAs and polyco epochs keep their full precision, as an integer day and a fraction (`:toamjdi` and `:toamjdf`). Files are written atomically.

## Testing

The test files, and the values every implementation must read from them, are shared with the [**Python**][priwo], C++ and Rust `priwo`. The tests read them from a checkout of `priwo` next to this one (`../../py/priwo/tests/data`), or from wherever `PRIWO_TEST_DATA` points.

</div>

[tempo]: https://tempo.sourceforge.net
[tempo2]: https://bitbucket.org/psrsoft/tempo2
[priwo]: https://github.com/astrogewgaw/priwo
[gitmoji]: https://gitmoji.dev
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/TEMPOFiles.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/TEMPOFiles.jl?style=for-the-badge
[ci]: https://github.com/astrogewgaw/TEMPOFiles.jl/actions/workflows/CI.yml
[ci_badge]: https://img.shields.io/github/actions/workflow/status/astrogewgaw/TEMPOFiles.jl/CI.yml?branch=main&label=CI&style=for-the-badge
[coverage]: https://codecov.io/gh/astrogewgaw/TEMPOFiles.jl
[coverage_badge]: https://img.shields.io/codecov/c/github/astrogewgaw/TEMPOFiles.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
