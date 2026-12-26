module TEMPOFiles

using OrderedCollections: OrderedDict
using Printf

export loadpar
export loadtoas
export loadpolycos
export loadresiduals
export savepar
export savetoas
export savepolycos
export saveresiduals

include("text.jl")
include("par.jl")
include("toas.jl")
include("polycos.jl")
include("residuals.jl")

end
