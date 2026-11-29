module MultivariateCryptography

using Oscar, Random

include("OilandVinegar.jl")
include("Rainbow.jl")
include("C_star.jl")

export sign, verify, keygen, instantiate_rainbow, instantiate_oilvinegar, Rainbow, OilVinegar, decrypt,encrypt,instantiate_C_star,C_star

end # module MultivariateCryptography
