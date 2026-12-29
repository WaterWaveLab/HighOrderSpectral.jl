# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module References

using LinearAlgebra

export linear_wave, linear_invariants, HarmonicMode, CosineGraph, graph_surface,
       surface_trace, invariant_densities, manufactured_invariants, stokes_wave,
       conformal_surface, stokes_surface, stokes_invariants,
       fenton_speed, fenton_surface, fenton_deep, benjamin_feir, hill_growth, hill_perturbation

include("harmonic.jl")
include("fourier.jl")
include("stokes.jl")
include("stability.jl")

end
