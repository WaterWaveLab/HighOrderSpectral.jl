<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose the signed Fourier band

An odd number of nodes retains both quadratures of the highest harmonic and allows continuous translation.

Use `PeriodicDomain(65,2pi)` for a line or `PeriodicDomain((65,33),(2pi,2pi))` for a rectangle. Physical samples begin at zero and omit the duplicate endpoint. The forward transform divides by the sample count. Positive longitudinal harmonics occupy the first dimension with the mean first. Transverse indices include both signs. The normalization and endpoint weights are derived in [nyquist](@manual).

## Predict the missing sine

[The sine at harmonic four vanishes on eight nodes. The nine samples distinguish both quadratures. Lines join samples only.](@drawing:nyquist-pair)

[Download the values for this figure](@data:nyquist-pair)

With eight nodes harmonic four has one cosine. The sine vanishes on the grid. Splitting the cosine into equal signed coefficients halves the squared Parseval weight at this edge and quarters it at an even corner. A first derivative there vanishes at the nodes but its second derivative need not vanish. A projector that retains the lone cosine cannot commute with arbitrary shifts along that axis.

## Test translation before testing drift

The momentum argument of [Benjamin1982](@cite) and [Olver1993](@cite) applies on a translation-invariant band. Use [momentum](@manual) and [the eight-node experiment](tutorial-stokes.md) to reproduce a nonzero instantaneous momentum derivative with exact products.

```jldoctest
using HighOrderSpectral
import WaterWaveBase as WB
p = HOSProblem(PeriodicDomain((33,17),(2pi,2pi)); gravity=1)
u = stokes_wave(p; steepness=0.1).state
@assert size(u.eta) == (17,17)
@assert length(momentum(p,u)) == 2
println(!isempty(WB.symmetries(p)))

# output
true
```

Each call to `surface_nodes` gives the coordinate arrays followed by elevation. Use `WB.domain(p)` for lengths, counts, gravity, density and depth. The reported continuous symmetries reflect the actual parity on each axis.
