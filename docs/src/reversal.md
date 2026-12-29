<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# What can a round trip detect?

Compare the signed carrier phase at the turning point with the final return error before trusting a reversible wave calculation.

The symmetry used by [Fructus2005](@cite) and [Clamond2007](@cite) changes the sign of potential while keeping elevation. For an autonomous run the exact flow returns after equal reversed legs. The time formula can obey signed-step covariance and still have an accumulated error. See [return](@manual) for the leading power.

```jldoctest
using HighOrderSpectral
p = HOSProblem(PeriodicDomain(33,2pi); order=5, gravity=1)
w = stokes_wave(p; steepness=0.1)
v = deepcopy(w.state)
t = 4pi
evolve!(v,p,t; rtol=1e-8)
outward = angle(v.eta[2]/w.state.eta[2]*cis(w.speed*t))
back = time_reversal_check(w.state,p,t; rtol=1e-8)
println(abs(outward) < 1e-3 && back.return_error < 1e-7)

# output
true
```

[The order-five train uses 33 nodes and Lawson Cash–Karp with relative tolerance one part per million. Compare the outward angle against the steady speed and the return angle against the prediction from energy drift.](@drawing:return-phase)

[Download the values for this figure](@data:return-phase)

## Test the outward speed

The carrier angle is in radians modulo `2π`. Sample often enough to unwrap it. An amplitude error can also become a speed error and then a quadratic phase displacement. A pure translation through the wrong distance can return perfectly. The proof in [phase](@manual) uses the translation and reflection symmetries. During prescribed adjustment the forcing clock must also reverse. Prefer an autonomous interval for this test.
