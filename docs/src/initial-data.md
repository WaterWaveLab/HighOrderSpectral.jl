<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Start with a train or a localized pulse

Use the independently computed wave speed to set the comparison time before evolving the projected data.

The periodic train of [Stokes1880](@cite) is computed with the conformal formulation of [Clamond2018b](@cite). Specify `steepness=k H_w/2` with `k=2π mode/Lx`. The crest starts at `center` and travels towards increasing position. Use the wavelength divided by the returned speed. See [stokes](@manual) for the height constraint, mean and projection.

## Check the return current

```jldoctest
using HighOrderSpectral
p = HOSProblem(PeriodicDomain(129,32.0); depth=1, gravity=1, order=6)
w = solitary_wave(p; amplitude=0.12)
@assert w.speed ≈ w.isolated_speed + w.return_current
@assert w.return_current < 0
println(w.tail_estimate < 0.001)

# output
true
```

The localized calculation of [Clamond2013](@cite) is periodized. A periodic potential requires a return current. Compare the isolated speed with a Froude table and use the periodic speed for evolution. Enlarge the cell while refining the grid. See [transit](@manual) for the exponential tail and [the transit check](tutorial-random-sea.md).

[The same finite-depth pulse (amplitude `0.12 d`, West order `M = 6`) travels through two periodic cells. The lower curves subtract the starting elevation after one transit.](@drawing:solitary-transit)

[Download the values for this figure](@data:solitary-transit)

## Resolve a modulation

The experiment of [Benjamin1967a](@cite) motivates exciting both neighbours of a carrier. Here the carrier has index eight and each sideband starts at one percent of the carrier coefficient. The two grids use the same interval and duration. Repeat with smaller steps before interpreting the late growth.

[The two neighbours of carrier eight (steepness `0.1`, West order `M = 4`) start at one percent of its amplitude. Two grids test the modulation over eighty periods.](@drawing:sidebands)

[Download the values for this figure](@data:sidebands)
