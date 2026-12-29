<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# From a spectrum to a directional sea

Prescribe a spectral significant height and test how the occupied modes change with directional spreading.

The JONSWAP law of [Hasselmann1973](@cite) gives a density in frequency. Use angular frequency and the variance convention of [Holthuijsen2007](@cite). The conversion in [spectrum](@manual) multiplies by group velocity on a line and by group velocity divided by wavenumber magnitude on a rectangle with directional spreading.

```jldoctest
using HighOrderSpectral
p = HOSProblem(PeriodicDomain((65,17),(16pi,8pi)); depth=4, gravity=1)
sea = random_sea(p; peak_period=2pi, significant_height=0.1,
                 spreading=4, seed=19871212)
@assert 4 * diagnostics(p,sea.state).eta_rms ≈ 0.1
println(sea.generator)

# output
SplitMix64
```

[The two surfaces (`L_x = 16π`, `L_y = 8π`, `d = 4`, `g = 1`, `H_s = 0.1` in consistent length units) have the same significant height and colour scale. The bottom panel gives each occupied forward mode’s share of directional variance in inverse length units.](@drawing:directional-sea)

[Download the values for this figure](@data:directional-sea)

The stream of [Steele2014](@cite) and [Vigna2015](@cite) draws once per occupied forward mode. Store the grid and band with the seed. With no occupied mode the constructor raises an error. Enlarge the box or extend its resolved frequency range.

## Let harmonics form

The adjustment of [Dommermuth2000](@cite) increases nonlinear forcing over a time `Ta` in simulation units. The [worked sea](tutorial-random-sea.md) includes a single-carrier control. It demodulates harmonics two through five and separates their squared means from the late variance. See [ramp](@manual) for the averaging window and the derivative at the start.

[adjustment-scores](@table)

[The scores use harmonics two through five at West order `M = 6` over periods eighteen to twenty-four. The oscillatory component falls while coherent harmonics persist.](@drawing:adjustment)

[Download the values for this figure](@data:adjustment)
