<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Count real transforms

Measure the cost of a derivative separately from the cost of diagnostics or rejected trials.

The trace recurrence of [West1987](@cite) needs progressively fewer derivatives at higher trace orders. The integral through the disturbed layer replaces several separate transforms by one. See [counts](@manual) for the construction and the assumptions of the lower bound.

```jldoctest
using HighOrderSpectral
p = HOSProblem(PeriodicDomain(33,2pi); order=3, gravity=1)
u = stokes_wave(p; steepness=0.1).state
du = WaveState(p)
reset_counts!(p)
rhs!(du,p,u)
n = transform_counts(p)
@assert n.forward + n.backward == 10
println(n.forward + n.backward)

# output
10
```

[Measured forward and inverse scalar transform counts compared against the formula total for West rates in one and two dimensions, excluding diagnostics.](@drawing:transform-work)

[Download the values for this figure](@data:transform-work)

## Compare like with like

The cubic calculation on a rectangle takes twelve transforms. The totals count each real scalar channel. They exclude Fourier planning and diagnostics. For orientation on a single desktop processor core, one zero-allocation `West()` call to `rhs!` on 4096 points executes 10 transforms of padded length 8232 in roughly 0.18 ms at order three (20 transforms of length 12348 in 0.57 ms at order five), while 256 by 256 executes 12 transforms on a 525 by 525 grid in roughly 17.9 ms at order three (22 transforms on 784 by 784 in 56.6 ms at order five). Record node counts and order as well as the two counters. The much wider grid for complete outer products can outweigh a small difference in counts. The counter `rhs_evaluations(p)` measures force calls, not transforms. Read all counters before an energy evaluation.
