<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Keep products that can return

Size the temporary grid for the whole nonlinear expression before deciding which intermediate harmonics can be removed.

The sampling argument of [Loan1992](@cite) gives the exact support test in [padding](@manual). For factors of radius `K` and a target of radius `J`, the sample count for a product of `p` factors must exceed `max(2K,2J,pK+J)` on each axis. At target `K`, order `M` of [West1987](@cite) needs at least `(M+1)K+1` nodes. The complete products of [Dommermuth1987](@cite) need `(2M+3)K+1`.

[A harmonic outside the final band can feed it again. The lower diagram shows which endpoint signs the grid identifies.](@drawing:returning-mode)

## Diagnose a false energy source

A product of two fourth harmonics can reach eight and then return to four after another multiplication. Discarding eight first loses its contribution. Retain both signs on the transverse axis too. A single quadrant plus its conjugate loses the wave `cos(x−y)` in interpreting equations (9) and (10) of [Ducrozet2026](@cite).

[The three-node calculation quadruples the energy at a quarter period for unit initial amplitude. Exact projection keeps it constant.](@drawing:alias-energy)

[Download the values for this figure](@data:alias-energy)

The deliberately aliased three-node example in [power](@manual) has a pole at a quarter period when the initial cosine potential amplitude is two. The plotted amplitude is one. The library pads products. The adverse example illustrates what an independent implementation can lose.

## Distinguish a rate mask from a state filter

Multiplying both complete rates by the same orthogonal mask can preserve energy while the inactive coefficients still force the others. A state filter removes that forcing. During the ramp of [Dommermuth2000](@cite) the Hamiltonian depends on time. Check the ramp history before attributing any measured change to aliasing.
