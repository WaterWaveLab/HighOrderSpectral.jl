<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## Version 0.2.0

Added periodic variable-bathymetry HOS (`VariableBedHOSProblem`) with independent surface and bottom expansion orders following Gouin, Ducrozet and Ferrant (2016) and Liu and Yue (1998), optional surface tension, and diagonal visco-potential free-surface and bottom boundary-layer damping following Dutykh and Dias (2007) and Dutykh (2009), defaulting to `LawsonDP54()` when viscosity is nonzero and checking column wetness at every step.

Added mixed Eulerian–Lagrangian moving surface markers (`MELHOSProblem`, `MELWaveState`, `mel_state`, `mel_reconstruct`, `mel_regrid!`, `mel_step!`) supporting `:eulerian`, `:semi_lagrangian`, and `:lagrangian` marker velocities in one and two dimensions following Fouques and Pákozdi (2020), with Fourier–Newton coordinate inversion and Stokes-drift tracking.

Added exact matrix-free discrete adjoints (`adjoint_action`, `adjoint_action!`, `hos_adjoint_step`, `hos_adjoint_evolve`) with Griewank–Walther binomial checkpointing (`WaterWaveBase.checkpoint_schedule`), interior incident wavefield continuation (`OffshoreHandoff`, `extract_offshore_boundary`), and Ducrozet et al. (2014) nonlinear incident–scattered wave decomposition (`nonlinear_wave_decomposition`).

Expanded the manual (117 pages) and online documentation (23 pages) with three new five-act tutorials (`tutorial-variable-bed-hos`, `tutorial-mel-hos`, `tutorial-adjoint-coupling`), a Blender Cycles three-dimensional mound-refraction rendering, two new animations, updated model cards and compatibility table, and repaired the AGPL-3.0-only wording in `COMMERCIAL.md`.

## Version 0.1.2

Deep-water surface rates, velocities and their linearization now use the
oscillating elevation before forming nonlinear products. This prevents
roundoff from a large mean level from changing the waves or the time steps.
The mean still drives the potential through gravity. Finite-depth calculations
and potential traces at the original reference plane keep the full elevation.

## Version 0.1.1

All four worked tutorials (`tutorial-stokes`, `tutorial-zakharov-order`, `tutorial-time-integrators`, and `tutorial-random-sea`) now ship eight new static SVG illustrations (`train-profile`, `train-momentum`, `order-input`, `order-error`, `step-train`, `step-growth`, `sea-spreading`, and `sea-restart`) and four simulation-based wave animations (`train-motion`, `order-motion`, `step-encounter`, and `sea-passage`) delivered as looping GIFs for the online pages paired with four-panel static key-frame SVG montages in the Typst manual.

## Version 0.1.0

The first release evolves periodic surface elevation and potential on a line or a rectangle at finite or infinite depth. The [catalogue](docs/src/models.md) distinguishes the linear and cubic cases of the consistent equations of West and coauthors (1987), the general consistent rule and the velocity-only rule of Dommermuth and Yue (1987). The [bibliography](docs/refs.bib) accompanies the mathematical derivations.

The solver supplies padded Fourier products, the exact derivative of the finite rates, surface velocities, density-aware balances and symmetry tests. Initial conditions include conformal travelling trains and localized pulses following Clamond and Dutykh (2018, 2013) and seeded JONSWAP seas following Hasselmann and coauthors (1973). Time methods come from WaveTimeSteppers. The HDF5 extension writes native states, deterministic restart histories and HOSM physical records.

The [manual](docs/manual/manual.typ) and [online pages](docs/src/index.md) share four five-part tutorials, a model catalogue, notation, measured tables and figures. The [licence](LICENSE) is AGPL-3.0-only. See also the [commercial option](COMMERCIAL.md).
