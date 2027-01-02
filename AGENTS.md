<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with HighOrderSpectral.jl

Begin with the [one-period calculation](README.md) and compare an outward phase before interpreting a round trip. The [manual](docs/manual/manual.typ) and [references](docs/refs.bib) document the canonical surface variables of Zakharov (1968) and the expansion rules of West and coauthors (1987) and Dommermuth and Yue (1987). Preserve the distinction between a common amplitude cutoff and a cutoff on vertical velocity alone.

## Conventions for a repeatable run

Use Julia 1.10 or later in the package project. Declare any direct import in the user's environment. Import time formulas and controllers from WaveTimeSteppers and domain, symmetry and precision helpers from WaterWaveBase. Load HDF5 explicitly for records. Each problem owns mutable arrays and transform plans. Give every concurrent calculation its own problem. Store a copy of each input changed by a mutating call and keep derivative outputs disjoint from the inputs.

Use horizontal positions starting at zero with no duplicate endpoint. The first spectral axis is packed, with the mean at index one. Distinguish the depth `d`, total depth `H=d+η`, crest-to-trough height `H_w`, significant height `H_s`, Hamiltonian `ℋ` and time step `Δt`. Give lengths, time and density consistent units. The two energies and the momentum include density. The signed excess volume stays finite at infinite depth. Momentum on a line is scalar and on a rectangle has two components. The [grid chapter](docs/src/grids.md) explains the endpoint metric.

## Check a change

Run [the travelling train](docs/examples/tut_stokes.jl), [order and precision](docs/examples/tut_zakharov_order.jl), [time integration](docs/examples/tut_time_integrators.jl), [a directional sea with restart](docs/examples/tut_random_sea.jl), [variable bathymetry and viscous damping](docs/examples/tut_variable_bed_hos.jl), [moving surface markers](docs/examples/tut_mel_hos.jl), and [discrete adjoints and offshore coupling](docs/examples/tut_adjoint_coupling.jl). Each script starts a separate experiment. Run its five parts in order in one session.

With the dependencies available in the package environment and `docs/tutorial-env`, use `make tutorials`. Run `make measure` before `make figures` to regenerate the CSVs, numbers and drawings. Set `TOOL` to the WaterWaveDocs directory if it is outside the usual sibling location and run `make docs check`. The build verifies that examples work separately and together. Run the relevant package tests and compare against a single harmonic, independent signed convolution, the known train and the adverse controls in [verification](docs/src/verification.md).

Keep each example in its Julia script, every measured number in the shared tables and every figure in the generator. Match the page names to the Makefile, the public bindings to the [reference](docs/src/reference.md) and the model tags to the catalogue probe. Cite original authors with verified bibliography keys in the manual, pages, models, scripts and docstrings. Use the independent WaterWaveLab authorship header on source files. Give a reproducible input, the observed error, units, cutoff, precision and refinement evidence with any numerical issue.
