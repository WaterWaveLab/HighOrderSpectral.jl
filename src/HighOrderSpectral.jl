# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    HighOrderSpectral

Fourier Galerkin High-Order Spectral evolution of nonlinear surface water waves
in one or two horizontal dimensions and any floating-point precision, covering
inviscid flat-bed gravity waves (`HOSProblem`), uneven bathymetry with
capillarity and visco-potential damping (`VariableBedHOSProblem`), moving
mixed Eulerian–Lagrangian surface markers (`MELHOSProblem`), and exact discrete
adjoints, binomial checkpointing, and offshore boundary handoffs.

Horizontal coordinates are periodic on `[0, Lx)` (or `[0, Lx) x [0, Ly)`).
Depth, lengths, gravity, and time must use mutually consistent units. Surface
spectra use Fourier-series (`1/N`) normalization so that `state.eta[1]` is the
spatial average. Choose odd node counts (for example `33, 65, 129`) for a
strict translation-invariant band with exact horizontal momentum conservation.

The surface expansion follows [West et al. (1987)](@cite:West1987) and
[Dommermuth and Yue (1987)](@cite:Dommermuth1987), the uneven-bed and
visco-potential extensions follow [Liu and Yue (1998)](@cite:Liu1998a),
[Gouin et al. (2016)](@cite:Gouin2016a), [Dutykh and Dias (2007)](@cite:DutykhDias2007),
and [Dutykh (2009)](@cite:Dutykh2008a), moving surface markers follow
[Fouques et al. (2020)](@cite:Fouques2020), and offshore wave decomposition
follows [Ducrozet et al. (2014)](@cite:Ducrozet2014).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(65, 2pi); order=5, gravity=1);

julia> wave = stokes_wave(p; steepness=0.1);

julia> period = peak_period(p, wave.state);

julia> run = evolve!(wave.state, p, period);

julia> run.time == period && diagnostics(p, wave.state).finite
true
```
"""
module HighOrderSpectral

import FFTW
using LinearAlgebra: mul!
using PrecompileTools: @setup_workload, @compile_workload
import WaterWaveBase as B
import WaterWaveBase: bathymetry, surface_nodes, surface_elevation, surface_potential,
    dirichlet_neumann, normal_velocity, excess_volume, volume, kinetic_energy,
    potential_energy, energy, momentum, conserved_quantities, diagnostics, step!, evolve!,
    reverse_flow!, time_reversal_check,
    residual, jacobian_action, wave_regime
import WaveTimeSteppers as W
import WaveTimeSteppers: TimeStepper, adaptive_step!, interpolate!, current_time, components,
    LawsonRK4, LawsonCashKarp54, Relaxation, EvolutionRestart, PIController

export PeriodicDomain, HOSProblem, WaveState, West, DommermuthYue
export spectrum!, physical!, rhs!, dirichlet_neumann!, surface_velocity!, surface_velocity_grid!
export jacobian_action!, velocity_grid, flat_traces!, transform_counts, rhs_evaluations, reset_counts!
export MeanGauge, potential_shift, time_problem, peak_period, default_tolerances
export stokes_wave, solitary_wave, random_sea
export save_state, load_state, open_record, record!
export bathymetry, surface_nodes, surface_elevation, surface_potential, dirichlet_neumann, normal_velocity
export excess_volume, volume, kinetic_energy, potential_energy, energy, momentum, conserved_quantities
export diagnostics, step!, evolve!, reverse_flow!, time_reversal_check
export residual, jacobian_action, wave_regime

include("transforms.jl")
include("domain.jl")
include("problem.jl")
include("operators.jl")
include("evolution.jl")
include("initial/conformal.jl")
include("initial/stokes.jl")
include("initial/solitary.jl")
include("initial/random.jl")
include("tangent.jl")
include("interface.jl")
include("time/bridge.jl")
include("time/wts_compat.jl")
include("time/evolve.jl")
include("diagnostics.jl")
include("output.jl")
include("show.jl")
include("precompile.jl")
include("variable_bed.jl")
include("mel_hos.jl")
include("adjoint_coupling.jl")

end
