<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names and conventions

Look up the arguments, returned quantities and units for surface calculations and their checkpoints.

Use the notation of [symbols](@manual) and the call index in [names](@manual). The canonical equations follow [Zakharov1968](@cite). The two truncations are derived in [flux](@manual) from [West1987](@cite) and [Dommermuth1987](@cite). Import time methods and controllers from WaveTimeSteppers and the shared domain and symmetry interface from WaterWaveBase.

[waves](@notation)

[controls](@notation)

## Geometry and states

```@docs
HighOrderSpectral.HighOrderSpectral
PeriodicDomain
HOSProblem
WaveState
West
DommermuthYue
```

## Surface fields and transforms

```@docs
bathymetry
surface_nodes
surface_elevation
surface_potential
spectrum!
physical!
dirichlet_neumann!
dirichlet_neumann
normal_velocity
surface_velocity!
surface_velocity_grid!
velocity_grid
flat_traces!
```

## Rates and linearization

```@docs
rhs!
residual
jacobian_action!
jacobian_action
transform_counts
rhs_evaluations
reset_counts!
```

## Initial waves

```@docs
stokes_wave
solitary_wave
random_sea
wave_regime
```

## Balances and diagnostics

```@docs
excess_volume
volume
kinetic_energy
potential_energy
energy
momentum
conserved_quantities
diagnostics
```

## Time evolution and reversal

```@docs
MeanGauge
potential_shift
time_problem
peak_period
default_tolerances
step!
evolve!
reverse_flow!
time_reversal_check
```

## Records

```@docs
save_state
load_state
open_record
record!
```

## Variable bathymetry and visco-potential damping

```@docs
VariableBedHOSProblem
bed_potential!
visco_potential_damping
```

## Mixed Eulerian–Lagrangian markers

```@docs
MELHOSProblem
MELWaveState
mel_particles
mel_regrid!
mel_rhs!
```

## Discrete adjoints and offshore coupling

```@docs
adjoint_action
adjoint_action!
trajectory_adjoint
OffshoreHandoff
extract_offshore_boundary
nonlinear_wave_decomposition
```
