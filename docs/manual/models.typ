// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Which equations should evolve? <choose>

All six choices use a periodic line or rectangle, a single irrotational fluid and gravity. The water has uniform density. The atmospheric pressure fixes the Bernoulli constant. The four flat-bed inviscid solvers intentionally omit built-in spectral filtering and wave breaking so that every periodic free-surface calculation remains explicit and unforced, while the variable-bathymetry and mixed Eulerian–Lagrangian extensions add uneven beds, visco-potential damping and moving surface markers under the same API. Use the smallest model that resolves the effect under study and keep the same initial Fourier coefficients when comparing models.

Read $G$ as the flat flux multiplier $k tanh(k d)$ and $W$ as the surface vertical velocity kept through amplitude degree $M$. The operation $T_M$ discards higher degrees from its entire argument. West applies that operation after multiplying. Dommermuth and Yue keep every product of the truncated velocity. This difference already matters at order one.

#models()

== Feature compatibility across problem types

The three problem types share `PeriodicDomain`, `evolve!`, `step!`, `adaptive_step!`, `TimeStepper`, `diagnostics`, and generic floating-point precision (`Float32`, `Float64`, `Double64`, and `BigFloat`). Their specialised capabilities differ as summarised below so that you can see at a glance which workflows apply to each problem type.

#block(breakable: false)[
#set text(size: 8.8pt)
#set par(justify: false)
#table(
  columns: (29%, 23%, 27%, 21%),
  align: (left, left, left, left),
  inset: (x: 4pt, y: 4.5pt),
  [*Capability*], [*Flat-bed* (`HOSProblem`)], [*Uneven bed* (`VariableBedHOSProblem`)], [*Moving markers* (`MELHOSProblem`)],
  [Bed geometry], [Flat or deep], [Periodic uneven bed], [Flat or deep],
  [Capillarity and viscosity], [No (inviscid gravity)], [Yes (`surface_tension`, `viscosity`)], [No (inviscid gravity)],
  [Time stepping (`evolve!`, `step!`)], [Fixed and adaptive], [Fixed and adaptive], [Fixed and adaptive],
  [Exact invariants (`conserved_quantities`)], [Volume, energy, odd-grid momentum (`West`)], [Inviscid volume and energy (`West`)], [Monitored via `diagnostics`],
  [HDF5 restart (`save_state`, `open_record`)], [Yes], [No (state arrays only)], [No (marker arrays only)],
  [Discrete adjoints and checkpointing], [Yes (@adjoint-coupling)], [Not yet], [Not yet],
  [Offshore coupling and scattered split], [Yes (@adjoint-coupling)], [Not yet], [Not yet],
)
]

== A clock for every mode

The construction in @Dean1991 starts from incompressibility and potential flow. The velocity is the full gradient of $ϕ$, hence $Δ ϕ+ϕ_(z z)=0$ with $Δ$ horizontal. The bed imposes $ϕ_z (-d)=0$. A mode of horizontal wavevector $ξ$ and magnitude $k=|ξ|>0$ therefore has profile $cosh(k(z+d))/cosh(k d)$ for unit trace at zero. In deep water finite kinetic energy selects $exp(k z)$. The derivative at zero has multiplier $μ_k=k tanh(k d)$ or $k$ in the limit. The constant mode extends as a constant.

On linearizing the material surface and constant-pressure conditions one gets $η_t=G ψ$ and $ψ_t=-g η$, where $G$ has multiplier $μ_k$. Differentiating the first equation gives $η_(t t)+g G η=0$. A positive-frequency progressive mode has $ψ=-i g η/ω$ with $ω=sqrt(g μ_k)$. This fixes both phase and sign.

#model("hos-linear")

== Interactions through three factors

Use cubic rates when the leading nonlinear frequency shift or the interaction of four wave amplitudes matters. The proof in @cubic explains why a quartic energy has cubic rates.

#model("hos-cubic-zakharov")

== A common cutoff on both rates

Compare consecutive orders when higher bound harmonics affect the observable. At order two this choice retains quadratic rates. At order one and three the preceding entries describe the same rule.

#model("hos-west")

== Retaining the outer products

Choose this version to reproduce an experiment that truncates the vertical velocity alone. The mean test in @volume distinguishes the choices even when the visible crests agree.

#model("hos-dommermuth-yue")

== Uneven beds and viscous damping

Use `VariableBedHOSProblem` when submerged shoals, bottom ripples or viscous boundary-layer attenuation modify the wave field, as derived in @variable-bed-hos.

#model("hos-variable-bed")

== Moving surface markers

Use `MELHOSProblem` when steep crests benefit from natural marker clustering or when Lagrangian Stokes drift is required, as derived in @mel-hos.

#model("hos-mel")
