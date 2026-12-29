// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Which equations should evolve? <choose>

All four choices use a periodic line or rectangle, a single inviscid irrotational fluid and gravity. The water has uniform density. The atmospheric pressure fixes the Bernoulli constant. The solver intentionally omits built-in spectral filtering, wave-breaking dissipation, wind forcing, variable bathymetry and interior fluid kinematics so that every periodic free-surface calculation remains explicit and unforced. Use the smallest model that resolves the effect under study and keep the same initial Fourier coefficients when comparing models.

Read $G$ as the flat flux multiplier $k tanh(k d)$ and $W$ as the surface vertical velocity kept through amplitude degree $M$. The operation $T_M$ discards higher degrees from its entire argument. West applies that operation after multiplying. Dommermuth and Yue keep every product of the truncated velocity. This difference already matters at order one.

#models()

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
