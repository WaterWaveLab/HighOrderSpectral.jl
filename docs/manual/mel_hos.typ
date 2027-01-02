// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak:true)
= Mixed Eulerian–Lagrangian markers <mel-hos>

A crest covers one wavelength in a period. How far does a speck of foam travel in the same time? A gauge records the surface passing a fixed position. A surface particle visits a succession of positions and samples a slightly different velocity on each visit. Even when the first motion nearly repeats, the second can leave a measurable displacement.

In the train below, five particles start at different phases. During one nonlinear period the mean displacement over all 65 starting positions is about $0.0651$ wavelengths. One must retain the particle labels throughout the measurement.

#animation("hos_mel_markers", placement:none, width:98%, caption:[During one nonlinear period $T$ the crest advances one wavelength $λ$. Five particles trace open paths from hollow to filled circles. The other dots mark the rest of the surface particles. The vertical scale is enlarged.]) <fig-hos_mel_markers>

== From a gauge to a particle

Use a horizontal position $x$ on a periodic line or rectangle and a vertical coordinate $z$ increasing upwards. The fluid fills $-d < z < η(x,t)$ over a flat impermeable bed or extends to infinite depth. The potential $ϕ$ is harmonic. Write $ψ(x,t)=ϕ(x,η(x,t),t)$, and let $V=∇_x ϕ$ and $W=ϕ_z$ denote surface velocities, with the derivatives taken before restriction to the surface. A horizontal gradient of a surface field will be written as $∇$.

A particle on the surface keeps $z-η(x,t)=0$. Differentiating this identity and the trace of $ϕ$ gives the flux per horizontal area and the trace gradient
$ F=η_t=W-V dot ∇η, quad ∇ψ=V+W ∇η. $
Substituting $V=∇ψ-W∇η$ into the flux equation determines both velocities from the same data,
$ W=(F+∇ψ dot ∇η)/(1+|∇η|^2), quad V=∇ψ-W∇η. $ <mel-velocity>

Let the reference label be $ξ$ and write the evolving coordinates as
$ X=ξ+δ(ξ,t), quad Z=η(X,t), quad Φ=ψ(X,t). $
The displacement $δ$ is periodic and includes its spatial mean. When the particle crosses a seam, its lifted position continues smoothly. A wrapped position is useful for plotting but loses whole wavelengths of travel.

Choose the horizontal marker velocity $v=α V$, with $0 lt.eq.slant α lt.eq.slant 1$. A dot denotes differentiation at a fixed label. The kinematic relation gives $dot(Z)=η_t+v dot ∇η=W+(v-V) dot ∇η$. Choose the potential gauge in which Bernoulli's constant at the surface vanishes. Atmospheric pressure then gives
$ ϕ_t=-g Z-(|V|^2+W^2)/2. $
Along the marker, the chain rule first adds $V dot v+W dot(Z)$ to this partial derivative. Substituting the kinematic relation produces
$ dot(δ) &= α V, \
  dot(Z) &= W+(α-1)V dot ∇η, \
  dot(Φ) &= -g Z+(|V|^2+W^2)/2+(α-1)V dot ∇ψ. $ <mel-rates>
The last correction follows from $V+W∇η=∇ψ$. For a fluid particle the advective contribution is the full squared speed, leaving *positive* half the squared speed. This recovers equations (12) and (13) of @Fouques2020. For fixed horizontal coordinates one obtains $dot(Z)=F$ and $dot(Φ)=ψ_t$. The continuous family describes the change of coordinates. The three settings of `velocity_mode` are `:eulerian`, `:semi_lagrangian` and `:lagrangian` for $α=0,1/2,1$, respectively.

== Why the gaps shrink

Consider a smooth steady train moving right at speed $c$, with horizontal surface velocity $V(x-c t)<c$. For a material marker set $q=X-c t$ and $J=partial_ξ X$. Differentiation gives $dot(q)=V(q)-c$ and $dot(J)=V'(q)J$. Along the same path,
$ dif/(dif t) (c-V(q))= -V'(q) dot(q)=V'(q)(c-V(q)). $
Division by the positive relative speed shows that the two factors have a constant ratio. For initially uniform labels this gives
$ J(ξ,t)=(c-V(q(ξ,t)))/(c-V(ξ)). $ <mel-gap>
As a crest overtakes a particle that started near a trough, its forward velocity increases. The numerator shrinks and the gap closes. A horizontal gap between finite labels equals the integral of $J$ between them. A small gap alone says nothing about the density of the incompressible fluid, since only the horizontal projection of a surface interval is being measured.

== Inverting the marker map

The algorithm in @Fouques2020, equations (17) and (18), expands in the vertical and horizontal displacements together. The graph formulation in `MELHOSProblem` uses a different evaluation of the same material boundary conditions. It inverts the horizontal Fourier interpolant, evaluates the existing Eulerian surface operator, then samples the flux and trace gradients at the markers. This construction extends to two horizontal axes. It requires a surface that remains a graph.

=== Fourier evaluation on and between nodes

Let each side have length $L_r$, with $N_r$ distinct labels $ξ_(j,r)=j_r L_r/N_r$. Write $N=product_r N_r$, $κ_(m,r)=2π m_r/L_r$ and choose the representatives $-N_r/2 < m_r lt.eq.slant N_r/2$. For any periodic marker field $f$ its discrete coefficients and interpolant are
$ hat(f)_m=1/N sum_j f_j exp(-i κ_m dot ξ_j), quad
  cal(I) f (ξ)=sum_m hat(f)_m product_r b_(m,r) (ξ_r). $
Use $b_(m,r) (s)=exp(i κ_(m,r) s)$ except at the even endpoint $m_r=N_r/2$, where $b_(m,r) (s)=cos(κ_(m,r) s)$. Both functions give $(-1)^(j_r)$ at that endpoint on the grid. The cosine divides the coefficient equally between the two signs and retains a real field between nodes. Differentiating the product replaces the chosen factor by $i κ_(m,r) b_(m,r)$ or by $-κ_(m,r) sin(κ_(m,r) s)$ at the endpoint. The latter derivative can be large between nodes even though it vanishes at every sample.

The finite geometric sum of grid exponentials is zero unless their mode difference is a multiple of the grid size. At a multiple the sum is $N_r$. Applying this identity in every direction recovers $cal(I) f (ξ_j)=f_j$. In the real packed transform, conjugation reverses all signs. The implementation doubles the positive interior modes of the first axis and takes the real part of the sum. Direct evaluation at $N$ distinct targets costs $O(N^2)$ operations for a fixed number of Newton steps and $O(N)$ extra storage.

=== A global test for a local condition

#proposition[
Let $X(ξ)=ξ+cal(I) δ(ξ)$ with continuously differentiable periodic displacement. On a line, $X'>0$ suffices for a unique smooth inverse up to the available regularity. On a rectangle, the corresponding sufficient condition is $det D X > 0$ everywhere. In either case every point has exactly one inverse modulo the periods.
] <mel-inverse>

#proof[
On the line, integrating the derivative over any nonempty interval proves strict increase. Translation by a period adds exactly that period to $X$. Thus the lift maps the whole line onto itself and the inverse function theorem applies at each point.

On the rectangular torus the inverse function theorem supplies a local inverse at every label. The image is open and, by compactness, closed. Connectedness gives surjectivity. A fibre is discrete and compact, hence finite. Around its points take disjoint neighbourhoods mapped bijectively to neighbourhoods of the target. The compact complement of these neighbourhoods has image avoiding the target. Shrinking the common target neighbourhood to miss that image shows that the number $m$ of preimages is locally constant and therefore constant on the torus.

Write $cal(I)δ=(p,q)$ in label coordinates $(s,r)$. Expansion of the determinant gives
$ det D X = 1+p_s+q_r+partial_s (p q_r)-partial_r (p q_s). $
For the Fourier interpolant the mixed derivatives commute. For continuously differentiable displacements the integral identity follows as well by smooth periodic approximation in the first derivatives. Periodicity removes each divergence from the integral, leaving the area of the box. On the other hand, changing variables on each inverse branch counts that same area $m$ times, since the determinant is positive. Thus $m=1$. Lifting back to the plane fixes a unique representative once the target lift is chosen.
]

The computation checks between nodes as well. Put $C_(i m)=|hat(δ)_(i m)|$ with conjugate multiplicities included. The triangle inequality bounds each displacement derivative by $sum_m C_(i m)|κ_(m,j)|$. If this estimate around the identity is inconclusive, consider a box of centre $y$ and radii $r_l$. Differentiating one more time and integrating along a segment from $y$ bounds the variation of entry $i,j$ by
$ R_(i j)=sum_m C_(i m) |κ_(m,j)| sum_l |κ_(m,l)| r_l. $
For a central matrix $A=D X(y)$ and perturbation $|E_(i j)| lt.eq.slant R_(i j)$, expand the two determinant products. One obtains
$ |det(A+E)-det A| lt.eq.slant
  |A_11|R_22+|A_22|R_11+R_11 R_22
  +|A_12|R_21+|A_21|R_12+R_12 R_21. $
On a line simply subtract $R_11$ from the central derivative. Boxes with insufficient margin are subdivided. A nonpositive or numerically unsafe determinant, or exhaustion of the subdivision budget, causes a `DomainError`. These floating-point tests can reject a nearly singular map. They do not certify a physical overturning event.

=== Returning to horizontal coordinates

Split $cal(I) δ=macron(δ)+tilde(δ)$ into the mean and a periodic fluctuation. Reduce the mean by whole periods for the inversion only. For a uniform target $x_j$ start at $y_0=x_j-macron(δ)$ and solve
$ R(y)=y+tilde(δ)(y)-y_0=0, quad
  (I+D tilde(δ)(y_n)) h_n=R(y_n), quad y_(n+1)=y_n-τ h_n. $
Here $I$ in the linear system is the identity matrix. The Jacobian comes from the differentiated series above. Try $τ=1$ and halve it until the largest absolute residual divided by its corresponding side length decreases. The iteration stops when this scaled residual is at most four times machine epsilon. A stalled iteration raises an error. Global invertibility ensures uniqueness of the solution, while convergence from an arbitrary Newton starting point requires a separate check.

At each inverse label $y_j^*$ take $η_j=cal(I) Z(y_j^*)$ and $ψ_j=cal(I) Φ(y_j^*)$. The operator of @West1987 truncates at a common amplitude order. The alternative of @Dommermuth1987 truncates the vertical velocity before forming its products. In both cases the solver takes the resulting Eulerian elevation rate $F$, differentiates the two traces spectrally, and interpolates these three fields to $X_j$ before applying @mel-velocity and @mel-rates. Products formed there can contain modes outside the resolved band.

The call `mel_regrid!` stores $η_j,ψ_j$ as the new marker values and sets $δ_j=0$. The inverse map is now the identity, so the recovered uniform samples are exactly the ones just stored. By uniqueness of the finite Fourier interpolant, every retained coefficient is unchanged up to rounding. The old labels and their accumulated displacement are lost. This operation cannot restore unresolved content or invert a folded graph.

=== What spectral accuracy means here

#proposition[
Suppose the displacement and a scalar marker field extend as bounded analytic functions to a fixed complex strip about the real periodic box. Assume that the real map has positive Jacobian everywhere. On odd grids refined in all directions, the error in the scalar field reconstructed at any horizontal position decays exponentially with the smallest retained cutoff, apart from the errors of the inverse solve and arithmetic.
] <mel-resolution>

#proof[
Scale each coordinate to period $2π$. Choose a closed strip of positive half-width $σ$ inside the given one, and bound the field there by $C$. For frequency $m$, move each contour by $-i σ op("sgn")(m_r)$. The vertical sides cancel by periodicity, giving a coefficient bound $C exp(-σ sum_r |m_r|)$. Set $K=min_r (N_r-1)/2$. Summing the geometric tails outside the retained rectangle gives a bound $C_1 exp(-σ K)$. Each omitted coefficient reappears once in its residue class on the sampled grid. Thus interpolation costs at most twice the absolute tail. The same argument for the gradient introduces a frequency factor bounded in the tail sum by replacing $σ$ by any smaller positive exponent. The bound holds for every component of $δ$ as well.

Uniform convergence of the derivatives and the positive minimum determinant make the interpolated map invertible for sufficiently large cutoffs by @mel-inverse. Write $X_N$ for this map. Let $X(y)=x$ and $X_N (y_N)=x+e$, using the same lift. The derivative of $X^(-1)$ is bounded by some $L$ on the torus. The mean value bound gives
$ |y-y_N| lt.eq.slant L (‖X-X_N‖_∞+|e|). $
Adding and subtracting $f(y_N)$ now bounds the field error by
$ ‖cal(I) f-f‖_∞+‖∇ f‖_∞ L (‖X-X_N‖_∞+|e|). $
The interpolation terms decay exponentially as claimed. The constant can grow large near a fold. This estimate concerns the change of coordinates at a fixed time. Errors of the truncated evolution and time integration require separate comparisons.
]

== Which energy is conserved?

Use unit density, unit gravity, a line of length $2π$ and infinite depth. Write $G_0$ for the Fourier multiplier $|m|$. At order one the Hamiltonian per unit transverse width is
$ cal(H)_1=1/2 ∫_0^(2π) (η^2+ψ G_0 ψ) dif x. $
The Eulerian West equations at this order are $η_t=G_0 ψ$ and $ψ_t=-η$. Symmetry of the real multiplier gives $dot(cal(H))_1=∫ (η η_t+(G_0 ψ)ψ_t) dif x=0$. The marker calculation uses the same flux and retains the pointwise material kinetic term. The following distinction survives even with no spatial or temporal error.

#proposition[
Take uniform initial labels, $η=0$ and $ψ=A cos x+B cos(2x)$ with real amplitudes $A,B$. The instantaneous rate of the order-one Eulerian Hamiltonian under @mel-rates is
$ (dif cal(H)_1)/(dif t)=π A^2 B. $ <mel-power>
The identity holds for every horizontal speed fraction. It also holds on an odd grid with at least nine nodes. Consequently pointwise material evolution with the truncated flux cannot conserve the corresponding Eulerian Hamiltonian at every finite order.
] <mel-counterexample>

#proof[
At the flat instant put $q=G_0 ψ=A cos x+2B cos(2x)$ and $u=ψ_x=-A sin x-2B sin(2x)$. Substitution in @mel-velocity gives $W=q$ and $V=u$. Differentiating $ψ(X,t)=Φ$ at the moving label and solving for its derivative at a fixed horizontal position gives
$ ψ_t=dot(Φ)-α u ψ_x
       = (u^2+q^2)/2+(α-1) u^2-α u^2=(q^2-u^2)/2. $
The elevation rate at a fixed position is $q$. The term $η η_t$ in the energy derivative vanishes. Expanding the difference of squares and using $cos a cos b-sin a sin b=cos(a+b)$ yields
$ ψ_t=(A^2/2) cos(2x)+2A B cos(3x)+2 B^2 cos(4x). $
Only the second harmonic survives in $∫ q ψ_t dif x$. Its contribution is $2 B (A^2/2) ∫_0^(2π) cos^2 (2x) dif x=π A^2 B$. The sign follows $B$ for $A≠0$.

At this instant the inverse label has derivative $-α u$ in time since $X_ξ=1$. Hence differentiating the discrete reconstruction gives the same advection correction. The factors require modes through four at most, and the final product has degree at most six. An odd grid with at least nine nodes represent the factors exactly. No nonzero mode of the product can contribute to the discrete mean. Thus the computed instantaneous defect is present before any time step is taken.
]

=== The missing derivative

At the same flat instant the first two Hamiltonians have equal values. Their gradients differ. To see this, perturb the surface by $h$ at fixed $ψ$. The first correction to the harmonic potential has boundary value $-h G_0 ψ$, obtained by differentiating its trace. Its vertical derivative is $-G_0 (h G_0 ψ)$. The upward shift of the old vertical velocity contributes $-h ψ_(x x)$ by Laplace's equation. The slope term in the flux contributes $-h_x ψ_x$. Together they give
$ G_1 (h)ψ=-G_0 (h G_0 ψ)-partial_x (h ψ_x). $
The order-two Hamiltonian adds $1/2 ∫ ψ G_1 (η)ψ dif x$. At zero elevation its derivative in $ψ$ vanishes. Moving $G_0$ by symmetry and integrating the second term by parts gives its elevation derivative in direction $h$,
$ 1/2 ∫ ψ G_1 (h)ψ dif x=1/2 ∫ h (u^2-q^2) dif x. $
Taking $h=η_t=q$ contributes $-π A^2 B$, cancelling the rate in @mel-power exactly. Higher homogeneous shape terms have zero first variation at $η=0$. This cancellation concerns one instant. At a general surface the pointwise Bernoulli products and the common amplitude cutoff need not agree.

The tutorial also takes a centred directional difference of each energy with the rates held fixed. At order one the energy along that straight line is quadratic and the centred difference is exact in real arithmetic. At order two the extra term is cubic, so dividing the antisymmetric difference by twice the perturbation leaves an error proportional to its square. The direct integral and the two slopes distinguish a truncation effect from numerical differentiation error. Use `diagnostics` to follow the reconstructed energy and volume. The marker model declares no exact discrete invariants in `conserved_quantities`.

== The drift of a surface particle

The drift calculation appears in section 9 of @Stokes1847, equations (23) and (24) (reprinted on page 207 of the collected papers). The supplement by @Stokes1880, page 324, discusses the choice of a uniform current. Here the mean Eulerian current at a fixed level vanishes. Take a weak progressive wave of amplitude $a$ and phase $θ=k x-ω t$, with $k>0$. Seek a potential proportional to $sin θ$. Laplace's equation gives a vertical factor satisfying $f''=k^2 f$, and impermeability sets $f'(-d)=0$. The linear dynamic condition $ϕ_t=-g η$ at $z=0$ fixes its amplitude, giving
$ η_1=a cos θ, quad
  ϕ_1=(a g)/ω cosh(k(z+d))/cosh(k d) sin θ. $
The kinematic condition $partial_t η_1=partial_z ϕ_1$ now gives $ω^2=g k tanh(k d)$. Write $C=coth(k d)$. The two velocities evaluated at the undisturbed surface are
$ u_1=a ω C cos θ, quad w_1=a ω sin θ. $
At fixed mean position $ξ$, integrate in time with phase $θ=k ξ-ω t$. The zero-mean first displacements are
$ χ_1=-a C sin θ, quad ζ_1=a cos θ. $
These describe an ellipse with semiaxes $a C$ and $a$. Initializing the labels at their actual positions adds time-independent offsets to the first displacements. Such offsets multiply derivatives with zero time mean in the following calculation.

The horizontal velocity at the displaced particle through second order is
$ u_1+u_2+χ_1 partial_x u_1+ζ_1 partial_z u_1. $
The first term averages to zero over $T=2π/ω$. The second-order Eulerian velocity has zero mean by the current convention. Differentiating the potential before setting $z=0$ gives $partial_x u_1=-a k ω C sin θ$ and $partial_z u_1=a k ω cos θ$. Both squared trigonometric factors average to one half. Thus the second-order surface speed and its displacement per period are
$ U_S=(a^2 k ω)/2 (C^2+1)
     =a^2 k ω cosh(2 k d)/(2 sinh^2 (k d)), quad Δ X_S=T U_S. $ <mel-drift>
The numerator identity follows from $cosh^2 s+sinh^2 s=cosh(2s)$. As $d$ tends to infinity, $C$ tends to one, the leading orbit becomes circular and $U_S$ tends to $a^2 k ω$. A start with linear data alone can excite free higher harmonics. Averaging over initially uniform labels removes the nonconstant second harmonics from the displacement test. The formula is a small-amplitude prediction, so its accuracy must be checked again for shallow water or larger waves.

#drawing("hos_mel_clustering", placement:none, width:90%, caption:[The smallest gap lies at the crest after half a period. Circles on the right give the drift for $a=10^(-4)$ against @mel-drift. Diamonds give the order-one energy rate for $A=1/8$ against @mel-power. Squares show the cancellation at order two.]) <fig-hos_mel_clustering>

#pagebreak(weak:true)
== Follow the water in five steps <mel-experiment>

Use a single Julia session with HighOrderSpectral, WaterWaveBase and WaveTimeSteppers. The calculations use Float64, unit density and unit gravity. Lengths, time and gravitational acceleration must have consistent units. The elevation is positive upwards, the depth is positive downwards and the potential has units of length squared per time. Each `MELWaveState` stores the lifted horizontal marker displacement `s.dx` ($X - ξ$), the marker elevation `s.z` ($Z$), and the marker surface potential `s.phi` ($Φ$).

=== Predict the net travel

Choose $a=10^(-4)$ and $k=1$. In deep water @mel-drift predicts a displacement $2π times 10^(-8)$. At finite depth the particle samples a larger horizontal velocity. Keep the same initial fields within each comparison. The fixed grid records fluid motion even though its own displacement is zero. The helper `mel_run!` reuses one time stepper for all the equal steps in each run.

#example("tut_mel_hos-1")

#pagebreak(weak:true)
=== Measure compression at a crest

Use the steady conformal solution of @Clamond2018b, section 5, with $k H_w/2=0.25$ where $H_w$ is crest-to-trough height. The nonlinear period is the wavelength divided by the independently computed speed. Compare the two evolutions after half that period, including the last gap across the periodic seam. The wave in @fig-hos_mel_markers uses the same step length for a full period.

#example("tut_mel_hos-2")

The smallest and largest gaps are about $0.5775$ and $1.7314$ times the initial gap. The maximum Eulerian height discrepancy is about $1.2 times 10^(-8)$. The smaller return error measures the reversibility of one computation. It cannot detect a phase error shared by the outward and return paths. The return test takes the largest absolute difference among displacement, height and potential in these nondimensional units.

=== Test the energy and refine the grid

Choose $A=1/8$ and $B=1/32$. The predicted rate is $π/2048$. Compare @mel-power with the centred energy difference. Then return to the steep train and vary the HOS order at fixed spatial and temporal resolution.

#block(breakable:false)[#example("tut_mel_hos-3")]

The relative energy changes over half a period are about $3 times 10^(-8)$ at order five and $8 times 10^(-15)$ at order eleven. The final comparison keeps order eleven and 480 steps fixed. It evaluates both Fourier sums at the same 512 positions. Increasing the marker count from 17 to 65 in increments of eight reduces the maximum difference from the 81-marker solution from $2.2 times 10^(-4)$ to about $9 times 10^(-14)$. This near-geometric decay is consistent with @mel-resolution. The finer numerical solution still contains temporal and amplitude truncation errors.

#block(breakable:false)[
=== Regrid while the labels remain valid

The first test takes $X=ξ+0.13 cos(8ξ)$. Consecutive samples on 16 points have gaps at least $2π/16-0.26>0$, but the minimum derivative is $1-8 times 0.13=-0.04$. In two dimensions the map $(s,r) mapsto (s+1.1 sin r,r+1.1 sin s)$ has diagonal derivatives equal to one and determinant $1-1.21 cos s cos r$, negative at the origin. Both violate the orientation requirement. Redistribute a copy of the valid train and compare its samples with the original Eulerian reconstruction.

#example("tut_mel_hos-4")
]

*When to redistribute.* A marker can be ordered and still give a poor sample of a short wave. For instance, take $X(ξ)=ξ+b sin(q ξ)$ on a line of length $2π$, with positive integer $q$. The smallest derivative is $1-|b|q$. As it approaches zero from above, the maximum inverse derivative $1/(1-|b|q)$ amplifies position errors. At the opposite phase the wide gaps undersample the wave. One can check this directly with a single mode of integer wavenumber $m$. At fixed $m$ and small $b$ its marker values satisfy
$ exp(i m X(ξ))=exp(i m ξ)
  + (m b)/2 (exp(i(m+q)ξ)-exp(i(m-q)ξ))+O(b^2). $
Indeed, expanding the exponential to first order leaves $i m b sin(q ξ)$ times the carrier. A wave resolved in horizontal coordinates can therefore already lose the upper sideband on the marker grid. Watch the high modes of `s.z` and `s.phi` as functions of the labels as well as the extreme gaps. Regrid before information is lost. If the objective is particle drift, repeat with more labels instead.

#block(breakable:false)[
=== Choose a marker speed for crossing waves

Use a square of side $2π$ with wavevectors $(1,1)$ and $(2,-1)$. Their lengths are $sqrt(2)$ and $sqrt(5)$, so the deep-water frequencies are $2^(1/4)$ and $5^(1/4)$. For an elevation component $a cos(k dot x)$ the initial surface potential is $(g a/ω) sin(k dot x)$. Compare the same physical surface after ten steps, once for each horizontal speed.

#example("tut_mel_hos-5")
]

The input combines two linear modes and then evolves them with the nonlinear equations. The travel reported here is the largest straight-line displacement in the horizontal plane, measured on the lift. It is nearly proportional to the speed fraction over this short interval. Proportionality need not persist because the paths sample different positions. After time $0.2$ the largest difference between reconstructed heights is about $3.5 times 10^(-9)$, even though the full-speed markers move about $0.00337$ length units. The comparison is meaningful because the three reconstructions use the same horizontal grid.

To measure drift, follow full-speed markers without redistributing them. To compare with a stationary instrument, sample the reconstructed graph at its fixed horizontal position. When marker spacing or the Fourier tail indicates loss of resolution, repeat the calculation with finer spacing and a smaller step before interpreting the record.

#pagebreak(weak:true)
