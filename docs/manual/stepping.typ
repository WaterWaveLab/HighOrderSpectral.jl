// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Choosing a time step <step>

The fastest linear wave is often much faster than the change in a crest. WaveTimeSteppers integrates the linear motion analytically. The remaining work is to resolve the nonlinear forcing in time. The call in @first-wave uses the Lawson Cash–Karp pair. Go directly to @control for its tolerances and clock. The numerical resonance in the next chapter shows why both clocks still matter.

== Exact motion of a Fourier pair

Write $u'=L u+N(t,u)$, with $N$ the nonlinear remainder of the chosen rates. The `PairLinear` block and its square are
$ L_k=mat(0,μ_k;-g,0), quad L_k^2=-ω_k^2 I. $
Summing the even and odd terms of the exponential gives $E_k (h)=cos(ω_k h)I+sin(ω_k h)L_k/ω_k$. The continuous quotient at zero is $h$. Consequently $E_0 (h)(a,b)=(a,b-g h a)$, a nilpotent shear. Removing the mean potential after every stage would lose that history.

The optional `MeanGauge` holds $(η,ψ_*,z)$ with $z(0)=0$. Retain the full linear block, put just the mean nonlinear potential rate into $z'$ and zero that component in the nonlinear rate of $ψ_*$. Addition of $z$ to the constant coefficient recovers the original equation since every occurrence of potential in the nonlinear rate is differentiated or annihilated by a flat multiplier. The error controller excludes this scalar quadrature. Decoded states already include it. Read `potential_shift` on the stepper to inspect its contribution. Use the wrapper with a supported one-step Lawson formula.

== One integral, two quadratures

Multiplying the equation by $E(-s)$ and integrating gives
$ u(t+h)=E(h)u(t)+h ∫_0^1 E((1-θ)h) N(t+θ h,u(t+θ h)) dif θ. $ <duhamel>
The change of variable of @Lawson1967 applies a Runge–Kutta tableau to $E(-s)u(t+s)$. Its stages are
$ U_i=E(c_i h)u+h sum_(j<i) a_(i j) E((c_i-c_j)h)N_j. $
Here $N_j=N(t+c_j h,U_j)$. Replace $c_i$ by one and the row by the advancing weights for the endpoint. A second set of weights gives the embedded difference on the same stages. Examples include the pairs of @Bogacki1989, @Cash1990, @Dormand1980, @Tsitouras2011 and @Verner1978. The explicit order conditions come from the derivatives of this transformed equation, as in @Butcher1964 and @Hairer1993a.

In @Tsitouras2011, Table 1, the row printed as companion weights sums to about $2/66$. For the first six entries subtract those numbers from the advancing weights, then use $1/66$ for the seventh companion weight. Indeed the first six differences sum to $1/66$ and the seventh advancing weight is zero. The last difference must be $-1/66$ to annihilate a constant force. Check the reconstructed weights $b$ against the fourth-order identities with tableau matrix $A$ and $c=A bold(1)$. The moments $b^⊤ c^j$ are $1/(j+1)$ for $j=0,…,3$ with componentwise powers. The products with $A c$, $c ⊙ (A c)$ componentwise, $A(c^2)$ and $A^2 c$ give respectively $1/6,1/8,1/12,1/24$.

Exponential Runge–Kutta methods instead integrate approximations to the force under the kernel in @duhamel. Write $φ_j (z)=sum_(l=0)^∞ z^l/(l+j)!$. The stages of @Cox2002 give the fourth-order formula used in @step-resonance. See @Hochbruck2005 and @Hochbruck2010 for the distinction between classical and stiff order. The golden-node companion of `ETDRK43` and the seven-call `ETDRK54` are derived in the WaveTimeSteppers mathematical manual. The endpoint-reusing alternative is `ETDRK54FSAL`. Compare @Balac2013a for the zero-linear-limit family and @Luan2014 for stiff order conditions.

The six-stage ETD35 in @Whalen2015, Table 2, requires $-467$ in place of $-497$ on the second function in the third weight. The missing 30 changes the value of that weight already at zero. The correction alone cannot validate fifth order on noncommuting systems. The WaveTimeSteppers manual gives the countercheck $x'=x$, $y'=x+y$ with $L=op("diag")(0,1)$ and $N=(x,x)$. The exact solution from $(1,0)$ has $y=t exp(t)$ and the leading endpoint error at one is $-exp(1)/(11520 n^4)$ on $n$ equal steps. This distinction matters for coupled surface equations.

== The accepted clock <control>

Use `evolve!` for a complete interval. Its default pair is Lawson Cash–Karp 5(4) with relative tolerance $10^(-6)$, a proportional-integral controller, initial step $P/32$ and upper proposal $P/16$ before relaxation adjustments. Here $P$ comes from the largest weighted oscillating linear-energy mode. If $E_"osc"$ sums $g |hat(η)|^2+μ |hat(ψ)|^2$ over nonzero modes with Parseval weights, the two absolute scales at relative tolerance $r$ are $r sqrt(E_"osc"/(2g))/100$ and that value times $g P/(2π)$. They have different dimensions. Specify a period for a prescribed clock. A still surface has no spectral peak.

For an estimator of size $C h^q$ divided by its tolerance, the proportional prediction is $h_"new"=α h thin "err"^(-1/q)$. A proportional-integral law also uses the previous accepted error to moderate changes, following @Gustafsson1988, @Soderlind2002 and @Soderlind2003. The optional `SteadyController` keeps a proposal inside a dead zone, reducing recomputation of matrix functions. See @Hairer1996 and @Soderlind2006. For estimator power $q$ the default PI rule proposes a multiplier $0.9 e_n^(-3/(5q)) e_(n-1)^(1/(5q))$ before limits, with positive scaled errors $e_n$. The steady rule holds the step when the proportional multiplier lies between $0.95$ and $1.2$.

A rejected trial must leave the wave, the adjustment clock and the accepted history unchanged.

If output shortens $h$ to $θ h$ but the update multiplies the *uncut* proposal by the resulting error factor, substitution gives a next predicted error $(α/θ)^q$ instead of $α^q$. With no cap the next step fails for $θ<α$. Prefer `saveat` and compare the final physical times. For fixed steps supply `step` and leave tolerances and controllers unset.

#drawing("method-work",caption:[The upper panel counts all real transforms at West order $M=5$ and shows the change under further reference refinement. The lower panel counts rejected trials as the relative tolerance tightens from $10^(-4)$ on the left to $10^(-8)$ on the right.],placement:none) <fig-method-work>

The comparison ends at $4π$ for the order-five train, uses relative tolerances from $10^(-4)$ to $10^(-8)$ and counts both successful and rejected work. The reference uses `LawsonVerner(8)` at relative tolerance $10^(-12)$ and absolute tolerance $10^(-14)$. The dotted level measures the change when those two tolerances are divided by ten. It estimates sensitivity to the reference and gives no rigorous error bound.

== Subtracting slow forcing <subtraction>

The modified integrating factor of @Eichwald2013 and the generalized version of @Krogstad2005 subtract a low-degree time polynomial. On one step set
$ P(s)=sum_(j=0)^r s^j p_j/j!, quad B(s)=sum_(j=0)^r s^(j+1) φ_(j+1)(s L) p_j. $
Indeed the exponential series integrated against $τ^j/j!$ gives $s^(l+j+1)/(l+j+1)!$ for the $L^l$ term by $j$ integrations by parts. Thus $B'=L B+P$ with $B(0)=0$. Substitution of $u=E(s)z+B(s)$ gives $z'=E(-s)(N-P)$. The convolution cancels from the embedded difference. A linear unforced wave retains its exact shear and rotations.

For `GeneralizedLawson` take the current and preceding accepted forces. With signed intervals $H,J$ and backward slopes $a=(N_n-N_(n-1))/H$, $b=(N_(n-1)-N_(n-2))/J$, the interpolant is
$ N_n+s a+s(s+H)(a-b)/(H+J). $
Substitution at $0,-H,-H-J$ recovers the data. At equal steps the quadratic coefficient is the second difference divided by $2 H^2$. This checks equations (III.50) and (III.53) of @Eichwald2013, including the unequal-step denominator. Begin at degree zero and add one degree when the corresponding accepted value exists.

For `ModifiedLawson` the implementation uses a cubic Hermite interpolant of the preceding interaction-frame state. Transport both endpoints to the current frame, restore the gauge for the secant, and denote the left and right slopes by $A,W$ and the secant by $S$. Write the interpolant at the right as $z_0+s W+s^2 X/2+s^3 Y/6$. Matching its value and slope at $-H$ gives $S=W-H X/2+H^2 Y/6$ and $A=W-H X+H^2 Y/2$. Solving yields
$ X=(2A+4W-6S)/H, quad Y=6(A+W-2S)/H^2. $
Differentiating $E(s)z'(s)$ at zero gives $X+L W$ and $Y+2L X+L^2 W$. Use their force components. Start with the constant at most. Both implementations limit subtraction to resolved modes with sufficiently slow forcing and bounded successive contributions. Reuse only accepted data. No extra force evaluation is needed to change a polynomial on a trial.

#theorem[On a fixed finite band, suppose the solution remains in a compact smooth region, the polynomial coefficients remain bounded and the transformed nonautonomous tableau has order $p gt.eq.slant 3$ with a companion of order $p-1$. On a monotone mesh of bounded duration the advancing solution has error $O(h_"max"^p)$ and the unrelaxed local difference is $O(|h|^p)$.]
#proof[
Boundedness for smooth exact histories follows from the mean value formula for first differences, and from integrating the second derivative over the two adjacent intervals for $(a-b)/(H+J)$. Its norm is at most half the maximum second derivative because the distance of two uniform points on the adjacent intervals averages $(|H|+|J|)/2$. In the Hermite formulas expand the left slope and the secant at the right through second order with bounded third derivative of the slope. The constant terms cancel in both numerators, the linear terms cancel in the second, and the residuals after division are bounded. An endpoint defect $O(|H|^(p+1))$ contributes $O(|H|^(p-2))$ at worst to $Y$ after forming the secant. For successive computed intervals the slope differs from its local exact-flow average by $O(|H|^p)$, so the divided second difference gains at most $O((|H|^p+|J|^p)/(|H|+|J|))$. These estimates also give a bounded induction for sufficiently small maximum step starting with the constant choice. Bounded modal projections preserve the estimates on this fixed space.

Freeze that accepted polynomial on a trial. The exact endpoint is independent of the polynomial by substitution. All required transformed derivatives are uniformly bounded on the compact region. The order identities therefore bound the advancing local error by $C |h|^(p+1)$ and the companion error by $C |h|^p$. Compare each computed step with exact flow from its own left endpoint. If the exact flow has Lipschitz factor $exp(Λ |h|)$, iteration bounds the global error by $C exp(Λ T) T h_"max"^p$. The polynomial need not be the same on the two trajectories. The argument gives no bound uniform in the spatial cutoff.
]

An estimator can lose its leading term. With comparable preceding lengths and quadratic subtraction the residual along a smooth solution is $O(h^3)$ when the force derivatives have errors $O(h^2)$ and $O(h)$ respectively. Integrating over one step then gives an $O(h^4)$ difference even for a third-order advancing pair. For the Bogacki–Shampine pair the advancing weights on nodes $0,1/2,3/4,1$ integrate the cubic monomial with moment $11/48$ instead of $1/4$. Thus $y'=t^3$ has global error $-h^3/48$ at one. For the advancing-minus-companion weights $(-5/72,1/12,1/9,-1/8)$ the moments of degrees zero through three are $0,0,-1/24,-13/192$. With unfiltered quadratic extrapolation at equal steps the remaining monic cubic is $θ(θ+1)(θ+2)$ in step coordinates. Its weighted difference is $-37/192$. With the Hermite history the last secant includes the local error $-h^3/48$. Substitution into $Y$ gives $6t-11h/4$ at the current time $t$. The residual cubic has quadratic coefficient $11/8$, so its weighted difference is $-13/192-11/(8 times 24)=-1/8$. Multiplication by $h^4$ gives the two signed estimates after startup.

== Which chord preserves the phase? <chord>

Relaxation following @Ketcheson2019 and @Ranocha2020 selects a nontrivial root of $cal(H)(u+γ Δ u)-cal(H)(u)=0$ and advances the clock by $γ h$. For the squared norm, the energy change on p. 2854 of @Ketcheson2019 must subtract the starting squared norm, so that zero is the trivial root. Subtracting the provisional endpoint instead forces a root at one. A projection at unchanged time, as studied by @Ranocha2026, has a different accuracy argument. Use `Relaxation` only for autonomous West runs without adjustment.

Let the proposal be $E(h)(u+v)$. Physical and interaction chords at time $γ h$ are $u+γ(E(h)(u+v)-u)$ and $E(γ h)(u+γ v)$. In the linear energy norm on nonzero modes the group is isometric. For $0 lt.eq.slant γ lt.eq.slant 3/2$ their difference is bounded by
$ abs(γ(1-γ))(1/2 h^2 norm(L^2 u) + abs(h) norm(L v)). $
Indeed linear interpolation of $E(s h)u$ at zero and one has the second divided-difference bound $(1/2) h^2 norm(L^2 u)$ including extrapolation. Integrating $h L E(s h)v$ from $γ$ to one gives the other term. On one progressive linear mode with $v=0$ the relative difference equals $|1-γ+γ exp(-i ω h)-exp(-i γ ω h)|$.

For a smooth invariant and a proposal of local order $p$, the chord defect at one is $O(h^(p+1))$. Expand at zero and use the exact invariance to eliminate the first derivative. The derivative at one is $h^2 cal(H)''[F,F]/2+O(h^3)$. If the curvature stays away from zero, continuity and a derivative bound in a neighbourhood of one yield a root $γ=1+O(h^(p-1))$ for small steps. Interpolating the exact orbit on the chord costs $O(|γ(1-γ)|h^2)$ and the proposal costs $O(h^(p+1))$. The preceding stability sum applies at the adjusted times. A small invariant defect on its own says little about the phase.
