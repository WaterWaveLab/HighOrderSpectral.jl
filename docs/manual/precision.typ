// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= When extra order costs digits <digits>

The cancellation problem of @Nicholls2001a and the comparisons of @Wilkening2015 matter even for waves with a rapidly decaying spectrum. Analyticity controls exact coefficients. Rounding depends also on the intermediate terms used to obtain them.

== Two exact condition tests

Take deep water, $η=b cos(k x)$ and $ψ=exp(i p x)$ with integers $p>k>0$. At $p+k$ the two contributions to $w_2$ are $b p^2/2$ and $-b p(p+k)/2$. Their absolute sum divided by the magnitude of their sum is $(2p+k)/k$. At both output frequencies $r=p±k>0$, the normal-flux kernel $r p-|r| |p|$ vanishes. A small flux can therefore result from subtracting much larger terms.

With a uniform shift $b$ the inverse trace multiplies by $exp(-p b)$ and evaluation by $exp(p b)$. Their degree-$n$ product has factor $sum_(j=0)^n binom(n,j)(-1)^j$, zero for $n>0$. Summing absolute contributions before cancellation gives $exp(2|p b|)$ relative to the linear result. This amplification can grow without any singularity of the final deep-water flux.

== Which quantity is analytic?

For a fixed physical germ sampled at displacement $z=ε b$, the nearest singularity at distance $δ$ from zero sets radius $δ/abs(b)$. For example $sqrt(1-z/δ)$ has a branch point at $δ$. Substituting $ε b cos x$ gives a uniformly convergent binomial series on smaller closed circles, and evaluation at the crest precludes a larger uniform radius. A periodic harmonic example uses $sqrt(1-exp(z-δ+i x))$ with the same closest singularity.

For a *fixed Dirichlet coefficient* under a uniform shift the flux multiplier is instead $p tanh(p(d+ε b))$. Its denominator first vanishes at $p(d+ε b)=±i π/2$, with nonzero numerator. Hence the finite-depth radius is $sqrt(d^2+π^2/(4p^2))/abs(b)$. On every closed parameter circle of radius less than $d/abs(b)$ the real depth is bounded below by a positive constant. Writing the tangent with exponentials bounds it uniformly over integer $p gt.eq.slant 1$. The multiplier divided by $sqrt(1+p^2)$ is then uniformly bounded and Cauchy's formula gives operator analyticity from $H^(s+1)$ to $H^s$. The accumulating single-mode poles prevent any larger radius. In deep water the constant flux multiplier is entire. An external reference can therefore evaluate the finite-depth hyperbolic tangent directly without using the trace recurrence.

== Budgets for truncation and rounding

For a flux bounded by $U_r$ on and inside a circle of radius $r$, Cauchy's coefficient estimate gives a tail from degree $M$ bounded by $U_r q^M/(1-q)$ for $q=abs(ε)/r<1$. In floating arithmetic with unit roundoff $u$, each initial summand in a sequential sum of $m$ terms passes through at most $m-1$ rounded additions. Factoring each as $1+δ$ with $|δ| lt.eq.slant u$ and expanding the product bounds the absolute error by $[(1+u)^(m-1)-1] sum_j |t_j|$ in the absence of overflow and underflow. See @Goldberg1991 and @Higham2002.

Let $e_m$ be the norm of the error in $A_m$ and $r_m$ its residual in @triangle evaluated with the computed traces. On a Euclidean input radius $K$ the trace $A_(m-j)$ is supported up to $(m-j)K$. Parseval bounds $E_j$ there by $((m-j)K)^j$. Multiplication costs at most $‖η‖_∞^j/j!$. Subtracting the two recurrences proves
$ e_m lt.eq.slant ‖r_m‖+sum_(j=1)^(m-1) (‖η‖_∞^j ((m-j)K)^j)/(j!) e_(m-j). $
For the velocity with evaluation residual $s_m$ the same subtraction gives
$ ‖δ w_m‖ lt.eq.slant ‖s_m‖+sum_(j=0)^(m-1) (‖η‖_∞^j ((m-j)K)^(j+1))/(j!) e_(m-j). $
The computed spectra must respect these supports. Otherwise enlarge the radius or account for leaked modes separately.

As a heuristic fit $C q^M+u D s^M$ with positive constants and $0<q<1<s$. The first forward difference is $-C(1-q)q^M+u D(s-1)s^M$. Its first nonnegative index is the ceiling of $log(C(1-q)/(u D(s-1)))/log(s/q)$ clipped to the tested range. Equality gives two neighbouring minima. Do not use this fit as a universal order threshold.

#drawing("precision-floor",caption:[The flux residual on the first thirty-two harmonics eventually rises in ordinary precision. Extra digits restore the decrease over this range.],placement:none) <fig-precision-floor>

For this test fix 48 input harmonics, steepness $0.16$ and measure the first 32 coefficients against the travelling derivative $-i k c hat(η)_k$. Rebuild the conformal reference at each precision. Use `Float32` to expose sensitivity, `Float64` for the first comparison, `Double64` from DoubleFloats for extra digits and `BigFloat` inside a fixed `setprecision` block for a further check. The operation `WaterWaveBase.escalate_precision` rebuilds the workspace and converts the stored values. It cannot restore digits already lost in generating the wave. See @Bailey2005 and @Klower2020 for precision choices.
