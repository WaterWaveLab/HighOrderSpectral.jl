// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Waves with a known speed <stokes>

A periodic train of @Stokes1880 makes a useful test because its phase can be predicted before the time integration starts. The steady solve uses the full gravity-wave boundary conditions. A residual of the truncated evolution on the projected train can therefore persist as the time step tends to zero.

== Fixing the height

Use $k^(-1)$ and $sqrt(g/k)$ as units in the conformal formulation of @Clamond2018b, sections 5.3 to 5.5. Parametrize the free boundary by $(x(α),y(α))$ with mean $x_α=1$ and period $2π$. Write $y=U+δ$, with $U$ zero at the trough and $U(0)=h=k H_w$. The effective conformal depth is $l=k d+macron(y)$. Define $C$ by $C_m=|m| coth(|m| l)$ for nonzero modes and $C_0=1/l$ with the deep limit zero. A vertical harmonic with zero displacement at the bed has a hyperbolic sine profile. Taking its top derivative and using the Cauchy–Riemann equations gives
$ x_α=1+C(y-macron(y)), quad
 macron(y)=-sum_(m≠0) C_m |hat(y)_m|^2. $
The second identity is exactly $overline(y x_α)=0$. Solve this scalar depth equation at every iterate. The derivative of $C_m$ with respect to $l$ is $m^2-C_m^2$, fixing the Newton denominator.

To see the profile equation let $J=x_α^2+y_α^2$. The relative potential is linear in $α$, so Bernoulli gives $(B-2y)J=c^2$. The reciprocal of $x_α+i y_α$ is analytic in the conformal fluid for a regular map, with real bed values. Its real and imaginary boundary values are $(B-2y)x_α/c^2$ and $-(B-2y)y_α/c^2$. For any such pair the nonconstant real part is $C$ applied to a primitive of the imaginary part by the same harmonic calculation. Here that primitive is $(-B y+y^2)/c^2$. Equating the nonconstant components and expanding $y=U+δ$ yields
$ [(B-2δ) C-r]U=U C U+C(U^2)/2+"constant", quad r=(k d+δ)/l. $ <train>
Take $r=1$ in deep water. Subtract the trough equation from the crest equation. With $[f]=f(0)-f(π)$ the result is
$ B=2δ+(h(r+(C U)(0))+[C(U^2)]/2)/[C U]. $
Let $tilde(k)$ denote the unnormalized fundamental conformal wavenumber; the trough is at $π/tilde(k)$ before normalizing the conformal period, as the starting cosine verifies in @Clamond2018b, equation (5.5). The terms in @train then give each nonconstant new coefficient by division by $(B-2δ)C_m-r$. Subtract the new trough and rescale the new crest to $h$. This constrained fixed point is related to the nonlinear iteration of @Petviashvili1976. It does not guarantee convergence near a limiting crest.

Integrating Bernoulli after multiplying by $x_α/J$ gives $c^2=B/overline(x_α/J)$. Check $x_α>0$, the tail of the Fourier series and the pointwise residual $c^2/J+2y-B$. Double the quadrature for the physical coefficients of $y$ and $ψ=c(x-α)$, using the weight $x_α$ and exponential $exp(-i m x(α))$. At zero height use the linear speed. For a fifth-order comparison with @Fenton1985 use the author's erratum, volume 113, p. 438. The power in equation (11) is $cos^j (k x)$ and the denominator in $A_(5 5)$ includes the factor 64.

== A localized wave in a periodic cell <transit>

Use depth and $sqrt(g d)$ as units now. Follow @Clamond2013 and @Dutykh2013b. In a conformal cell of period $A$ set $C_0=1$ and $C_k=k coth k$ at positive $k=2π m/A$. With $x_α=1+C y$ the reciprocal-map calculation above, imposing the isolated far-field constant, gives
$ (F^2-C^(-1)) y=C^(-1)(y C y)+y^2/2=:N(y). $
At the prescribed crest $a$ obtain $F^2=((C^(-1)y)(0)+N(y)(0))/a$. Divide each nonlinear coefficient by $F^2-1/C_k$, then rescale the crest. Require $F^2>1$. The physical length fixes $A(1+macron(y))=L/d$ by integrating the Jacobian. A positive mean therefore shortens the conformal period. On a finite cell evaluate $b^2=overline((F^2-2y)J)$ and test constancy of the integrand. Periodicity of the potential requires zero net jump of $c x-b α$, giving $c=b/(1+macron(y))$. The difference from the isolated speed is the return current. Use the returned `speed` for a transit and `isolated_speed` for comparison with a Froude table.

In the linear tail continue $k$ to $i κ d$. The symbol becomes $κ d cot(κ d)$, so the root in $(0,π/2)$ obeys $F^2=tan(κ d)/(κ d)$, correcting @Clamond2013, equation (3.1b). Its right side tends to one and increases since $x-sin x cos x$ has derivative $2sin^2 x$. Two opposite sequences of image tails sum geometrically to $2C_* exp(-κ d A/2)/(1-exp(-κ d A))$ for a fitted tail coefficient $C_*$. This is an estimate. Increase both length and resolution to check it. In section 3.1 of that paper the crest-frame speed in units $sqrt(g d)$ follows from $sqrt(F^2-2a)$ with the data in the first table, about $0.50969$. The quoted $0.4$ uses the wave speed as unit.

#drawing("solitary-transit",caption:[The same finite-depth pulse (amplitude $0.12 d$, West order $M=6$) travels through two periodic cells. The lower curves subtract the starting elevation after one transit.],placement:none) <fig-solitary-transit>

== Neighbours of the carrier

For a Benjamin–Feir experiment following @Benjamin1967a choose a box containing eight wavelengths. Start from a train at steepness $0.1$. Give harmonics seven and nine one percent of the carrier elevation amplitude with right-going linear potential. Measure both magnitudes against the starting carrier over eighty carrier periods and repeat on 129 and 193 nodes. The modulation probes a physical instability mechanism. Agreement of the two curves tests resolution over this interval. A comparison with a linearized spectrum as in @Deconinck2006 requires a separate eigenvalue calculation.

#drawing("sidebands",caption:[The two neighbours of carrier eight (steepness $0.1$, West order $M=4$) start at one percent of its amplitude. Two grids test the modulation over eighty periods.],placement:none) <fig-sidebands>
