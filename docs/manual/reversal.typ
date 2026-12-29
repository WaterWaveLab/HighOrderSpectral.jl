// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= What a round trip can miss <return>

An exact round trip can hide a wrong speed. Use the outward angle in @first-wave before attempting a reversed leg.

The water-wave reversal experiments of @Fructus2005 and @Clamond2007 test accumulated error without a full reference solution. They are most informative beside an independent phase measurement. Reversibility also constrains which powers of the step can appear. See @Hairer2002, @Hairer2003 and @Duran1998 for the geometric background.

== Reversing the equations and the step

Let $R(η,ψ)=(η,-ψ)$. Every flat trace and vertical velocity is linear in $ψ$ at fixed $η$. The elevation rate is odd and the potential rate even. Thus $F(R u)=-R F(u)$ for the full autonomous equations, both truncations and any fixed projection commuting with $R$. Uniqueness gives $R S_t R=S_(-t)$ for their flows $S_t$ wherever these exist. An imposed ramp would also have to run backwards.

For a Lawson step $R L R=-L$ implies $R E(s) R=E(-s)$. Apply $R$ to its first stage. At every subsequent stage the force contributes a minus sign and all the exponentials reverse. Induction proves $R Φ_h R=Φ_(-h)$. A power series in $h L$ transforms term by term, so the same argument works for exponential stages. A stored history needs signed times, the transformed previous states and forces, and the corresponding reversed clock. Independently adaptive legs generally choose different meshes. Signed-step covariance does not imply $Φ_(-h)Φ_h=I$.

== Transport of the local error

On a fixed smooth trajectory let $J(t,s)$ be the derivative of exact flow from $s$ to $t$. Suppose $Φ_h (u)=S_h (u)+h^(p+1) d(u)+O(h^(p+2))$ uniformly with bounded derivatives. Each forward local defect is carried to the origin by $J(0,s)$ after the two legs. Each backward defect has the same transport to leading order but sign $(-1)^(p+1)$. Replacing exact derivatives by numerical derivatives contributes $O(h^(2p))$ since both trajectory and derivative errors are $O(h^p)$. The Riemann sum contributes one further power of $h$. For equal steps with $T/h$ integral the displacement is therefore
$ [1-(-1)^p] h^p ∫_0^T J(0,s) d(u(s)) dif s + O(h^(p+1)). $ <return-power>
The integral can vanish. For a single analytic forward/backward pair the leading local composition coefficient has even degree. Indeed reversing the sign exchanges the factors, a conjugation by $I+O(h)$ which leaves the leading coefficient unchanged. A first nonzero degree $j$ thus supplies a candidate accumulated degree $j-1$ after transport.

For the fixed-duration formal return map $D(h)=Φ_(-h)^(T/h) Φ_h^(T/h)$ use formal powers, so $D(-h)=D(h)^(-1)$. Its logarithm is odd. Equivalently substitute a power series into $D(-h)D(h)=I$. The first nonzero exponent $r$ must be odd. Below $2r$ even coefficients vanish since nonlinear compositions start at $2r$. At $2r$ one gets $2v_(2r)=D v_r v_r$ with $D v_r$ denoting the derivative. The displacement need not be all odd. Explicit midpoint on the unit oscillator gives the scalar return $(1+h^4/4)^(T/h)$, whose expansion includes $T^2 h^6/32$.

For independent control let the unscaled estimates be $b_±(s)|h|^q+o(|h|^q)$ with $b_±$ smooth, positive and bounded away from zero. Assume stable acceptance with maximum length $O(δ)$, $δ="tol"^(1/q)$, and bounded duration. Summing $|h|^(p+1)$ gives $O(δ^p)$. If $abs(h)/δ$ tends on each leg to a bounded piecewise continuous profile $ρ_±$ apart from finitely many clipped endpoint steps, the integrand in @return-power instead has weight $ρ_+^p-(-1)^p ρ_-^p$ and prefactor $δ^p$. The exceptional steps contribute $O(δ^(p+1))$. Even-order cancellation now needs matched leading profiles or cancellation of the integral.

== The motion along a branch <phase>

For $S_t U(a)=τ_(c(a)t) U(a)$ let $τ_y$ translate to the right with generator $X=-∂_x$. Differentiation in $a$ and in the group parameter gives the moving-frame tangent action
$ U_a ↦ U_a+t c' X U, quad X U ↦ X U. $
The backward derivative changes the sign of $t$. Hence an odd-order constant leading defect $α U_a+β X U$ in that frame, integrated twice, contributes
$ 2α T U_a+(2β T-α c' T^2)X U. $
The quadratic displacement requires both amplitude error and speed dependence. If energy determines amplitude locally with $cal(H)'≠0$ and $Δ cal(H)$ measures the one-leg amplitude change, then $α T h^p≈Δ cal(H)/cal(H)'$. The estimated relative size of the quadratic term is $T abs(Δ cal(H)/cal(H)) ‖X U‖ abs(c' cal(H)/cal(H)')/‖U‖$. Use this only before phase wrapping and after bounding transverse contributions. See @Beyn2014a and @Budanur2015 for the role of symmetry directions.

#theorem[An equivariant outward map can travel the wrong distance and return exactly.] <blind>
#proof[
Let $S$ be spatial reflection, $S u=R u$ for a crest-centred wave, and let $A$ commute with translations and reflection. Suppose $A$ is Lipschitz with constant $L$ on the compared states and the symmetries are isometries. Write $e=A u-τ_y u$. Then
$ A R τ_y u=A τ_y S u=τ_y S A u= S u+τ_y S e, $
using $S τ_y=τ_(-y) S$. The difference between $A R A u$ and the left side is bounded by $L ‖e‖$. Applying $R$ therefore gives $‖R A R A u-u‖ lt.eq.slant (1+L)‖e‖$. Taking $A$ to be the exact flow for an incorrect duration makes $e=0$ at its own travel distance. The phase at the requested duration can be arbitrarily wrong.
]

#drawing("return-phase",caption:[The order-five train uses 33 nodes and Lawson Cash–Karp with relative tolerance one part per million. Compare the outward angle against the steady speed and the return angle against the prediction from energy drift.],placement:none) <fig-return-phase>

In @fig-return-phase the prediction for the signed return angle is $T Δ cal(H) c'/cal(H)'$ in the normalized carrier coordinate. The ratio of derivatives uses centred differences in steepness about $0.1$ with offsets $10^(-5)$. The change in energy is measured on the outward leg. The prediction isolates the quadratic contribution, so it can miss the linear term at short times. The two panels use different vertical scales.

Compare the outward fundamental after multiplying by $exp(i c t)$ with the initial fundamental. Check the return separately. For a packet with small carrier amplitude use several reliable Fourier phases or an independently tracked crest before interpreting a large angle.
