// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= From surface potential to normal flux <flux>

The canonical variables of @Zakharov1968 are elevation $η$ and the potential $ψ(x,t)=ϕ(x,η(x,t),t)$. The area element of the graph times its upward unit normal is $(-∇ η,1) dif x$. Write $B=ϕ_z$ and $V=∇_x ϕ$ at the surface. The trace chain rule, the material boundary condition and Bernoulli's equation give
$ ∇ ψ=V+B∇ η, quad η_t=B-V dot ∇ η, quad
 ψ_t=-g η-(|V|^2+B^2)/2+B η_t. $
Write the elevation and potential rates as $F$ and $D$. Eliminating $V$ gives, with $s=|∇ η|^2$, $b=∇ η dot ∇ ψ$ and $c=|∇ ψ|^2$,
$ η_t=cal(G)(η)ψ=(1+s)B-b, quad
 ψ_t=-g η+((1+s)B^2-c)/2. $ <rates>
The flux $cal(G)$ includes the surface area factor. Dividing it by $sqrt(1+s)$ gives normal speed per unit surface area.

== Inverting the trace

Take trigonometric polynomials first. Scale both inputs by a formal parameter and equate like powers. This argument determines every finite coefficient without assuming that the infinite series converges. The method of @West1987 and @Dommermuth1987 extends successive flat traces harmonically. Put $P=-Δ$, $E_(2j)=P^j$, $E_(2j+1)=P^j G$, and let $q_j$ multiply by $η^j/j!$. Laplace's equation gives exactly these vertical derivatives at zero. At degree $m$ the surface trace is $A_m+sum_(j=1)^(m-1) q_j E_j A_(m-j)$. Only degree one may survive. Consequently
$ A_1=ψ, quad A_m=-sum_(j=1)^(m-1) q_j E_j A_(m-j) quad (m>1),
 quad w_m=sum_(j=0)^(m-1) q_j E_(j+1) A_(m-j). $ <triangle>
The last sum is the degree-$m$ part of $B$. Each derivative precedes the multiplication. 

*Checking the printed derivative.* The derivative in @West1987, p. 11806, equation (17), requires $κ^(m+1)$ in deep water. Even at index zero it must return $κ Φ_0$. At the next two indices in their $W_2$ the affected terms are $η κ^2 Φ_1$ and $η^2 κ^3 Φ_0/2$ in our height notation.

#drawing("degree-triangle",caption:[The cubic trace needs six vertical derivatives across three orders. Keeping whole velocity products adds terms beyond the triangle.],placement:none) <fig-degree-triangle>

#theorem[The homogeneous flux coefficients agree exactly with the Dirichlet–Neumann expansion of @Craig1993. They are symmetric in horizontal measure and annihilate constants.] <equivalence>
#proof[
For a single flat trace the part of graph degree $n>0$ of the flux is
$ q_n E_(n+1)-q_(n-1) ∇ η dot ∇ E_(n-1)
 =-op("div")(q_n ∇ E_(n-1))=:D_n. $
Indeed $E_(n+1)=-Δ E_(n-1)$ and $∇ q_n=q_(n-1)∇ η$. Put $D_0=G$. Composing the graph flux with the trace $sum_j q_j E_j$ gives this flat-input expression. Equating coefficients in that product fixes
$ G_0=G, quad G_n=D_n-sum_(j=1)^n G_(n-j) q_j E_j. $ <recursion>
The constant term of the trace is the identity, so the inverse is unique. Substitution in @rates yields
$ G_(m-1)ψ=w_m+s w_(m-2)-δ_(m 2)b, $
where nonpositive subscripts give zero and $δ$ denotes the Kronecker delta.

For harmonic extensions of traces $f,h$ integrate the full gradient product over the fluid. The bed term vanishes, periodic faces cancel, and in deep water the nonconstant modes decay. The remaining integral is $∫ f cal(G)(η)h dif x$. Interchanging the extensions leaves the volume integral invariant. Apply the identity to finite trace inverses accurate through order $n$. Their graph data differ from the prescribed traces only at higher degrees, so the coefficient of degree $n$ gives $G_n^*=G_n$. A constant extends constantly and thus has zero flux. Taking adjoints in @recursion now gives
$ G_n=-E_(n-1) op("div")(q_n ∇)-sum_(j=1)^n E_j q_j G_(n-j). $
Here each flat multiplier is real and even, and integration by parts moves the outer divergence. This fixes the negative sign of the first sum for odd index in @Craig1993, p. 75, equation (2.13).
]

== What survives multiplication?

Write $W_l=sum_(i=1)^l w_i$, with empty sums zero. Let $C_n=sum_(i+j=n) w_i w_j$ with both indices between one and $M$. The consistent rule of @West1987 cuts each entire rate through degree $M$. The rule of @Dommermuth1987 replaces $B$ by $W_M$ and multiplies without another cutoff. The latter minus the former is exactly
$ Δ F=s(W_M-W_(M-2))-δ_(M 1)b, $
$ 2Δ D=sum_(n>M) C_n+s sum_(n>M-2) C_n-δ_(M 1)c. $ <tails>
Indeed the slope square raises degree by two, while $b,c$ have degree two. The first possible difference has degree $M+1$, with terms $s w_(M-1)-δ_(M 1)b$ and $(C_(M+1)+s C_(M-1)-δ_(M 1)c)/2$. In particular the velocity-only choice at order one is nonlinear.

The degree is sharp. For positive-frequency input $ψ=exp(i p x)$ in deep water take $η=a cos x$ and $p>M+1$. Through degree $M$ every harmonic remains positive, so the extension obeys $ϕ_z=-i ϕ_x$. The trace chain rule gives $w_j=p ψ(i η_x)^(j-1)$. Thus $s w_(M-1)$ is nonzero for $M>1$. For $M>1$ the first dynamic tail has twice its value equal to $[M-(M-2)]p^2 ψ^2 (i η_x)^(M-1)$, with the second sum empty at order two. At one the cross gradient and $(w_1^2-c)/2$ already suffice. Polarization transfers nonvanishing to real inputs. Replacing both frequencies by a common large multiple and dividing by the common derivative powers makes every finite-depth multiplier tend to its deep value. The same examples extend constantly along a second axis.

== Energy from the moving boundary

The connection between the variational formulation and a consistent expansion is central to @Milder1990 and @Schaffer2008. The following coefficient argument specifies the invariant actually tested.

#theorem[The unforced West rates are canonical for the polynomial
$ cal(H)_M=1/2 (g ∫ η^2 dif x+sum_(j=0)^(M-1) Q_j), quad Q_j=∫ ψ G_j ψ dif x. $
It is conserved in continuous time, including after orthogonal restriction of both variables to the same Fourier space.] <canonical>
#proof[
Green's identity equates $sum_j Q_j$ to the integrated squared fluid speed, coefficient by coefficient. Move the graph by $a$ at fixed $ψ$. The induced Eulerian potential change has surface value $-B a$. Varying the upper limit contributes $(|V|^2+B^2)a$. Integrating the two gradient variations by parts adds $-2 B a(B-V dot ∇ η)$. Their sum is $[c-(1+s)B^2]a$ by the trace chain rule. If $S_n$ denotes the unrestricted sum of $w_i w_j$ for positive $i+j=n$ with both indices positive, the graph derivative of $Q_0$ is zero and that of $Q_j$ for $j>0$ is
$ δ_(j 1)c-S_(j+1)-s S_(j-1). $
The potential derivative is $2G_j ψ$ by symmetry. Taking the two derivatives of the displayed polynomial therefore gives $η_t=δ_ψ cal(H)_M$ and $ψ_t=-δ_η cal(H)_M$. Pairing each derivative with its rate gives two opposite inner products. On a subspace the gradient is its orthogonal projection since every permitted variation lies in that space. The same cancellation follows there.
]

Each kinetic term $Q_j$ has degree $j+2$. The polynomial ends at $M+1$. Time integration, changing a mask or varying an external force requires a separate balance. 

*Checks against the printed equations.* The variation also checks the factors of one half on both vertical-square sums in @Milder1990, equation (2.17), and the final $w_1^2/2$ in equation (6.4), whose derivative is $w_1 δ w_1$. The gravity derivative fixes the minus sign of the second canonical equation in @Tanaka2001, equation (15). At $η=0$, $ψ=cos x$, $x=0$ in deep water the potential rate is $+1/2$ when quadratic terms are present. This checks the positive vertical square in @Ducrozet2026, equations (8), (19) and (23). These comparisons concern the printed formulas.

== Cubic rates in physical variables <cubic>

Set $u=G ψ$ and $v=G(η u)$. The first recursion gives $A_2=-η u$, $w_2=-η Δ ψ-v$ and $G_1 ψ=-op("div")(η ∇ ψ)-v$. At the next order the three terms are $-op("div")(η^2 ∇ u/2)$, $-G_1 (η u)$ and $G(η^2 Δ ψ)/2$. The divergence terms combine since $η ∇(η u)-η^2 ∇ u/2=∇(η^2 u)/2$. Hence
$ G_2 ψ=Δ(η^2 u)/2+G(η v)+G(η^2 Δ ψ)/2, $
$ η_t=u+G_1 ψ+G_2 ψ, quad ψ_t=-g η+(u^2-c)/2-u(η Δ ψ+v). $
The last term is $w_1 w_2$. Pairing the two divergence terms with $ψ$ gives the additional cubic and quartic energies
$ Q_1/2=1/2 ∫ η(c-u^2) dif x, quad
 Q_2/2=1/2 ∫ (η^2 u Δ ψ+η u v) dif x. $
In particular the last multiplier term in @Schaffer2008, equations (3.15) and (3.19), is $-G η^2 P/2$. Moving a multiplier through the surface and losing a factor of height changes even the degree.

In Appendix B, equations (B.2) to (B.4) of @Clamond2024, identify the linear vertical velocity with $u$ and the reapplied flat operator with $v$. The two quadratic flux terms are the surface divergence and $-v$. The two half terms put the Laplacian outside and inside the square of the elevation. The remaining iterated operator is $G(η v)$. The potential equation contains just the kinetic difference and the product $u w_2$ above. In deep water $G^2=P$ reduces these terms to the conservative parts of @Dyachenko2003, equations (5) and (6), and @Korotkevich2008, equation (4), upon removing forcing and damping. At finite depth $G^2$ has the additional factor $tanh^2 (k d)$. The reduced Fourier amplitudes of @Krasitskii1994 require a further canonical transformation. No envelope approximation enters here.

In the one-dimensional notation of the cubic water-wave system (WW3) of @Ambrose2014, equation (2.2b) and the two WW3 displays, the product with $Λ ξ$ requires $-∂_x (η ∂_x ξ)+ξ_x η_x=-η ξ_(x x)$ before subtracting $Λ(η Λ ξ)$. Expanding that derivative checks the sign directly.

== Two means and one gauge <volume>

Symmetry and the constant test give $∫ G_j ψ dif x=0$ for every $j$. Thus the exact and West equations conserve the signed excess volume. The other mean obeys
$ macron(ψ)'=-g macron(η)+1/2 overline((1+s)B^2-c), $
with the consistent cutoff when applicable. Subtracting a spatial constant changes no velocity. Keep its time history to recover the chosen Bernoulli gauge.

For the velocity-only rule average @tails. In deep water take $η=a cos x$, $ψ=b_0 cos(M x)$. For $M>1$ the product $s w_M$ has no constant coefficient by parity. For the positive half of the potential, $w_(M-1)=M (b_0/2) exp(i M x)(i η_x)^(M-2)$ since at most $M-2$ downshifts occur. The coefficient of $exp(-i x)$ in $i η_x$ is $a/2$. Multiplication by $s=-(i η_x)^2$ and addition of the conjugate gives exactly
$ macron(η)'=-M b_0 (a/2)^M. $ <mean-loss>
At one, $s w_1$ averages to zero and $-b$ supplies the same answer. Overwriting the constant mode would conceal the difference between the models.
