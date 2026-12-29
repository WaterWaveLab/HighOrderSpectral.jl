// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= A short wave on a moving surface <patch>

A ripple can grow near a Fourier cutoff for a different reason from the modulation of a travelling train. Compare the high-frequency analyses of @Milder1990, @Lushnikov2005, @Ambrose2014 and @Duchene2024. Here we first freeze a smooth background, then study a strict projection whose edge moves with the probing wave. The order of the two limits matters.

== The local matrix

Let $s=∇ η$ now denote the slope vector, $n$ a horizontal unit direction, $A=1+|s|^2$, $λ=sqrt(A-(s dot n)^2)$ and $R=(λ+i s dot n)/A$. Freeze a tangent plane and use an oscillation $exp(i K n dot x+K R (z-s dot x))$. Substitution in Laplace's equation gives $A R^2-2i(s dot n)R-1=0$. Decay below the graph selects the positive real part. The vertical and normal-flux multipliers divided by $K$ are $R$ and $A R-i s dot n=λ$. The reflected bottom term is exponentially small in $K$ at positive local depth. The depth still influences the background velocities.

For a variation $(a,q)$ of elevation and trace, the variation of the harmonic potential at fixed position has trace $q-B a$. Differentiating $ϕ_z-s dot ∇_x ϕ$ on the moving boundary adds $a(ϕ_(z z)-s dot ∇_x ϕ_z)-∇ a dot V=-op("div")(a V)$ by Laplace's equation and the chain rule. Hence the exact flux derivative is $cal(G)(q-B a)-op("div")(a V)$, the shape derivative used by @Lannes2013. The leading vertical variation is $K R(q-B a)$. Differentiating Bernoulli gives the second row $K[-i(V dot n)q+λ B(q-B a)]$ to principal order. The terms in $i(s dot n)B^2 a$ cancel. In a large-frequency expansion one must use
$ abs(ξ)-abs(ξ+k)=-n dot k-(abs(k)^2-(n dot k)^2)/(2 abs(ξ))+O(abs(ξ)^(-2)), quad n=ξ/abs(ξ). $
Squaring or expanding the square root fixes the transverse sign after equation (4.16) on p. 257 of @Milder1990.

Scale the background by $ε$ and let $T$ retain degrees through $M-1$. Differentiating a homogeneous polynomial reduces its degree by one, so the consistent principal matrix divided by $K$ is
$ -i U I + mat(-X,J;-Y,X), quad
 U=T(V dot n), quad J=T λ, quad X=T(λ B), quad Y=T(λ B^2). $
For clarity, the frozen-symbol calculation can be done coefficientwise. For a smooth coefficient times $exp(i K n dot x)$, expand each multiplier $E_j (K n+ℓ)$ in $ℓ/K$ for $|ℓ|<K/2$. The complementary Fourier tail is smaller than any fixed inverse power for smooth data. In the flattened coordinate $y=K(z-η)$ the terms of order $K^2$ in Laplace's equation are $A ∂_y^2-2i(s dot n)∂_y-1$. All differentiated background coefficients carry at most one $K$. At each fixed degree in $ε$ the leading decaying solution with prescribed trace is unique by the two distinct roots at zero slope. Expanding the chosen exponential in $ε$ therefore gives exactly the principal coefficients of the trace recurrence. No convergence of the infinite series is required.

The traceless square equals $D_M I$ with $D_M=X^2-J Y$. In the uncut matrix the square vanishes. Removing the terms of degree $M$ and above from the three factors first changes that product through the missing degree-$M$ part of $λ B^2$ since $X,Y$ start at degrees one and two and $J(0)=1$. Thus
$ D_M=ε^M C_M+O(ε^(M+1)), quad C_M=[λ B^2]_M. $
Retaining gravity adds $-g$ to the lower left of the unscaled matrix. In units $g=1$ the squared half-gap of this frozen matrix divided by $K$ is $K D_M-J$, tending to $r C_M-1$ when $K ε^M→r$. Lower-order terms from nonconstant background derivatives tend to zero with $ε$ in this balance. Only positive $C_M$ predicts a balance $ε∼(K C_M)^(-1/M)$.

For velocity only set $b=W_M$ and $f=q-b a$. The principal vertical variation divided by $K$ is $(T R)q-T(R B)a$. Insert it in @rates with $B$ replaced by $b$. Subtraction of $b$ times the first row from the second cancels this variation and leaves pure transport of $f$. With the common shift $-i(∇ ψ-b s)dot n$ removed the result is
$ mat(Z_b,J_b;0,0), quad J_b=A T R-i s dot n, quad
 Z_b=A(b T R-T(R B)). $
The first omitted coefficient of $R B$ is the leading coefficient of $Z_b$, of degree $M$, because $B$ starts at degree one. A positive real part yields a growing branch.

== Existence of a growing region

#theorem[At every positive depth, including the deep limit, there are arbitrarily small smooth data with a growing open patch for West at every $M gt.eq.slant 2$, and for velocity only at every $M gt.eq.slant 1$. The resulting linearizations admit no common finite-time inhomogeneous estimate in $L^2 times H^(1/2)$ with their increasing exact strict projections.] <patch-result>
#proof[
Use one direction and extend the example constantly in the other. Then $λ=1$. Choose a smooth periodic elevation profile with slope $s≠0$ at a point $x_0$. Before scaling by $ε$, choose the potential $p^(-1) op("Re")((a+i b) exp(i p(x-x_0)))$. As $p$ tends to infinity the degree coefficients of the vertical velocity there approach those of
$ ε op("Re")((a+i b)/(1-i ε s))=ε (a-b ε s)/(1+ε^2 s^2). $
For a trigonometric elevation only finitely many shifts occur through the specified degree. All positive frequencies remain positive for large $p$. In deep water this formula follows from $ϕ_z=-i ϕ_x$ for the positive half and conjugation for the other half. At finite depth each changed symbol has an error bounded by a fixed polynomial in $p$ times $exp(-2(p-C)d)$ for a fixed maximal shift $C$, which tends to zero.

For West take the coefficient of degree $M-2$ in $(a-b ε s)^2/(1+ε^2 s^2)^2$. At even degree $2l$ it is $(-1)^l s^(2l)((l+1)a^2-l b^2)$. Choose $a$ alone for even $l$ and $b$ alone for odd $l$. At odd degree $2l+1$ the coefficient is $-2(-1)^l (l+1) a b s^(2l+1)$ and either sign is available. For velocity only the real part is the degree-$(M-1)$ coefficient of $(a-b ε s)/(1+ε^2 s^2)^2$. Its even coefficient is $(-1)^l (l+1) a s^(2l)$ and its odd one $-(-1)^l (l+1) b s^(2l+1)$. Choose the sign accordingly. First fix a sufficiently large finite $p$, then a sufficiently small positive $ε$. Strict positivity persists on an open interval. At West order two choose $a>0$. At higher orders perturb $a$ if necessary so $w_1≠0$. The growing eigenvector then has a nonzero potential component since $Y$ starts with $ε^2 w_1^2$. At order two the positive eigenvalue is $X>0$ and its eigenvector also has this property. For velocity only $f=0$ gives $q=b a$ in perturbation notation, with background velocity nonzero after a small perturbation.

To test a proposed bound $‖v(t)‖ lt.eq.slant C(‖v(0)‖+∫_0^t ‖v'-L v‖ dif t)$ use the growing eigenpair $(ζ,e)$ at $x_0$ and a smooth unit $L^2$ bump of width $K^(-1/2)$ there. Multiply by $exp(i K x+K ζ t)e$ and normalize in the stated product norm. On $0 lt.eq.slant t lt.eq.slant T/K$ the principal symbol varies by $O(K^(-1/2))$ across the bump and by $O(T/K)$ in time for a smooth evolving background. The modulation has frequency spread $O(sqrt(K))$ in each fixed scaled Sobolev norm by differentiating the bump. Fourier expansion of the order-one multipliers just proved therefore gives residual $o(K)exp(K t op("Re")ζ)$ in the normalized norm for fixed $T$. The nonzero potential component ensures the normalizing factor has order $sqrt(K)$ before division. Project onto a strict band of radius $2K$. The omitted Fourier tail, including after any fixed number of derivatives, is smaller than every inverse power by repeated integration by parts of the smooth rescaled bump. This also applies to the coefficient products. Integrating the residual and letting $K$ tend to infinity yields $exp(T op("Re")ζ) lt.eq.slant C$ for every fixed $T$, a contradiction. Real and imaginary parts give the same obstruction for real estimates.
]

This is a statement about selected linearizations. It gives neither growth on every train nor a nonlinear ill-posedness result for the full water-wave equations.

== A cancellation at a particular depth

Set $τ=tanh d$, $t_j=tanh(j d)$ and take the exactly scaled data $ε(cos θ,sin θ/sqrt(τ))$. With $x=cos θ$, write $w_1=sqrt(τ) sin θ$, $w_2=w_1 b x$, $w_3=w_1 (a+c x^2)$ for the unscaled coefficients. Directly, $A_2=-sqrt(τ) sin(2θ)/2$ and $A_3=sqrt(τ)(2t_2-1/(2τ)) sin θ cos^2 θ$. The identity $4 sin θ cos^2 θ=sin θ+sin(3θ)$ and @triangle give
$ b=(1-2τ t_2)/τ, quad a=(2t_2-1/(2τ))(τ-3t_3)/4, quad
 c=3 t_3 (2 t_2-1/(2τ))-7/2. $
Consequently $C_2=τ sin^2 θ$ and $C_3=2(1-2τ t_2) sin^2 θ cos θ$. The double-angle identity $t_2=2τ/(1+τ^2)$ gives cancellation at $τ=1/sqrt(3)$. In deep water $C_4=(1-x^2)(3x^2-3/2)$ has maximum $3/16$ at $x^2=3/4$.

At $d=1$ the full fourth-order determinant equals $ε^4 w_1^2$ times
$ 2a+(2c+b^2)x^2+2ε b x(a+c x^2)+ε^2(a+c x^2)^2. $
Bounding $exp(2)$ between $7.38905$ and $7.38906$ by the series through index 15 and a geometric tail, substitute $t_j=(exp(2)^j-1)/(exp(2)^j+1)$. This gives $-0.708 < a < -0.706$, $0.294 < c < 0.297$, $-0.616 < b < -0.614$. The linear polynomial in $x^2$ is below $-0.43$ at both endpoints. The other terms have combined magnitude below $0.046$ for $|ε| lt.eq.slant 0.05$. Thus $D_4 lt.eq.slant 0$ and the maximum fourth coefficient is zero, attained at $sin θ=0$.

== At the moving edge <edge>

For the same sinusoidal background and fixed West $M gt.eq.slant 3$ let $ε sqrt(K)=α$, $s=sqrt(K)t$ and use upper-edge modes $exp(i(K-j)x)$ with $j gt.eq.slant 0$. Scale the potential perturbation by $sqrt(K)$, calling the result $q$. On finitely supported envelopes the shift $U e_j=e_(j+1)$ gives compressed multiplication by cosine and sine as $C=(U+U^*)/2$ and $S=(U^*-U)/(2i)$. Write $P_0$ for the endpoint projection and $T_f$ for compressed multiplication. Then $U^* U=I$, $U U^*=I-P_0$, so $[C,S]=i P_0/2$ and $T_(sin^2)-S^2=P_0/4$.

Put $β=α/sqrt(τ)$, $b=α sqrt(τ)$ and $D=∂_s+i β C$. In the matrix above $μ_(K-j)/K→1$, the transport coefficient is $ε cos x/sqrt(τ)$ to leading order and the vertical velocity $ε sqrt(τ) sin x$. The lower left retains the quadratic square and gravity. All next terms vanish since $sqrt(K)ε^2$ and $K ε^3$ tend to zero. Order-zero background corrections vanish with the background. Thus
$ D a=-b S a+q, quad D q=-a-b^2 T_(sin^2)a+b S q. $
Eliminating $q$ gives $D^2 a=-a-b^2(T_(sin^2)-S^2)a-i β b[C,S]a$, or
$ D^2 a+(I-δ P_0)a=0, quad δ=α^2(2-τ)/4. $ <edge-limit>

#theorem[The limiting equation has no square-summable growing normal mode.]
#proof[
At $α=0$ this is the unit oscillator. Reflection of alternate coefficients changes the sign of $C$, so suppose $β>0$. If $a=exp(σ s)v$ with $op("Re")σ>0$, set $z=i σ/β$ in the upper half-plane. The operator $I-β^2(z-C)^2$ is invertible by self-adjointness. Thus $v_0$ cannot vanish and the rank-one right side forces
$ 1=δ/(2β)(g(z+1/β)-g(z-1/β)), quad
 g(w)=〈e_0,(w-C)^(-1)e_0〉. $
Indeed partial fractions of the inverse give these two resolvents. Deleting the first row and column leaves a copy of $C$, so the first Schur complement gives $g=1/(w-g/4)$. The solution decaying at infinity is $2(w-sqrt(w^2-1))$ with the square root asymptotic to $w$. In the upper half-plane that root has positive imaginary part and real part of the same sign as the real part of $w$, by squaring. Hence $op("Re")(w/sqrt(w^2-1))>0$. The real part of the root increases strictly along horizontal lines. The real part of the resolvent difference is therefore less than $4/β$. The right side has real part less than $2δ/β^2=τ(2-τ)/2 lt.eq.slant 1/2$, a contradiction.
]

#drawing("ripple-gain",caption:[Perturb harmonic 112 on a deep-water train of steepness $0.2$ at West order $M=6$ and measure the gain over two periods across cutoffs 120 to 192 (upper panel). The lower panel resolves the final difference by harmonic for cutoffs 128 and 192, normalized by the starting perturbation.],placement:none) <fig-ripple-gain>

The experiment perturbs harmonic 112 by $5 times 10^(-8)$ on a train of steepness $0.2$ at West order $M=6$, measures the difference in the linear energy norm over harmonics 64 to the cutoff and divides by the initial difference. The two periods use 3072 fixed steps. The lower panel separates that norm into the square roots of the individual modal energies divided by the initial norm. The sum of their squares is the squared gain. The gain is a finite-time quantity. The edge limit excludes a particular type of growing mode and places no such bound on transient amplification.

== A canonical change before projection <shear>

Linear stability analyses often switch from the surface-potential variation $q$ to the good unknown $f = q - B a$ of Alinhac and @Lannes2013, and a spatial shear $q = f + w a$ tests whether that change of variables alters the projected spectrum. Fix volume and quotient by constant potential. A real time-independent multiplication $w$ defines the shear $q=f+w a$. Its matrix $S_w$ is triangular with identity diagonal. Direct multiplication gives $S_w^* J S_w=J$ because multiplication is self-adjoint. Thus the transformed Hamiltonian matrix is similar to the original one. In one horizontal dimension its frozen traceless square is unchanged by conjugation. For a projected space put $B=Π w Π$ and $C=(I-Π)w Π$. The shear with $B$ is again symplectic. If $E$ embeds $(a,f)$ as $(a,f+C a)$, the full changed embedding is $E S_B$. For the full or truncated Hessian $H$ the projected generator is
$ J S_B^* E^* H E S_B=S_B^(-1)(J E^* H E)S_B. $
Only the discarded part $C$ changes the restriction. A numerical similarity test should compare those two finite matrices after conjugation and then set $C=0$ to check that keeping just the in-band shear leaves the spectrum unchanged.
