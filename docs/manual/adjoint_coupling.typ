// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Discrete adjoints and offshore coupling <adjoint-coupling>

Which change in an incoming wave would raise the crest seen by a structure? A gauge supplies one number, but the initial elevation and surface potential contain many coefficients. One backward sweep measures the sensitivity to all of them. The same forward solution supplies the incoming velocity and pressure along a boundary around the structure.

Consider a periodic reach eight metres long and two metres deep. A wave advances for ten steps of $1/32$ second. The highest of sixteen samples reaches $0.175426$ m at $x=4$ m. For the joint perturbation of elevation and potential defined below, a positive increment of $0.001$ predicts a fall of about $0.240$ mm. The sign matters if the goal is to raise that crest.

#drawing("hos_adjoint_accuracy",width:99%,placement:none,caption:[The left panel measures the error of a centred difference against the adjoint for this crest. Each dotted line marks one machine epsilon in metres. The independent tangent differs from the adjoint by less than this scale in each precision. The right panel counts extra advances beyond the first nine. The filled circle marks the three saved starts that give exactly the same gradient as nine.]) <fig-hos_adjoint_accuracy>

The derivative here belongs to the discrete equations and the chosen time steps. Agreement between the tangent and adjoint tests the differentiation. Assessing whether the wave itself has converged requires varying the order, band and time step.

== Which inner product measures a change? <ac-pairing>

Write $u=(η,ψ)$ for the surface variables of @Zakharov1968 and $J(u)$ for the derivative of their two rates. A perturbation $v$ has components in metres and square metres per second. Each weight has the units of the observable divided by those of its paired component and by the horizontal measure. We use real variations throughout, even when storing complex Fourier coefficients.

#proposition[
Let $V$ be the horizontal measure of the periodic box. For a stored frequency $k$, let $r_k$ count its Nyquist coordinates and let $c_k$ be two when its negative first coordinate is omitted by packing and one otherwise. With $ω_k=c_k 2^(-r_k)$, the integral pairing of real trigonometric interpolants is
$ ⟨a,b⟩=V sum_k ω_k op("Re") (macron(a)_(η,k) b_(η,k)+macron(a)_(ψ,k) b_(ψ,k)). $ <ac-pair>
The macron in this formula denotes complex conjugation.
]
#proof[
Use coefficients normalised by the number of samples. Integration of a signed complex exponential against the conjugate of another gives $V$ at equal frequencies and zero otherwise. In an even direction both endpoint signs have identical samples. Their equal shares represent the endpoint cosine. Splitting in $r$ directions makes $2^r$ copies each with coefficient $2^(-r) a_k$. Their products contribute the factor $2^r 2^(-2r)=2^(-r)$. Each omitted first-axis partner contributes the conjugate product, doubling its real part. Summing both fields gives @ac-pair. In particular, the squared endpoint cosine integrates to $V/2$ on a line even though its square is one at every node.
]

Let $L$ lift the coarse spectra to the padded band, with these shares, and let $R$ recombine the split signs and discard the outer frequencies. For one coefficient the lifted product with a fine spectrum $b$ is $2^(-r) macron(a)_k sum_l b_l$ before conjugate multiplicity, where $l$ runs over its signed copies. This is the coarse product with their sum. Hence $L^*=R$ and $R L=I$. On the padded grid pair physical arrays by their average times $V$. The finite geometric sum of the exponentials then gives the normalised forward transform as the adjoint of synthesis. In the following formulas $L$ and $R$ include these transforms when their arguments require them.

For a sampled crest $C(u)=max_j η(x_j)$ with a unique winner $x_c$, a positive gap to the other samples persists under sufficiently small changes by continuity. Its differential is consequently $δ η(x_c)$. At $x_c=4$ m on the sixteen-node line the Fourier phases are $(-1)^j$. The evaluation weights in @ac-pair are $(-1)^j/8$ except for the last cosine, which needs $2/8$ to cancel its half weight. All potential weights vanish at the terminal time. A tied maximum can have different directional derivatives from the two sides.

== Reversing a surface evaluation <ac-surface>

In the next formulas macrons denote accumulated adjoint fields. Every multiplication between physical fields is pointwise on the same padded grid as the tangent. Let $H$ be the identity at finite depth and removal of the spatial mean at infinite depth. Set $a=L H η$ and $b=L ψ$. The mean shift at infinite depth affects only the choice of reference plane for the nonlinear surface rates. The linear gravity term still uses the original $η$.

=== The trace triangle

For a horizontal wavevector $k$ put $κ=|k|$. The vertical derivatives at the plane have real, even symbols
$ E_(2l)=κ^(2l), quad E_(2l+1)=κ^(2l) G_0, quad
G_0=κ tanh(κ d). $
Use $E_0=1$, $G_0 (0)=0$ and $G_0=κ$ in infinite depth. The symbols are self-adjoint. Let $P_i$ remove frequencies beyond $i$ input bands in any coordinate. This real diagonal projection is also self-adjoint. Put $q_j=a^j/j!$ for $j gt.eq.slant 0$ and $q_(-1)=0$.

The surface expansion of @Dommermuth1987, equations (2.5) to (2.7), evaluates each flat trace $A_i$ at the surface by Taylor expansion. The coefficient of total degree $m$ must vanish for $m>1$ since the prescribed potential has degree one. Solving successively and differentiating once vertically gives
$ A_1=b, quad A_m=-P_m sum_(j=1)^(m-1) q_j E_j A_(m-j), quad
U_m=sum_(j=0)^(m-1) q_j E_(j+1) A_(m-j). $ <ac-triangle>
The projection removes frequencies that exact products cannot reach. The implementation uses powers of a scaled elevation and divides each vertical multiplier by the corresponding power of the scale. These factors cancel term by term, including the one remaining factor of scale in the velocity.

Varying $q_j$ gives $q_(j-1) δ a$. Thus the initial variation is $δ A_1=δ b$. In either sum in @ac-triangle the variation of a product with vertical operator $E_l$ is
$ δ(q_j E_l A_i)=q_j E_l δ A_i+q_(j-1) (E_l A_i) δ a. $ <ac-product>
For $j=0$ the second term vanishes. This gives the forward triangular tangent without changing any projection.

=== The two truncations

Set $X=∇a$, $Y=∇b$, $S=X dot X$, $C=X dot Y$ and $Q=Y dot Y$. Define $d_i$ to be one if $i+2 lt.eq.slant M$ and zero otherwise. For the consistent rule of @West1987 retain the index pairs $cal(I)={(i,j): i,j gt.eq.slant 1, i+j lt.eq.slant M}$. For the velocity truncation of @Dommermuth1987 use every ordered pair through $M$ in both indices and set every $d_l=1$, including $l=i+j$. In both cases $1 lt.eq.slant i,j lt.eq.slant M$. Write $Z$ for removal of the output elevation mean under the consistent rule and for the identity otherwise.

The horizontal velocity at the graph is $Y-U X$ with $U=sum_i U_i$. Inserting this expression in the kinematic condition gives $(1+S)U-C$. Bernoulli's equation gives $-g η-(|Y-U X|^2+U^2)/2+U((1+S)U-C)$. Expanding the square cancels the two cross terms and leaves $-g η+((1+S)U^2-Q)/2$. Keeping the degrees just specified yields
$ F_η=Z R (sum_i (1+d_i S) U_i-C), $
$ F_ψ=-g η+1/2 R (sum_((i,j) in cal(I)) (1+d_(i+j) S) U_i U_j-Q). $ <ac-surface-rate>
The consistent order-one rule omits both quadratic gradient products and reduces to $(G_0 ψ,-g η)$. Its transpose sends $(w_η,w_ψ)$ to $(-g w_ψ,G_0 w_η)$ directly.

=== The adjoint of the triangle

#proposition[
Under @ac-pair, `adjoint_action` returns the unique real adjoint of `jacobian_action`. The operation `adjoint_action!` writes that same result into separate storage.
]
#proof[
Take the variation of @ac-surface-rate against $w$. Since $Z$ is self-adjoint and $R^*=L$, the weights reaching the two padded fields are $f=L Z w_η$ and $b_0=L w_ψ$. The gravity term contributes $-g w_ψ$ directly to the input elevation. Differentiation of the speed products gives
$ macron(U)_i=f(1+d_i S)+b_0 sum_(j:(i,j) in cal(I)) (1+d_(i+j) S) U_j, $
$ macron(S)=f sum_i d_i U_i+b_0/2 sum_((i,j) in cal(I)) d_(i+j) U_i U_j. $
Indeed the two differentiated factors of the ordered square give equal sums by exchanging $i$ and $j$, cancelling the half. The derivative of $S$ enters that square only once. Since $δ S=2X dot δ X$, $δ C=Y dot δ X+X dot δ Y$ and $δ Q=2Y dot δ Y$, the gradient weights are
$ macron(X)=2 macron(S) X-f Y, quad macron(Y)=-f X-b_0 Y. $

Initialise the trace weights and $macron(a)$ to zero. Visit $i=M,M-1,…,1$. At each $i$ take $j=1,…,M-i+1$ and set $r=i+j-1$. The same derivative $E_j A_i$ occurs positively with $q_(j-1)$ in $U_r$ and negatively with $q_j$ in $A_(r+1)$ when $r<M$. Put $λ=P_(r+1) macron(A)_(r+1)$ if that row exists and zero otherwise. All its contributions are already available because $r+1>i$. Using @ac-product, add
$ E_j (q_(j-1) macron(U)_r-q_j λ) quad "to" quad macron(A)_i, $
$ (E_j A_i)(q_(j-2) macron(U)_r-q_(j-1) λ) quad "to" quad macron(a). $
The operator $E_j$ returns to the left of the whole product by self-adjointness. The first addition collects the coefficient of $δ A_i$, the second that of $δ a$. The missing row at $r=M$ contributes zero. Each pair occurs once and $A_1=b$, so the remaining potential weight is $macron(A)_1$.

A spectral derivative has imaginary odd symbol and hence adjoint minus the derivative. Applying this to both gradients, transposing the lifts and restoring gravity gives
$ J(u)^* w=(H R (macron(a)-∇ dot macron(X))-g w_ψ, R (macron(A)_1-∇ dot macron(Y))). $ <ac-adjoint>
Every substitution preserved the pairing with an arbitrary variation. The metric in @ac-pair is positive on the real stored degrees of freedom, so this representative is unique.
]

== Differentiating a finite time step <ac-steps>

The linear part on a mode is $A=mat(0,G_0;-g,0)$. Multiplication gives $A^2=-g G_0 I$. Separating the even and odd powers of its exponential yields
$ E(t)=cos(ω t)I+s(t)A, quad ω=sqrt(g G_0), quad
s(t)=cases(sin(ω t)/ω &quad "if" ω>0,t &quad "if" ω=0). $
Consequently $E(t)^*=cos(ω t)I+s(t)A^top$. The two fields have the same Fourier weights, so transposition interchanges the off-diagonal entries. In particular the uniform mode maps $(η,ψ)$ to $(η,ψ-g t η)$. Its adjoint sends $(a,b)$ to $(a-g t b,b)$. Reversing the sign of time would put the coupling in the wrong component.

Write $N(u)=F(u)-A u$. In the variables $y(t)=E(-t)u(t)$ the derivative of the exponential cancels the linear term, giving $y'=E(-t)N(E(t)y)$. Restart the clock at each step as in @Lawson1967, equations (3.2) and (3.3). Classical fourth-order Runge–Kutta applied to this equation gives a step of length $τ$ with
$ c=(0,1/2,1/2,1), quad b=1/6 (1,2,2,1), quad K_0=0, $
$ Y_i=u+τ c_i K_(i-1), quad X_i=E(c_i τ)Y_i, quad K_i=E(-c_i τ)N(X_i), $
$ u^+=E(τ)(u+τ sum_(i=1)^4 b_i K_i). $ <ac-rk>
For classical RK4 set $A=0$, $E=I$ and $N=F$ throughout these formulas.

#proposition[
Given a terminal weight $w^+$, set $z=E(τ)^* w^+$ and $r_5=0$, with $c_5=0$. For $i=4,3,2,1$ form
$ l_i=τ b_i z+τ c_(i+1) r_(i+1), $
$ r_i=E(c_i τ)^* (J(X_i)^*-A^*) E(-c_i τ)^* l_i. $
The input weight is $w=z+sum_(i=1)^4 r_i$.
]
#proof[
Pair the variation of @ac-rk with $w^+$. The final exponential gives $z$ on $δ u$ and $τ b_i z$ on $δ K_i$. Stage four has no later dependence. At any earlier stage the variation $δ Y_(i+1)=δ u+τ c_(i+1) δ K_i$ adds the second term in $l_i$. The differential of $K_i$ maps $δ Y_i$ first through $E(c_i τ)$, then $J(X_i)-A$, then $E(-c_i τ)$. Transposing in reverse order gives exactly $r_i$. The expression $δ Y_i=δ u+τ c_i δ K_(i-1)$ contributes $r_i$ directly to $δ u$ and passes the weighted remainder to the preceding stage. Since $c_1=0$, only the stated sum remains. Repeating over the steps in descending time order proves the endpoint identity
$ ⟨w_n,δ u_n⟩=⟨w_0,δ u_0⟩. $
]

The function `trajectory_adjoint` divides the signed duration into equal steps using a positive maximum step. It differentiates the resulting fixed sequence. An adaptive acceptance decision would itself require separate analysis.

== How much of the trajectory must survive? <ac-checkpoints>

A reverse step needs its start and three internal stage states. Those three stage states can be reused at every time. Keeping all earlier starts costs $n-1$ state slots over $n$ steps because the last start is current when reversal begins. With fewer slots the next start may have to be regenerated.

Use the accounting of @Griewank2000, pp. 23, 25 and 34. An advance takes one step without keeping its stages. A reverse action evaluates one step with its stages and immediately applies its transpose. Thus every schedule makes $n$ recorded evaluations. Only the number $p(n,s)$ of unrecorded advances depends on the budget of $s$ saved states. The initial state occupies a slot when it must survive a later advance.

#proposition[
Put $B(s,t)=binom(s+t,s)$ for nonnegative indices and zero for a negative index. For $n>1$ and $s gt.eq.slant 1$ choose the unique $t$ satisfying $B(s,t-1)<n lt.eq.slant B(s,t)$. The minimum number of advances in the binomial checkpoint schedule is
$ p(n,s)=t n-B(s+1,t-1). $ <ac-cost>
The field `recomputations` counts $p(n,s)-(n-1)$.
]
#proof[
A single step needs no advance. With one slot the only start that can be kept is the first. Reaching the successive starts costs $n-1,n-2,…,0$ advances, giving $n(n-1)/2$. With more slots split at the first retained interior start $k$. Reaching it costs $k$ advances. While reversing the right interval, the left endpoint remains saved, leaving $s-1$ slots. After restoring the left endpoint one can reverse the left interval with all $s$ slots. Conversely those two schedules can be concatenated at that cost. This gives the checkpoint recurrence of Proposition 1 in @Griewank2000,
$ p(n,s)=min_(1 lt.eq.slant k<n) (k+p(k,s)+p(n-k,s-1)). $

To solve it, consider $f_s (n)=max_(r gt.eq.slant 0) (r n-B(s+1,r-1))$ over integer $r$. Pascal's identity follows by counting subsets according to whether they contain the last element. By this identity the difference between successive candidates at $r+1$ and $r$ is $n-B(s,r)$. It changes sign at the stated $t$, with a possible tie at equality. Thus $f_s (1)=0$, and $B(1,t)=t+1$ gives $f_1 (n)=n(n-1)/2$.

Induct on interval length. Evaluate the maxima for $k$ and $n-k$ at $t-1$ and $t$ respectively to get the lower bound
$ k+f_s (k)+f_(s-1) (n-k)
gt.eq.slant t n-B(s+1,t-2)-B(s,t-1)=f_s (n). $
Both choices attain the maxima whenever
$ B(s,t-2) lt.eq.slant k lt.eq.slant B(s,t-1), quad
B(s-1,t-1) lt.eq.slant n-k lt.eq.slant B(s-1,t). $ <ac-split>
The sums of the two lower and two upper endpoints are $B(s,t-1)$ and $B(s,t)$ by Pascal's identity. Every integer in between is a sum of integers from these intervals. For $t=1$ choose $k=1$. Otherwise both parts are automatically positive.

The particular split used on p. 34 of @Griewank2000 for $t gt.eq.slant 2$ can be written by putting $q=B(s-1,t-1)+B(s-2,t-1)$ and taking
$ k=min(B(s,t-1),max(B(s,t-2),n-q)). $
Indeed $q$ lies between the bounds for $n-k$ since $B(s-2,t-1) lt.eq.slant B(s-2,t)$. Clamping $n-q$ to the allowed interval for $k$ keeps it in the second interval as well, since those intervals intersect after reflecting the latter about $n/2$. The two transition lengths are $B(s,t-2)+q=B(s,t-1)+B(s-2,t-1)$ and $B(s,t-1)+q=B(s,t)-B(s-3,t)$. This proves attainment and completes the induction. With full storage the first $n-1$ advances reach the last start. Subtracting these gives the extra work.
]

For ten steps and three slots the capacities are $B(3,1)=4$ and $B(3,2)=10$. The first split is at step four. The count in @ac-cost gives $20-B(4,1)=15$ advances, hence six extra. With nine slots $t=1$ gives nine advances. Using just one slot requires 45 advances, hence 36 extra.

#theorem[
For fixed steps, exact checkpoint copies and a deterministic step evaluation, the full and checkpointed reversals have identical gradients and endpoints.
]
#proof[
The initial state agrees in both runs. Storing or restoring a state preserves its value and time index. If a restored start equals the original one, applying the same forward map gives the same successor. Induction proves that every regenerated start agrees. The recorded evaluation at the last start therefore returns the original endpoint. For any split the right interval is reversed before the left, so induction on interval length gives the same descending sequence of reverse actions. Both sequences start from the same terminal weight. Equal starts give equal stages and the transpose just proved gives equal preceding weights. Backward induction reaches the same initial gradient. When the arithmetic and operation order are reproducible, each of these equalities holds bit for bit. The example tests this stronger property.
]

== From a periodic wave to a boundary section <ac-handoff>

A local potential-flow solver needs the incident field inside the water. The surface potential alone specifies a value on a moving graph. The traces in @ac-triangle return that information to the fixed plane. For this reconstruction use the full elevation, including its mean even in infinite depth, because the requested heights are absolute. Resolve all harmonics through degree $M$ before summing the traces. For each signed mode write $A_k=sum_i (A_i)_k$ and $D_k=sum_i (δ A_i)_k$, where the input variation in @ac-product is now the incident surface rate $(η_t,ψ_t)$. Then $D_k$ is the time derivative of $A_k$.

#proposition[
Each retained mode supplies a harmonic potential with zero vertical derivative at a finite flat bed. The same continuation applied to $D_k$ gives the Eulerian time derivative at fixed position.
]
#proof[
Separate the horizontal exponential $e^(i k dot x)$ from the vertical profile $C_k (z)$. Laplace's equation gives $(C_k)''=κ^2 C_k$ and plane normalisation gives $C_k (0)=1$. The constant mode has profile one by boundedness or the bed condition. For $κ>0$, write the finite-depth solution as a sum of a hyperbolic cosine and sine in $κ(z+d)$. The bed derivative eliminates the sine and normalisation fixes the coefficient. In infinite depth decay removes the growing solution towards the bottom. This recovers equations (2.11) and (2.12) of @Dommermuth1987,
$ C_k (z)=cases(cosh(κ(z+d))/cosh(κ d) &quad "if" d<∞,e^(κ z) &quad "if" d=∞). $
Multiplying numerator and denominator by $e^(-κ d)$ gives the finite-depth expressions
$ C_k (z)=e^(κ z) (1+e^(-2κ(z+d)))/(1+e^(-2κ d)), quad
(C_k)' (z)=κ e^(κ z) (1-e^(-2κ(z+d)))/(1+e^(-2κ d)). $
The residual exponentials are bounded by one for $z gt.eq.slant -d$. Evaluating the numerator difference with `expm1` gives zero at the bed. In deep water $(C_k)'=κ C_k$. If $κ z$ is large, combining it with the logarithm of a nonzero coefficient before exponentiation can keep a representable product finite. Continuation above the plane still amplifies short waves physically.

Define $cal(E)(A)=sum_k A_k C_k (z)e^(i k dot x)$. Each summand has horizontal Laplacian $-κ^2$ times itself and vertical second derivative $κ^2$ times itself. They cancel exactly. At fixed coordinates the profiles and phases are constant in time. Differentiation of this finite sum therefore gives $ϕ_I=cal(E)(A)$ and $∂_t ϕ_I=cal(E)(D)$.
]

The velocity $v_I=(u_I,v_(I,y),w_I)$ and its Eulerian acceleration follow by applying the spatial gradient to the two sums. In each horizontal direction replace $C_k$ by $i k_j C_k$ and in the vertical direction by $(C_k)'$. A point fixed in space measures $∂_t v_I$ in metres per second squared. A particle would also experience the convective term $(v_I dot ∇)v_I$ with the full spatial gradient.

For an outward unit normal $n$ the flux per unit area is $n dot v_I$. The function `extract_offshore_boundary` normalises the supplied directions. A stationary impermeable body must cancel this flux with its scattered field. In the zero applied pressure gauge, integrating the potential-flow momentum equation gives
$ ∂_t ϕ_I+1/2 |v_I|^2+g z+p_"total"/ρ=0. $
Indeed irrotationality makes each convective component $sum_j v_j ∂_j v_l=sum_j v_j ∂_l v_j=∂_l (|v|^2/2)$. The remaining spatial constant is absorbed into the potential gauge. Removing the still-water pressure gives the dynamic pressure
$ p_I=p_"total"+ρ g z=-ρ(∂_t ϕ_I+1/2 |v_I|^2). $ <ac-pressure>
The bracket has units of squared speed. Multiplication by density gives pascals. This pressure uses the entire reconstructed velocity even when the surface expansion has finite order.

The result `OffshoreHandoff` holds one common time and one value per boundary point. The fields `eta_I` and `psi_I` describe the incident surface above that point. The fields `phi_I`, `phi_t_I`, velocity components `u_I`, `v_I`, `w_I`, Eulerian acceleration components `du_I_dt`, `dv_I_dt`, `dw_I_dt`, normal flux `dphi_I_dn`, and dynamic pressure `p_I` refer to the requested height. The timestamp labels the supplied state. Choose points in the fluid, $-d lt.eq.slant z lt.eq.slant η_I$. The continuation solves the interior harmonic problem for the retained plane traces. Its evaluation on the moving surface can differ from the prescribed surface potential by terms beyond the retained degree.

#drawing("hos_offshore_handoff",width:99%,placement:none,caption:[The incident section at $0.3125$ s has positive dynamic pressure under the crest and negative pressure near the trough. The pressure scale spans $±2000$ Pa. Arrows show the velocity multiplied by $2/3$ s in physical coordinates. The vertical guide in the right panel marks the prescribed perturbation centred at $4.5$ m. Its scattered elevation rate combines with the incident rate to give the total.]) <fig-hos_offshore_handoff>

== Why the incident trace moves <ac-split-wave>

In the formulation of @Ducrozet2014, pp. 865–866, equations (3) to (5), write $η=a+b$ and $ϕ=ϕ_I+ϕ_S$. Here $a$ is the incident elevation and $b$ the scattered elevation. Both potentials are harmonic. Subtracting the incident field from the impermeability condition gives $∂_n ϕ_S=-∂_n ϕ_I$ at a fixed solid. At the free surface introduce three traces
$ ψ_I=ϕ_I (x,a,t), quad χ=ϕ_I (x,a+b,t), quad ξ=ϕ_S (x,a+b,t). $
The total surface potential is $χ+ξ$. Evaluating the kinematic and dynamic conditions at $a+b$ and subtracting the known derivatives gives
$ dot(b)=F_η (a+b,χ+ξ)-dot(a), quad
dot(ξ)=F_ψ (a+b,χ+ξ)-dot(χ). $ <ac-scattered>
To see the nonlinear terms, put $Y=∇χ+∇ξ$, $X=∇(a+b)$ and $U=∂_z ϕ_I+∂_z ϕ_S$ on the total graph. The two total rates before truncation are $(1+|X|^2)U-X dot Y$ and $-g(a+b)+((1+|X|^2)U^2-|Y|^2)/2$. Their products contain mixed terms even though both potentials are harmonic. Evaluating the sum by the common HOS operator retains the terms selected by the chosen truncation.

With `trace=:canonical` the scattered potential variable is $ψ_S=χ+ξ-ψ_I$. Then total and incident states subtract directly in the surface variables of @Craig1993. With `trace=:total_surface` the input is $ξ$. This requires transferring the incident trace and differentiating the transfer.

#proposition[
Let $q_j (a)=a^j/j!$ and $D_j=q_j (a+b)-q_j (a)$. Let $R$ project a resolved product to the stored band. Through degree $M$ the incident trace on the common graph is
$ χ=ψ_I+R sum_(i,j gt.eq.slant 1, i+j lt.eq.slant M) D_j E_j A_i. $ <ac-transfer>
The time derivative in @ac-scattered includes a term proportional to the scattered elevation rate. With this term the split equations recover both full HOS rates.
]
#proof[
Expand the same incident harmonic field at $a+b$ and $a$. Subtraction eliminates the zeroth derivative and leaves the difference of the two Taylor powers for each trace. Each $A_i$ has degree $i$ and $D_j$ degree $j$, which gives @ac-transfer. Set $D_0=0$. Multiplying the defining difference by $j$ and adding and subtracting $(a+b) q_(j-1) (a)$ gives
$ D_j=((a+b)D_(j-1)+b q_(j-1) (a))/j. $
This recurrence avoids subtracting nearly equal powers. Differentiating the two powers directly gives
$ dot(D)_j=D_(j-1) dot(a)+q_(j-1) (a+b) dot(b). $
Therefore, over the same index pairs as in @ac-transfer,
$ dot(χ)=dot(ψ)_I+R sum_(i,j) (D_j E_j dot(A)_i+
 (D_(j-1) dot(a)+q_(j-1) (a+b) dot(b)) E_j A_i). $ <ac-transfer-rate>
First obtain $dot(a)$ and $dot(ψ)_I$ from the incident rates and $dot(A)_i$ from @ac-product. Form $χ$ and apply the total operator once. Its first rate determines $dot(b)$ by @ac-scattered without using $dot(χ)$. The expression in @ac-transfer-rate now gives the incident trace rate to subtract from the second rate. Adding the two components back gives $dot(a)+dot(b)=F_η$ and $dot(χ)+dot(ξ)=F_ψ$ by cancellation. This is the exact chain rule for the retained transfer.

If $b=ξ=0$, the recurrence gives $D_j=0$ at every degree. The total state is the incident state. The first equation gives $dot(b)=0$, so every $dot(D)_j$ vanishes too. Hence $dot(χ)=dot(ψ)_I$ and $dot(ξ)=0$. The canonical split has the same property by direct subtraction.
]

The field `interaction` subtracts the isolated scattered rates from `rhs_scattered`. Its magnitude measures what is missed by independent evolution. The local example prescribes a perturbation near a possible obstacle. Predicting the response of a particular body also requires its geometry and a boundary solver.

== Five decisions for one incoming wave <ac-experiment>

Run these five parts in order in the same Julia session. The calculation uses the CPU, DoubleFloats for the second precision and WaterWaveBase for the checkpoint plan.

=== Weigh the last cosine

Predict an integral of four for the squared endpoint cosine on eight metres. Compare the two directional pairings for four incident amplitudes. Restoring full weight to the last cosine adds half the length times the endpoint product. The last potential coefficient of the perturbation and the last elevation coefficient of the weight both vanish. Only two endpoint products remain in the change of the pairing defect.

#example("tut_adjoint_coupling-1")

=== Choose a perturbation size

For a dimensionless increment $h$, define $f(h)$ as the terminal crest in metres for initial state $u+h v$. Taylor expansion of $f(h)$ and $f(-h)$ cancels even powers on subtraction. Division by $2h$ leaves $f'(0)+h^2 f'''(0)/6+O(h^4)$. If each computed height has absolute error at most $e$, the quotient can incur an additional error $e/|h|$. Balancing the two terms explains why both ends of the tested range perform poorly. The tangent follows @ac-rk forward to check the adjoint independently.

#example("tut_adjoint_coupling-2")

=== Keep three step starts

Compare the final state and gradient component by component with the full run. Use @ac-cost to distinguish all unrecorded advances from extra recomputations.

#example("tut_adjoint_coupling-3")

=== Test a submerged section

The last input index is eight. Four factors reach index 32, so 65 equispaced columns resolve all signed harmonics. To test harmonicity without differencing error, take the vertical velocity coefficient $w_k$ at $z±h$. Each exponential $e^(±κ z)$ has difference $±2sinh(κ h)e^(±κ z)$. By linearity
$ (w_k)' (z)=κ (w_k (z+h)-w_k (z-h))/(2sinh(κ h)) $
for every nonzero mode. The constant mode has zero vertical velocity. Adding $i k u_k$ now tests the Laplacian coefficient by coefficient. Check the bed flux separately and compare the pressure along the crest column with @ac-pressure.

#example("tut_adjoint_coupling-4")

=== Move the two graphs together

A prescribed elevation and potential perturbation peaks at $4.5$ m. First suppress it to test exact cancellation. Then move the incident and scattered states along their respective rates. The transferred incident potential equals the total trace minus the scattered trace. For its time derivative combine centred differences at $h$ and $2h$ with weights $4/3$ and $-1/3$. Their second-order errors cancel since $4 h^2 /3-(2h)^2 /3=0$, leaving a fourth-order check of @ac-transfer-rate.

#example("tut_adjoint_coupling-5")
