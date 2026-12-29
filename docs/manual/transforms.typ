// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= What does one derivative cost? <counts>

Count a forward or inverse transform of one real scalar field once, even in a batch. Start and finish with spectra and exclude diagnostics. The number of samples in each transform also matters. Use the padded lengths from @padding and the actual rounded lengths reported by the workspace when comparing costs.

== Integrating the disturbed layer

Integrate incompressibility between zero and the graph. The graph flux equals the flat derivative minus the divergence of the integrated horizontal velocity. Leibniz' rule expresses that velocity integral as $∇ Q-ψ∇ η$, with $Q=∫_0^η ϕ dif z$. Write $Q_m$ here for a *local transport moment*, distinct from the energy integral in @canonical. Integrating each vertical power gives
$ Q_m=sum_(j=1)^(m-1) q_j E_(j-1) A_(m-j). $
The correction $op("div")(ψ ∇ η)$ has degree two only. Since $Q_2=η ψ$, the quadratic flux is $G A_2-op("div")(η ∇ ψ)$. At every higher degree it is $G A_m+P Q_m$. Thus one can sum the needed moments before a forward transform.

Let $D$ count horizontal axes. Denote the triangular number by $L_r=r(r+1)/2$. For $A_i$ the derivative orders one to $M-i$ supply both the inverse trace and the lower velocities. Their sum over $i$ is $L_(M-1)$. No derivative of order zero needs another inverse since the trace was formed at the nodes. The following counts are for both rates together.

#table(columns: (1.5fr,1fr,1.25fr,1.65fr), table.header([Rule],[Order],[Forward],[Inverse]),
[West],[$1$],[$0$],[$0$],
[West],[$2$],[$D+2$],[$D+2$],
[West],[$3$],[$D+4$],[$D+4$],
[West],[$M gt.eq.slant 4$],[$M+2$],[$L_(M-1)+2D+1$],
[Velocity only],[$1$],[$2$],[$2D+1$],
[Velocity only],[$2$],[$3$],[$2D+4$],
[Velocity only],[$M gt.eq.slant 3$],[$M+2$],[$L_(M-1)+2D+2$])

For West at two and three add one inverse for height and $D$ for the potential gradient. Forward work comprises $M-1$ new traces, $D$ horizontal products, one moment at three and one Bernoulli field. From four on, form both gradients. The lower nonlinear fluxes now share one forward transform, the top moment uses another and Bernoulli uses one, besides the $M-1$ traces.

For velocity only the two outer products always return separately. At one, invert the flat derivative and both gradients. At two also use height, the second vertical derivative and the inverse of $G A_2$. At higher orders the top velocity is the inverse of the top flux minus $s w_(M-2)$. This adds one inverse to the triangle, height and both gradients. The forward count adds the top moment to the new traces and the two rates. In particular the consistent cubic evaluation uses ten transforms on a line and twelve on a rectangle.

#drawing("transform-work",caption:[Measured forward and inverse scalar transform counts compared against the formula total for West rates in one and two dimensions, excluding diagnostics.],placement:none) <fig-transform-work>

For orientation on a single desktop processor core, one zero-allocation `West()` call to `rhs!` on 4096 grid points executes 10 transforms of padded length 8232 in roughly 0.18 ms at order three, and 20 transforms of padded length 12348 in roughly 0.57 ms at order five. On a 256 by 256 rectangle the corresponding evaluations execute 12 transforms on a 525 by 525 padded grid in roughly 17.9 ms at order three, and 22 transforms on a 784 by 784 padded grid in roughly 56.6 ms at order five. Actual wall-clock time scales with the transform count, the smooth padded grid lengths of @padding and the host processor.

For a flux alone ending at $G_n$, $n>0$, keep the horizontal product channel throughout. The forward count is $n+D$ plus one when $n gt.eq.slant 2$, the inverse count $L_n+D+1$. For the potential rate through degree $n+1$ only velocities through $n$ matter. The forward and inverse pairs at $n=1,2$ are $(1,D+1)$ and $(2,D+4)$. For $n gt.eq.slant 3$ the top moment and one final rate give $(n+1,L_(n-1)+2D+2)$. This counts a construction, without charging for the unused other output.

== A lower bound with its hypotheses

Within a derivative triangle that recovers the derivative fields by constant real mixing of inverse channels, $r$ requested vertical orders need $r$ channels on sufficiently large grids. Evaluate their symbols at axial frequencies $l p$, $1 lt.eq.slant l lt.eq.slant r$, and divide column $j$ by $p^j$. As $p$ increases the matrix tends to $(l^j)$ since every hyperbolic tangent tends to one. Its determinant is the product of the $l$ times a Vandermonde determinant with distinct nodes. It stays nonzero for sufficiently large $p$ at each fixed depth. This proves independence and the direct evaluation attains the bound.

#theorem[In the following three-stage implementation the cubic totals above are minimal. The first stage reconstructs $η,G ψ,P ψ,∇ ψ$ by constant real mixing. The second has its own forward and inverse pair for $G(η G ψ)$. The last reconstructs spectra of $η ∇ ψ,A_3,Q_3$ and the nonlinear Bernoulli rate by constant real mixing.]
#proof[
Set $ψ=0$ to isolate height. At the origin one sine along each axis isolates each gradient. Two axial cosines at frequencies $k,2k$ separate $G$ and $P$ because $tanh(2k d)<2tanh(k d)$ at positive depth and the deep ratio is one. Thus the first stage needs $D+3$ channels. For the last stage take $η=0$ to isolate the nonzero quadratic Bernoulli field. Scaling $η$ separates the remaining linear and quadratic powers of height. Unit height and axial sines separate the $D$ gradient products. At unit height $A_3=(G^2-P/2)ψ$ and $Q_3=-G ψ/2$. The multiplier ratio apart from the common factor is $k(tanh(k d)-1/(2tanh(k d)))$. With $t=tanh(k d)$ its increase from $k$ to $2k$ is $k t(4/(1+t^2)-3/2)>0$. Hence both final fields are required. The total is $(D+3)+2+(D+3)$ and the construction realizes it.
]

Allowing arbitrary dense spatial differentiation invalidates a universal claim. Invert both inputs once, apply every multiplier as a matrix on nodal values and transform the two assembled nonlinear outputs once each. This costs four, at the price of dense algebra. In this whole-field model with scalar constant mixing, a single input combination cannot determine the bilinear flux. Varying the unseen combination changes one factor while holding the visible one fixed. The product is nonzero, for example with opposite signed axial frequencies two and minus one in the flux. The quadratic potential rate alone uses only $ψ$, whereas its cubic term also depends on $η$. The two output fields are independent since setting $η=0$ isolates the potential rate and the opposite-frequency test gives flux. With a nonzero example for the cubic term obtained from $η=ψ=cos x$ in deep water, or a positive-frequency input at finite depth, degree separation gives the same conclusion. Thus flux alone needs three, potential alone two at quadratic order and three thereafter. These lower bounds concern the specified scalar channels. A general optimum over all algorithms is a different question.
