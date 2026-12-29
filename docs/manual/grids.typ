// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Which waves fit on the grid? <nyquist>

In direction $r$ use $x_j=j L_r/N_r$ for $0 lt.eq.slant j<N_r$. A forward transform uses the negative exponential and divides by the number of grid points. The inverse is a Fourier series with no extra scale. The first index stores harmonics from zero to $floor(N_1/2)$, the second follows cyclic order with the negative indices at the end. For a real field conjugation reverses *both* signs. Retaining only one quadrant and its opposite, as a literal reading of @Ducrozet2026, equations (9) and (10), might suggest, loses $cos(x-y)$. The arrays `u.eta` and `u.psi` store these normalized coefficients. The first element is the mean.

== Endpoint geometry and the metric

On $N=2K$ samples the two exponentials at $±K$ coincide. The chosen real interpolant represents an endpoint amplitude $a$ by coefficients $a/2$ at each sign, and adds both signs on return. Split each even coordinate independently. At an intersection of $r$ such boundaries each of the $2^r$ sign choices carries $2^(-r)a$. An operator diagonal in the signed representation therefore acts there by the arithmetic mean of its multipliers. A first derivative along that endpoint vanishes on the nodes, whereas a second derivative multiplies by $-(2π K/L)^2$.

Parseval's identity for the interpolant gives $2^r |2^(-r)a|^2=2^(-r)|a|^2$. In addition multiply by two when the conjugate partner lies in the unstored part of the first axis. Thus a lone endpoint has weight one half before conjugate multiplicity and a corner one quarter. Recombination is the orthogonal projection onto equal signed coefficients because their least-squares common value is their average. For diagonal metric $B$ on the stored real degrees of freedom, self-adjointness means $B A=A^* B$. Multiplication by $B^(-1/2)$ on both sides proves that $B^(1/2) A B^(-1/2)$ is Hermitian.

A four-node check uses $η=cos x$, $d=log(3)/2$. The flat symbols at one and two are $1/2$ and $8/5$. Multiplication by $cos x$ gives a factor of one half in either direction. The first flux correction between the cosines is therefore $(2-4/5)/2=3/5$. The constant output vanishes and the third harmonic is projected away. Raw nodal cross pairings give $3/5$ and $3/10$. Both physical pairings give $3/10$. A weak mean check alone misses other errors. Let $Π$ denote the orthogonal Fourier band projection; if a trace $χ$ obeys $Π χ=ψ$, then $∫ ∇ η dot ∇(χ-ψ)=-∫ Δ η (χ-ψ)=0$ for retained $η$, independently of the lost modes. With $η=ψ=cos(K x)$, differentiating only after lifting supplies the mean $-K^2/2$ from $-b$ to cancel the mean of $-η Δ ψ$. Nodal first differentiation loses it.

#drawing("nyquist-pair",caption:[The sine at harmonic four vanishes on eight nodes. The nine samples distinguish both quadratures. Lines join samples only.],placement:none) <fig-nyquist-pair>

== Translation and momentum <momentum>

For the symmetry argument of @Benjamin1982 and @Olver1993 take $I_r=∫ η ∂_r ψ dif x$. Its canonical vector field is $(-∂_r η,-∂_r ψ)$. Horizontal translation leaves every multiplier and integral in @canonical invariant. On a band closed under translation the derivative of the energy along this generator vanishes. Antisymmetry of the canonical pairing then gives $dot(I)_r=0$. This includes odd grids and even grids explicitly restricted to a strict band in that direction. Nonlinear stepping must preserve the restriction. Zeroing the endpoint only initially is insufficient.

#theorem[Retaining one endpoint cosine destroys this general conservation law even with exact products.] <endpoint>
#proof[
Take $L=2π$, $N=2K$, $K gt.eq.slant 2$, $q=K-1$, $η=a cos(K x)$ and $ψ=cos x+sin(q x)$. In the unrestricted derivative $∫ (η_t ψ_x-η_x ψ_t)$ the first pairing needs only interior modes. In the second pairing $η_x=-a K sin(K x)$ is orthogonal to the endpoint cosine. Projection therefore removes exactly that pairing. The missing sine coefficient of the quadratic potential rate is $(μ_1 μ_q+q)/2$, from the mixed products $μ_1 μ_q cos x sin(q x)+q sin x cos(q x)$. The pure squares contain no sine. Gravity gives no sine either. Thus the projected rate divided by length is
$ -a K(q+μ_1 μ_q)/4+O(a^2). $
The remainder vanishes identically at order two. At higher order every additional potential term contains at least one $η$ and the pairing supplies another. This proves the assertion at either depth and extends along any coordinate of a rectangle. Energy and volume still follow from the preceding chapter.
]

With eight nodes, $a=1/64$ and deep water the rate is $-3/32$. Nine nodes give zero. On four nodes $ψ=cos(x-π/4)$ gives the sine coefficient $1/2$ and the rate $-1/2$ for $a=1$. Multiplying this potential by $cos y$ changes the flat symbol to $sqrt(2)$ and adds the transverse gradient square. The first sine contribution doubles, the transverse square subtracts its increment and averaging $cos^2 y$ gives a final rate $-1/4$ on a four by five grid. The odd direction retains its symmetry.

For an implemented symmetry from `WaterWaveBase.symmetries` compare `apply_symmetry` before and after the rate evaluation. Differentiate a continuous shift at zero and compare `symmetry_generator`. A tangent check differentiates @triangle by the product rule, replacing each $q_j$ in turn by $q_(j-1) δ η$ for $j>0$, and each $A_i$ by its variation starting with $δ ψ$. Fixed multipliers and the final projection commute with this differentiation. This gives the exact finite-dimensional action used in `jacobian_action!`.

== Why an endpoint is not a mean

Pinning a single physical sample to adjust the water level couples every Fourier mode rather than acting on the constant mode alone. A cosine basis outside the periodic interface illustrates why correcting a single sample differs from setting the spectral mean. Consider a cosine expansion on $J$ intervals. Give the endpoint samples half weight. For the impulse at zero the inner product with each cosine equals $1/2$. Summing the geometric progression for the doubled frequency gives squared norms $J$ for the two endpoint modes and $J/2$ otherwise. Thus the impulse has coefficients $c_m=1/(2J)$ at the endpoints and $1/J$ inside. Adding gravity at that sample couples the oscillators through
$ dot.double(q)_m=-ω_m^2 (q_m+c_m sum_j q_j). $
On positive frequencies put $u_m=ω_m sqrt(c_m)$ and conjugate the stiffness by the diagonal matrix of $u_m$. The result is the original diagonal plus $u u^⊤$, hence positive. A zero frequency is constant or affine and acts as prescribed forcing on that subspace. A mean correction belongs on the constant coefficient itself.
