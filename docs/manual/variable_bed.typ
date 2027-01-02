// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Variable bathymetry and visco-potential damping <variable-bed-hos>

After 112 s the highest sampled crest of a packet over a submerged bar is 21.5 percent taller than its flat-bed counterpart. The energy changes by less than one part in a million. A fixed impermeable bed redistributes the wave field without doing work. A viscous boundary layer can remove energy even when the bed stays still. How can we tell these effects apart?

In @fig-hos_variable_bed_blender the middle of each crest falls behind as it crosses a mound. Waves arriving from different directions then concentrate behind the summit. We start with the simplest change of direction, reflection by a train of ripples. Its initial growth can be predicted by hand.

#drawing("hos_variable_bed_blender", placement:none, width:98%, caption:[An oblique train bends over the submerged mound at 20 s. The near section cuts the bed close to its summit at $x=16$ m. The surface and the bed come from the inviscid calculation on 129 by 97 nodes. The visible part spans about 20 m across the 36 m wide box. The bed depth is enlarged 5.6 times and the surface displacement 38 times. Colour gives elevation before illumination and reflection.]) <fig-hos_variable_bed_blender>

Run the five examples in order in one Julia session with HighOrderSpectral, WaterWaveBase and WaveTimeSteppers. The experiments use metres and seconds, with gravitational acceleration $g=1$ metre per second squared and density $ρ=1$ kilogram per cubic metre. The formulas allow general positive $g,ρ$. All reported bed elevations are measured upwards.

== Two independent expansions

Let $x$ denote one or two periodic horizontal coordinates. Give `VariableBedHOSProblem` the positive still-water depth $d(x)$ as `bathymetry`. The bed is at $z=-d(x)=-h_0+β(x)$, where $h_0$ is the reference depth and $β=h_0-d$. A positive $β$ raises the bed. The keyword `depth` sets $h_0$ and defaults to the mean of the samples. The physical water column is $d+η$, which must remain positive. The volume is $integral_Ω (d+η) dif x$ even when the chosen $h_0$ differs from the mean.

Write $∇$ and $Δ$ for horizontal derivatives and put $ψ(x,t)=φ(x,η(x,t),t)$. Irrotational incompressible motion gives $φ_(z z)=-Δ φ$. Material conservation of the level function $z+h_0-β(x)$ on the stationary bed gives
$ φ_z=∇β dot ∇φ quad "at" quad z=-h_0+β. $ <vbh-bed>
Here $∇φ$ is differentiated at fixed $z$ before evaluation. This distinction produces the bed-slope terms. The surface degree $M$ counts factors of $η$ and $ψ$. The separate bottom degree $M_b$ counts factors of $β$, including differentiated factors, in each extension from the reference surface. Both orders are integers at least one. The construction uses the two horizontal derivatives in @Liu1998a, equations (5.3)–(5.7), and the independent bottom order of @Gouin2016a, equations (17)–(21).

=== From a plane trace to the bed and back

Write $K=sqrt(-Δ)$, with symbol $k=abs(bold(k))$ on $exp(i bold(k) dot x)$. Define $S=op("sech")(h_0 K)$, $T=tanh(h_0 K)$ and $G=K T$. Fix a surface degree and call its value on $z=0$ the plane trace $A$. Let $q$ denote the induced vertical derivative at $z=-h_0$.

#proposition[
The harmonic extension with data $φ(0)=A$ and $φ_z (-h_0)=q$ is
$ φ(z)=F(z)A+B(z)q, quad F(z)=S cosh((z+h_0)K), quad B(z)=S sinh(z K)/K. $ <vbh-basis>
Its upper vertical derivative is $G A+S q$ and its lower value is $S A-(T/K)q$.
]
#proof[
For a single mode $k>0$ the vertical equation is $f''=k^2 f$. A multiple of $cosh(k(z+h_0))$ has zero derivative at the reference bed. Dividing by $cosh(k h_0)$ sets its value at zero to one. A multiple of $sinh(k z)$ vanishes at zero. Dividing by $k cosh(k h_0)$ sets its derivative at the reference bed to one. The difference of two solutions with identical data has zero coefficient on each of these two independent functions. Differentiating at zero and evaluating at the bed gives the stated multipliers. At $k=0$ the solution is $A+z q$, so the continuous values of $B(z)$ and $T/K$ are $z$ and $h_0$. This also proves uniqueness of the mean mode.
]

The diagnostic `bed_potential!` reports only $-(T/K)q$ summed over surface degrees, as packed Fourier coefficients. The factor $S$ enters the surface response instead. Confusing the two changes both the phase and the size of a reflected mode.

#proposition[
Set $b_j=β^j/j!$, $φ_0=F A$ and $φ_n=B q_n$ for $n gt.eq.slant 1$. The unique Taylor solution of @vbh-bed through bottom degree $M_b$ is
$ q_n=sum_(j=1)^n op("div") [ b_j ∇ ∂_z^(j-1) φ_(n-j) (-h_0) ], quad
  q=sum_(n=1)^(M_b) q_n . $ <vbh-rec>
Each $q_n$ has zero horizontal mean. The remainder in the bed condition starts at degree $M_b+1$.
]
#proof[
Replace $β$ with $λ β$ to count powers of the bed amplitude. Use $φ=sum_(n=0)^(M_b) λ^n φ_n$ and Taylor expand the two sides of @vbh-bed about $-h_0$. At degree zero the derivative of $F A$ vanishes. For $n gt.eq.slant 1$, write all traces at $-h_0$. The coefficient of $λ^n$ gives
$ q_n + sum_(j=1)^n b_j ∂_z^(j+1) φ_(n-j)
   = sum_(j=1)^n b_(j-1) ∇β dot ∇ ∂_z^(j-1) φ_(n-j). $
The explicit slope supplies one factor of $λ$ on the right. Move the sum on the left to the right. Harmonicity turns $-∂_z^(j+1)$ into $Δ ∂_z^(j-1)$, and $b_(j-1) ∇β=∇ b_j$. The product rule gives exactly the divergence in @vbh-rec. Every input degree $n-j$ is smaller than $n$, so induction determines each coefficient and cancels every term through $M_b$. Periodic integration annihilates each divergence separately. For smooth traces with bounded Taylor remainders the boundary residual is $O(λ^(M_b+1))$ as $λ$ tends to zero. The coefficient identity also holds as a formal series.
]

All the derivatives in this recursion are explicit. For integers $r gt.eq.slant 0$ the even and odd derivatives at $-h_0$ of $F A$ are respectively $K^(2r) S A$ and zero. Those of $B q_n$ are $-K^(2r) (T/K) q_n$ and $K^(2r) q_n$. These identities follow by differentiating twice at a time. In particular
$ q_1=op("div")(β ∇ S A), quad q_2=-op("div")(β ∇ (T/K) q_1). $
The first correction to the flat flux is $S q_1$. For a constant uplift $β=a$ this equals $-a K^2 S^2 A$, precisely the first variation of $K tanh(K(h_0-a)) A$.

=== Close the free surface

Let $P=G+S sum_(n=1)^(M_b) Q_n$, where the linear map $Q_n$ sends $A$ to $q_n$ by @vbh-rec. Even vertical derivatives at zero act by $E_(2r)=K^(2r)$, odd ones by $E_(2r+1)=K^(2r) P$. This follows from $φ(0)=A$, $φ_z (0)=P A$ and $φ_(z z)=K^2 φ$. The order of these factors matters because $P$ couples horizontal modes. Put $e_j=η^j/j!$.

#block(breakable: false)[
#proposition[
The plane traces $A_m$ and vertical surface velocities $W_m$ of degree $m$ satisfy
$ A_1=ψ, quad A_m=-sum_(j=1)^(m-1) e_j E_j A_(m-j) quad (m>1), $
$ W_m=sum_(j=0)^(m-1) e_j E_(j+1) A_(m-j) . $ <vbh-speed>
The common cutoff of @West1987 keeps through degree $M$ both right-hand sides
$ η_t=(1+s)W-∇η dot ∇ψ, quad ψ_t=-g η-1/2 abs(∇ψ)^2+1/2 (1+s)W^2, $ <vbh-rates>
where $W=sum_(m=1)^M W_m$ and $s=abs(∇η)^2$. These rates assume zero viscosity and zero surface tension.
]
]
#proof[
Taylor expansion of $φ(x,η)$ gives the degree $m$ coefficient $sum_(j=0)^(m-1) e_j E_j A_(m-j)$. Its only prescribed degree is $ψ$ at $m=1$. Isolating the term with $j=0$ yields the trace recursion. Expanding $φ_z (x,η)$ shifts the derivative by one and gives @vbh-speed. At the graph the horizontal fluid velocity is $U=∇ψ-W ∇η$. Material conservation of $z-η$ gives $η_t=W-U dot ∇η$. Bernoulli's equation and the chain rule give $ψ_t=-g η-(abs(U)^2+W^2)/2+W η_t$. Substituting $U$ cancels the two mixed terms in the latter equation and yields @vbh-rates. Taking coefficients of the same degree on both sides fixes the cutoff in each product.
]

The alternative `DommermuthYue()` keeps the outer products of the truncated $W$ as in @Dommermuth1987, equation (2.8). It includes higher degrees without all the corresponding terms of the extension. The conservation argument below uses `West()` throughout.


== Predict a reflected wave <vbh-bragg>

Choose a plane incident wave $η_i=A cos(θ)$, where $θ=bold(k) dot x-ω t$. In this experiment $A$ denotes elevation amplitude. The flat dispersion relation and surface potential are
$ ω^2=g k tanh(k h_0), quad ψ_i=g A sin(θ)/ω . $
Indeed $∂_t ψ_i=-g η_i$ and $G ψ_i=∂_t η_i$. Put $β=a sin(bold(b) dot x)$. Class I resonance in @Liu1998a, equation (3.4), means that the difference mode $bold(l)=bold(k)-bold(b)$ has the same frequency. Since the derivative of $k tanh(k h_0)$ is $tanh(k h_0)+k h_0 op("sech")^2(k h_0)>0$ for $k>0$, this is equivalent to $abs(bold(l))=k$. In one dimension reflection requires $l=-k$, hence $b=2k$.

#proposition[
At resonance the magnitude of the secular reflected elevation divided by the incident amplitude is
$ R(t)= (g a abs(bold(k) dot bold(l)) t)/(4 ω cosh^2(k h_0)). $ <vbh-reflection>
For head-on incidence this reduces to $a k ω t/(2 sinh(2 k h_0))$. Both expressions give the leading term for weak ripples and a small incident wave, with $a>0$.
]
#proof[
Retain precisely the terms linear in each of $a$ and $A$. Write $θ_±=(bold(k)±bold(b)) dot x-ω t$. The first-order bed term in the kinematic equation is $S op("div")(β ∇ S ψ_i)$. Before its divergence the vector is
$ (g A a bold(k))/(2 ω cosh(k h_0)) (sin(θ_+)-sin(θ_-)). $
Differentiation and the outer $S$ give the difference-mode forcing $F cos(θ_-)$, with
$ F=-(g A a bold(k) dot bold(l))/(2 ω cosh(k h_0) cosh(abs(bold(l)) h_0)). $
The dynamic equation at this degree is $∂_t ψ_r=-g η_r$. Differentiate the forced kinematic equation $∂_t η_r=G ψ_r+F cos(θ_-)$ once. At resonance it becomes
$ ∂_t^2 η_r+ω^2 η_r=F ω sin(θ_-). $
Applying the oscillator on the left to $t cos(θ_-)$ gives $2 ω sin(θ_-)$. The growing part is therefore $F t cos(θ_-)/2$. Zero initial scattered fields require $η_r (0)=0$ and $∂_t η_r (0)=F cos(bold(l) dot x)$. Adding $F sin(ω t) cos(bold(l) dot x)/(2 ω)$ satisfies these initial conditions. Dividing the magnitude of the growing amplitude by $A$ gives @vbh-reflection, in agreement with @Liu1998a, equations (4.6)–(4.8). In one dimension substitute $abs(k l)=k^2$ and $g k=ω^2/tanh(k h_0)$. The double-angle identity gives the claimed reduction.
]

The bounded part vanishes after one period $P=2π/ω$. At that time in one dimension the reflected elevation is $F P cos(k x)/2$. Substitution into the first-order kinematic equation gives the potential $-g F P sin(k x)/(2 ω)$. Thus at positive $k$ a right-going coefficient satisfies $hat(ψ)=-i g hat(η)/ω$ and a left-going one has the opposite sign. The modulus of $hat(η)-i ω hat(ψ)/g$ extracts the reflected physical amplitude. Divide by $A=1/64$ to obtain the fraction measured below. For $k=g=1$, $h_0=0.7$ and $a=0.001$ it is about $0.001649735$. Linear growth describes the initial transfer while the incident wave remains nearly unchanged.

=== Check the bottom trace independently

Use a second bed whose shape follows from the exact solution. Take $Y=z+0.65$, $c=0.02$ and
$ φ=sin x cosh Y+c sin(3x) sinh(3Y), quad
  Ψ=cos x sinh Y+c cos(3x) cosh(3Y). $
Each term is harmonic by direct differentiation. The identities $Ψ_Y=φ_x$ and $Ψ_x=-φ_z$ imply $0=Ψ_x+Y' Ψ_Y=-φ_z+Y' φ_x$ along a graph of constant $Ψ$. The zero streamline through the small root satisfies
$ sinh Y+c(2 cos(2x)-1) cosh(3Y)=0 . $
Indeed $cos(3x)/cos x=2 cos(2x)-1$ extends through the zeros of $cos x$. On $abs(Y) lt.eq.slant 0.08$ the derivative is at least $1-0.18 sinh(0.24)>0$, and the values at the endpoints have opposite signs since $sinh(0.08)>0.06 cosh(0.24)$. This selects a unique smooth root. The depth is $0.65-Y$.

The exact potential at $Y=0$ is $sin x$. At the flat surface $Y=0.65$ the prescribed trace is $ψ=sin x cosh(0.65)+c sin(3x) sinh(1.95)$. The incident extension alone gives $S ψ=sin x+c sin(3x) tanh(1.95)$ at $Y=0$. Subtraction yields the independent target $-c sin(3x) tanh(1.95)$ for `bed_potential!`.

#example("tut_variable_bed_hos-1")

The maximum trace errors decrease by a factor close to ten at each of these four orders. This is geometric decay over the measured range. The Bragg comparison instead approaches the accuracy of a formula that omits higher powers of the ripple amplitude. Increasing $M_b$ cannot supply the missing orders in that prediction.

== Follow the energy through the bar <vbh-conservation>

For fixed topography let $P$ be the finite bottom approximation above. Define $cal(G)_P (η)ψ$ by expanding the graph flux $(1+s)W-∇η dot ∇ψ$ with that plane operator. Write $G_j (η)$ for its part homogeneous of degree $j$ in $η$ and let $G^M=sum_(j=0)^(M-1) G_j (η)$. The superscript here denotes a cutoff. The Hamiltonian used by `energy` at zero tension is
$ cal(H)_M=ρ/2 integral_Ω (g η^2+ψ G^M ψ) dif x . $ <vbh-ham>

#proposition[
With a stationary bed and zero viscosity, the two West rates are the canonical derivatives $η_t=δ_ψ cal(H)_M /ρ$ and $ψ_t=-δ_η cal(H)_M /ρ$. The truncated energy and volume are constant in continuous time for the exactly projected Fourier equations.
]
#proof[
First show that $P$ is symmetric. Take two plane traces $f$ and $h$ and form their finite bottom extensions above the bed $-h_0+λ β$. Apply Green's identity to the difference of the two cross products. The side terms cancel by periodicity. At the lower surface the unnormalised normal derivatives vanish through degree $M_b$ by @vbh-rec. At the upper plane the traces are exactly $f,h$. Consequently
$ integral_Ω (f P(λ)h-h P(λ)f) dif x=O(λ^(M_b+1)). $
The left side is a polynomial of degree at most $M_b$. Every coefficient vanishes, so the identity holds at $λ=1$. For a constant trace all the derivatives in the first bottom correction vanish and induction makes each later correction zero. Hence $P 1=0$.

Next regard $φ_z (0)=P φ(0)$ as a boundary relation for the formal harmonic series between the planes $z=0$ and $z=η$. The integral over this layer is oriented, so the same calculation applies for negative $η$. For a plane trace $A$ consider
$ J=1/2 integral_Ω A P A dif x
   +1/2 integral_Ω integral_0^η (abs(∇φ)^2+φ_z^2) dif z dif x. $
Integrating by parts cancels the lower term against the first integral. The remaining boundary term is $integral_Ω ψ cal(G)_P (η) ψ dif x/2$. These identities hold coefficient by coefficient because the harmonic series satisfies Laplace's equation and the plane relation.

Vary the trace and the height. The symmetric plane term contributes $integral_Ω δ A P A dif x$. Integration by parts of the field variation cancels this again at zero. The varied upper limit contributes the surface kinetic density times $δ η$. At fixed $z$ the potential variation evaluated on the graph equals $δ ψ-W δ η$. With $q=cal(G)_P (η)ψ$ the result is
$ δ J=integral_Ω q δ ψ dif x+
  integral_Ω ( (abs(U)^2+W^2)/2-W q ) δ η dif x. $
Substitute $U=∇ψ-W∇η$ and $q=(1+s)W-∇η dot ∇ψ$. The coefficient of $δ η$ reduces to $(abs(∇ψ)^2-(1+s)W^2)/2$. Adding gravity and multiplying by $ρ$ gives both derivatives in @vbh-rates. Keeping energy terms of total degree through $M+1$ keeps exactly rates of degree through $M$ because each variation removes one field factor. Restricting variations to the Fourier band orthogonally projects both derivatives. The canonical energy rate is the difference of two identical inner products and is zero.

Finally a constant added to $ψ$ adds the same constant to the harmonic extension and leaves $J$ unchanged because $P 1=0$. Taking this constant variation yields $integral_Ω η_t dif x=0$. The depth is fixed, so volume is conserved as well.
]

The bar raises the bed by $0.46 exp(-((x-L/2)/48)^4)$ on a period $L=128π$. The initial Gaussian envelope is centred at $L/4$, with carrier wavenumber $1/4$. For each positive harmonic the potential selects the right-going reference wave. The calculation keeps the quadratic surface terms and uses 280 steps of length 0.4 s. The method of @Lawson1967 integrates the reference oscillation analytically and the remaining force with the classical fourth-order formula. The energy test measures the time error of this computation. Topography breaks translation symmetry, so water momentum need not remain constant.

#example("tut_variable_bed_hos-2")

The crest comparison uses the largest sampled elevation in each run at the same instant. At a fixed location the phase lag alone could be mistaken for attenuation. The ratio of the sampled maxima is 1.215 while the relative energy change on the bar is about $-2.6 times 10^(-7)$.


== Separate bottom order from spatial resolution <vbh-resolution>

A spatial grid can represent a converged solution of a poor bottom approximation. In the first experiment at 257 nodes, leave every quantity fixed except $M_b$. The first-order profile differs from the fifth by more than half the incoming amplitude. The third-order difference is smaller by a factor of about 35. These differences are measured against another finite-order profile. They do not estimate the error of order five itself.

=== Why the intermediate grid is larger

The divergence in @vbh-rec must act on the product before projection. At surface degree $i$ the output velocity can contain $i$ surface factors and as many as $i M_b$ bed factors. To see this, the first trace contains no bed factor. Suppose each earlier trace $A_l$ contains at most $(l-1)M_b$ such factors. The derivative $E_j$ adds at most $M_b$ and multiplication by $e_j$ adds none. Thus the next trace $A_i$ contains at most $(i-1)M_b$, and its extension adds at most one more group of $M_b$. The velocity products obey the same bound after adding degrees.

#block(breakable: false)[
#proposition[
Let each input have Fourier indices of magnitude at most $K_*$ along a chosen axis. A padded transform of length $N>(r+1) K_*$ on that axis suffices for the retained output of a product with at most $r$ factors, including intervening Fourier multipliers. One can take $r=M(1+M_b)$ for the common cutoff and $r=2 M(1+M_b)+2$ for the full velocity products.
]
]
#proof[
Any exact final index has magnitude at most $r K_*$. To alias into the retained band a different index must have magnitude at least $N-K_*>r K_*$. This excludes final aliases. Consider any contributing path to a retained coefficient. An intermediate index $v$ formed from $j$ inputs has $abs(v) lt.eq.slant j K_*$. The remaining inputs must bring it back into the band, so $abs(v) lt.eq.slant (r-j+1)K_*$. Adding these bounds gives $2 abs(v) lt.eq.slant (r+1)K_*<N$. Thus no contributing intermediate frequency wraps before a multiplier acts. The argument applies independently on both axes. The factor count above gives the first value of $r$. Squaring the full velocity and multiplying by two slopes gives the second. The strict bound also covers both signs of the Nyquist frequency on an even grid.
]

Now hold $M_b=3$ and enlarge the physical grid from 257 to 513 nodes. The two trigonometric interpolants have different sample locations. On their common physical interval let their nonnegative Fourier coefficients be $a_j$ and $b_j$. Both grids are odd, so the missing negative coefficients are conjugates. Subtract the two series term by term, use $abs(exp(i θ))=1$ and apply the triangle inequality. This gives
$ norm(η_257-η_513)_∞ lt.eq.slant
 abs(a_0-b_0)+2 sum_(j=1)^128 abs(a_j-b_j)+2 sum_(j=129)^256 abs(b_j). $
The program doubles the mean contribution as well, which still gives an upper bound. The bound compares these two computed waves and does not require interpolation at either grid's nodes.

#example("tut_variable_bed_hos-3")

The grid bound is about 0.016 mm. The difference between bottom orders three and five on the coarser grid reaches 0.153 mm. These numbers favour another bottom term before another doubling of resolution for this profile. The time step and the surface degree have not been varied in this comparison.

== Distinguish surface damping from bed friction <vbh-viscosity>

The small-viscosity formulation of @DutykhDias2007, equations (14)–(18), contains two local terms at the surface and one history integral at the bed. The calculation below derives the constant rate used by `visco_potential_damping` from a harmonic approximation to that integral. It describes a linear reference mode over a horizontal bed. The shoaling simulation applies this rate at the reference depth while still computing the inviscid scattering by the actual bed.

=== Local surface terms

Write $ν$ for kinematic viscosity and $σ$ for surface tension. For a wavenumber $k$ let $g_k=g+σ k^2/ρ$. The linear capillary pressure contributes $-(σ/ρ)Δ η$ to the restoring term on the left of Bernoulli's equation. All tutorial runs use $σ=0$.

#proposition[
In the linear free-surface approximation through the local viscous terms, both Fourier amplitudes receive the same diagonal rate $-2ν k^2$. Without a bed layer their amplitude decays by $exp(-2ν k^2 t)$.
]
#proof[
Split the velocity into the gradient of the potential and a divergence-free rotational correction $(U,w)$. In the linear viscous equations the correction satisfies the heat equation. At $z=0$ the kinematic and zero tangential stress conditions give
$ η_t=φ_z+w, quad U_z+∇w=-2∇φ_z . $
Take the horizontal divergence of the second equation and use $∇ dot U=-w_z$. This gives $w_(z z)=Δ w+2Δ φ_z$. The heat equation now gives
$ w_t=ν(Δ w+w_(z z))=2ν Δ(φ_z+w)=2ν Δ η_t. $
Choose compatible surface data so that the time-independent integration constant vanishes. Then $w=2ν Δ η$.

The pressure perturbation relative to hydrostatic equilibrium is $-ρ φ_t$ by the potential part of the linear momentum equation. At the displaced surface the total excess pressure is $-ρ(φ_t+g η)$. Equate this to $2ρ ν(φ_(z z)+w_z)-σ Δ η$ from the normal stress. The surface correction is of size $O(ν)$ on a layer of thickness $O(sqrt(ν))$ at fixed positive frequency, so $ν w_z$ is of order $ν^(3/2)$. Dropping this term, using $φ_(z z)=-Δ φ$ and taking $ψ=φ(0)$ to linear order gives
$ η_t=φ_z (0)+2ν Δ η, quad ψ_t=-g η+(σ/ρ)Δ η+2ν Δ ψ. $
For an impermeable flat bed put $μ=k tanh(k h_0)$, so $hat(φ)_z (0)=μ hat(ψ)$. The matrix is $-2ν k^2 I+L$, where
$ L=mat(0,μ;-g_k,0), quad L^2=-ω^2 I, quad ω^2=g_k μ. $
The scalar part commutes with $L$. Summing the even and odd powers yields the propagator $exp(-2ν k^2 t)(I cos(ω t)+L sin(ω t)/ω)$. The quotient has limit $t$ for the mean. Thus both oscillatory components have the stated attenuation.
]

=== The bottom memory

Let $y=z+h_0$ be distance above a flat bed. The leading thin-layer approximation neglects horizontal viscous diffusion relative to vertical diffusion across the layer. Write $U_b$ for its horizontal correction and $φ_b=φ(-h_0)$ for the *total* potential trace there. The no-slip condition requires $U_b (0,t)=-∇φ_b (t)$, and the correction vanishes as $y$ tends to infinity.

#proposition[
For an initially undisturbed bottom layer the induced normal derivative in a Fourier mode is
$ q(t)=-k^2 sqrt(ν/π) integral_0^t frac(φ_b (τ), sqrt(t-τ)) dif τ . $ <vbh-memory>
]
#proof[
Laplace transform in time with parameter $s$ of positive real part and denote a transform by a tilde. The decaying solution of $s tilde(U)_b=ν ∂_y^2 tilde(U)_b$ is $-∇ tilde(φ)_b exp(-y sqrt(s/ν))$, choosing the square root with positive real part. Incompressibility gives $∂_y w_b=-∇ dot U_b$. Integrating to infinity yields $w_b (0)=integral_0^∞ ∇ dot U_b dif y$. The total normal velocity vanishes at the bed. Hence $tilde(q)=-tilde(w)_b (0)=sqrt(ν/s) Δ tilde(φ)_b$. For positive real $s$, the substitution $u=sqrt(s t)$ gives
$ integral_0^∞ exp(-s t)/sqrt(π t) dif t
 =2/sqrt(π s) integral_0^∞ exp(-u^2) dif u=1/sqrt(s). $
Analytic continuation gives the same transform for $op("Re")s>0$. Replacing $Δ$ by $-k^2$ and inverting the product by convolution proves @vbh-memory. The minus sign comes from impermeability of the total flow.
]

=== A harmonic rate at the reference depth

For this paragraph let $T=tanh(k h_0)$ and $S=op("sech")(k h_0)$ denote scalar symbols. The abbreviation $F=sqrt(ν/s)$ denotes the memory multiplier. The calculation follows @Dutykh2008a, equation (22) and section 4.1, with $g_k$ in the restoring term.

#proposition[
For $k>0$ the leading harmonic boundary-layer contribution to the amplitude decay rate is
$ γ_b=frac(k sqrt((ν ω)/2), sinh(2 k h_0)), quad ω=sqrt(g_k k tanh(k h_0)). $ <vbh-gamma>
The modal approximation used for evolution takes $γ=2ν k^2+γ_b$.
]
#proof[
Suppress the transform marks. The extension in @vbh-basis gives $φ_b=S ψ-(T/k)q$ and $φ_z (0)=k T ψ+S q$. The memory relation is $q=-k^2 F φ_b$. Eliminate $φ_b$ first to obtain $(1-k T F)q=-k^2 F S ψ$. Substitution in the upper derivative and the identity $T^2+S^2=1$ give
$ φ_z (0)=(k T-frac(k^2 F S^2, 1-k T F))ψ
             = (k(T-k F))/(1-k T F) ψ. $
For the homogeneous dispersion relation put $D=s+2ν k^2$. The surface equations give $D η=φ_z (0)$ and $D ψ=-g_k η$. Elimination gives
$ D^2+g_k k T-k F (T D^2+g_k k)=0. $ <vbh-dispersion>
The two roots at zero viscosity are $±i ω$. Choose the travelling branch $s_0=-i ω$. Its derivative in the inviscid equation is $2s_0≠0$. In the harmonic limit approach the imaginary axis from positive real part. Then
$ F_0=sqrt(ν/ω) exp(i π/4)=(1+i)sqrt(ν/(2ω)). $
This is the limiting multiplier on a sinusoid after the starting transient. At fixed $k,h_0$, the root displacement is of order $sqrt(ν)$ since the equation is regular in $sqrt(ν)$ near $s_0$. Write $D=s_0+δ$. Replacing $F$ by $F_0$ in the first-order term changes the result only at order $ν$. Keeping the terms of order $sqrt(ν)$ in @vbh-dispersion yields
$ 2s_0 δ=k F_0 (T s_0^2+g_k k)=g_k k^2 S^2 F_0 . $
Use $1/s_0=i/ω$, $g_k k=ω^2/T$ and $S^2/(2 T)=1/sinh(2 k h_0)$. The leading displacement is $δ=(-1+i)γ_b$. The negative real part gives @vbh-gamma. The conjugate branch has the same decay.
]

#block(breakable: false)[
#remark[
The solver retains the local rate exactly and adds the leading real bed contribution. The bottom calculation also gives a frequency correction and higher terms, including contributions of order $ν$. The sum used here is a damping model. A complete expansion through order $ν$ would also require the next bed terms. The solver does not evolve the past history. For large $x=k h_0$ it evaluates $1/sinh(2x)=2 exp(-2x)/(1-exp(-4x))$ using `expm1` in the denominator. The bed term is zero at infinite depth and the mean has zero damping.
]
]

The two rates enter the diagonal of the reference block. In a flat linear mode the factor $exp(-γ t)$ multiplies both fields, so a quadratic energy is multiplied by $exp(-2γ t)$. For the next example the wavenumber is $0.25$ radian per metre and $ν=0.0005$ square metre per second. The deep run isolates the surface factor. Division of the shallow amplitude by the deep one isolates $exp(-γ_b t)$ because the two initial wave amplitudes match. The phase speeds differ, so compare moduli.

#example("tut_variable_bed_hos-4")

After 112 s a single carrier subject only to surface diffusion retains 98.6 percent of its energy. Including the bed layer lowers the prediction to 42.3 percent. The packet retains 40.5 percent. The difference is expected because each scattered Fourier mode experiences its own rate. In the profiles below the two packets arrive together to the resolution of the plot, but the damped crests are smaller.

#drawing("hos_variable_bed_conv", placement:none, width:98%, caption:[The left panel compares the bed trace error divided by one square metre per second with the relative discrepancy in the leading Bragg prediction. The right panel compares the packet energies with the carrier fractions $exp(-4ν k^2 t)$ and $exp(-2γ t)$ at unit depth. The latter includes both losses. The packet has a range of frequencies and encounters the bar.]) <fig-hos_variable_bed_conv>

#animation("hos_variable_bed_motion", placement:none, width:98%, caption:[The solid curve shows the inviscid packet and the dashed curve the damped packet. Their initial elevations coincide. The lower axes show the same fixed bed on a separate scale. By 112 s the damped packet retains 40.5 percent of its initial energy. The online animation follows the motion between these times.]) <fig-hos_variable_bed_motion>


== Look behind an elliptical mound <vbh-mound>

The ripple calculation singled out one direction. On a rectangle the first correction $S op("div")(β ∇ S ψ)$ sends a mode $bold(k)$ to every mode $bold(l)$ for which $hat(β)(bold(l)-bold(k))$ is nonzero and the dot product does not vanish. Indeed the inner gradient gives $i bold(k)$ and the outer divergence contributes $i bold(l)$. Multiplication by the bed convolves the two spectra, so the coefficient connecting the modes is
$ -op("sech")(abs(bold(l)) h_0) (bold(l) dot bold(k))
   hat(β)(bold(l)-bold(k)) op("sech")(abs(bold(k)) h_0). $
A mound couples many such directions. A local plane-wave interpretation also explains the bending. At a fixed frequency the quantity $k tanh(k d)$ stays constant. Its partial derivatives with respect to $d$ and $k$ are positive for $d,k>0$. Implicit differentiation therefore gives $(dif k)/(dif d)<0$. In shallower water the wavenumber increases and the phase speed $ω/k$ falls. This local argument predicts the sign of the lag for slowly varying depth. The computed surface comes from the full scattering calculation.

Use a periodic box of length 48 m and width 36 m. The mound centred at $(16,16)$ has minimum depth 0.55 m. The sine distances in the exponent join smoothly at the periodic edges. The incident wavevector is $2π (6/48,1/36)$, so the centre line through the summit has slope $2/9$. In packed storage this wave occupies index `[7,2]` and the real transform supplies its conjugate. The program uses a linear surface and bottom order two. This isolates refraction without nonlinear surface steepening.

#example("tut_variable_bed_hos-5")

Return to the crests in @fig-hos_variable_bed_blender. Compare the maximum of $abs(η)$ in the strip defined by $abs(y-16-(2/9)(x-16))<4$ m with the maximum at $y<6$ m, both for $22<x<34$ m. The ratio is 1.276 on 65 by 49 nodes and 1.281 on the finer grid used for the figure. This comparison describes a snapshot in two specified windows. A different instant or a shifted observation strip can change the ratio. The damped run has a similar ratio while its energy falls to about 81 percent of the initial value. The mean flux still vanishes because the zero mode has no viscous loss. Thus both volumes remain constant.

When a crest grows, compare a nearby flat-bed run with identical initial data. Vary the bottom order independently of the number of modes. Check energy against its initial value on the same bed before adding viscosity. A single carrier then gives a useful scale for the loss, while the full calculation resolves its distribution among the scattered waves.

