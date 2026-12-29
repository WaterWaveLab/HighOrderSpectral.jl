// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= A time step that amplifies a wave <step-resonance>

An exact linear propagator can bring two frequencies into coincidence once per step. The nonlinear stages then transfer amplitude coherently. The following example predicts the location, width and slope of a numerical instability before any time series is computed.

== An exact two-harmonic train

Take a strict deep-water band $|k| lt.eq.slant 2$, $g=1$, period $2π$ and West order two. Fix the volume and quotient out constant potential. For positive indices denote the complex coefficients by $a_k,b_k$. In @cubic the quadratic kernels with potential index $l$ in the flux and two potential indices $j,l$ in the dynamic rate are $k l - abs(k) abs(l)$ and $(abs(j) abs(l) + j l)/2$. Only opposite signs in the first and equal signs in the second survive. The four positive equations are
$ dot(a)_1 = b_1 - 2 a_2 overline(b_1), quad dot(b)_1 = -a_1, quad
 dot(a)_2 = 2 b_2, quad dot(b)_2 = -a_2 + b_1^2. $ <pair-ode>
Seek coefficients proportional to $exp(-i k c t)$. For $B>0$ choose
$ (a_1,a_2,b_1,b_2)(0)=1/2(ε,B,-i ε/c,-i c B), $
$ c=sqrt(1+B), quad ε=sqrt(2B(1+B)(1+2B)). $
The second and third equations hold directly. The first reduces to $c^2=1+B$ and the fourth to $ε^2=2B c^2(2c^2-1)$, proving the branch.

Shift each coefficient by $exp(i k c t)$. Add $i k c$ to each diagonal of the derivative of @pair-ode. For eigenvalue $x$ set $r=x-i c$, $s=x-2i c$. Eliminate the elevation variations by $δ a_1=-r δ b_1$ and $s δ a_2=2δ b_2$. The last equation gives $(s^2+2)δ a_2=-2i ε δ b_1/c$. Substitution in the first yields a diagonal factor $(r^2+1)(s^2+2)-2ε^2/c^2$ and off-diagonal $-B(s^2+2)$ on the conjugate variable. The conjugate row replaces $i$ by $-i$ while keeping $x$. Multiply the diagonals and subtract the off-diagonal product. Substitution of the branch relations gives $x^2$ times
$ x^6+(10c^2+6)x^4+(16c^4+32c^2+4)x^2
 +240c^6-360c^4+152c^2-16. $
No roots were lost since the cleared expression is a monic polynomial identity. At zero amplitude the three roots in $x^2$ are $-4,-(2+sqrt(2))^2,-(2-sqrt(2))^2$. Each is simple and stays real negative for small real amplitude. The double zero includes the translation and its speed derivative. There is no continuous exponential growth here.

== The one-step collision

Write $Ω=2+sqrt(2)$ and $h_"res"=2π/Ω$. The fraction of the linear period is #number("resonant-fraction"). Take one laboratory step followed by a shift $exp(i k c h)$, and differentiate this whole map at the branch. A free eigenvector $(1,σ i/sqrt(k))$ has nodal multiplier $exp(i h(k+σ sqrt(k)))$. The unit collision involves $(1,-1),(2,+1)$ and their conjugates. In any fixed larger strict band equality with one would require $k+σ sqrt(k)=m Ω$. Squaring $σ sqrt(k)=2m-k+m sqrt(2)$ forces $m=0$ or $k=2m$ by irrationality. The first gives the carrier, the second gives $2m=2m^2$ and hence the second harmonic.

#theorem[For the two-harmonic branch and the three advancing formulas below, the largest multiplier modulus at $h_"res"$ is $1+γ ε+o(ε)$ with strictly positive $γ$. At $h=h_"res"+ε a$ the leading excess from the collision divided by $ε$ is $op("Re") sqrt(γ^2-(Ω a/2)^2)$.] <collision>
#proof[
For stage operators $A_(i j)(h L)$ the variational recurrence reads
$ Z_i=E(c_i h)Z_0+h sum_(j<i) A_(i j)(h L) N'(U_j) Z_j. $
The last row uses weights $b_j (h L)$ and the frame shift. To first order in $ε$, replace $Z_j$ in the sum by its free motion because $N'$ is already $O(ε)$. The branch in the stages equals its free carrier to this accuracy. The two nonzero couplings in @pair-ode are $-i ε exp(i c_j h) δ a_2$ in the first row and $-i ε exp(-i c_j h) δ b_1$ in the fourth. Project with the left row $(1,-σ i sqrt(k))/2$. With $h=h_"res"$ the off-diagonal entries of the first variation are
$ A=-i h/2 exp(i h) sum_j b_j (-i h) exp(i(1+sqrt(2))c_j h), $
$ B_"res"=i h/sqrt(2) exp(2i h) sum_j b_j (i sqrt(2)h) exp(-2i c_j h). $
The conjugate block is separate at this order. All other free eigenspaces have no within-space coupling at order one on this band. In particular the two nonunit phases are conjugate pairs of repeated frequencies, but the corresponding signed modes differ by three. The carrier couples only neighbouring indices. Eliminating the complementary block by its bounded resolvent near one adds $O(ε^2)$ to the resonant block. Detuning adds the diagonal entries $0,i Ω a$. The roots of $x(x-i Ω a)-A B_"res"=0$ have maximum real part as claimed with $γ=sqrt(A B_"res")$.

For Lawson put $b_j (z)=β_j exp((1-c_j)z)$. Then $γ=h 2^(-3/4)|sum_j β_j exp(2π i c_j)|$. The classical fourth-order nodes are $(0,1/2,1/2,1)$ with weights $(1,2,2,1)/6$. For @Cash1990 take $(0,1/5,3/10,3/5,1,7/8)$ and $(37/378,0,250/621,125/594,0,512/1771)$. For @Cox2002 use the classical nodes and weights
$ (φ_1-3φ_2+4φ_3, 2φ_2-4φ_3, 2φ_2-4φ_3,-φ_2+4φ_3). $
The last weights integrate the three quadratic Lagrange polynomials at zero, one half and one against $exp((1-θ)z)$, sharing the middle equally. Reflection $θ↦1-θ$ gives $b_(5-j)(z)=exp(z)b_j (-z)$. Pairing reflected nodes in the sums and using $exp(i Ω h)=1$ shows each sum with its outside phase is real. The following intervals also establish positivity of their product.

#table(columns:(2fr,1fr,1fr),table.header([Advancing formula],[Lower slope],[Upper slope]),
[Lawson RK4],[0.36474],[0.36476],
[Lawson Cash–Karp 5],[0.06049],[0.06051],
[Cox–Matthews ETDRK4],[0.21267],[0.21270])

For a reproducible enclosure bound $sqrt(2)$ by consecutive multiples of $10^(-14)$ starting at $1.41421356237309$ by squaring. Use $π=16 arctan(1/5)-4 arctan(1/239)$ with the first sixteen alternating terms and the next term as error. Expand the complex exponentials and the $φ_j$ series through power 48. All arguments have magnitude below seven, so each omitted tail is at most $7^49/(49! (1-7/50))$. Rational interval addition and multiplication give the products respectively in $(0.133041,0.133044)$, $(0.0036600,0.0036602)$ and $(0.045233,0.045234)$. Squaring the table endpoints encloses these intervals. This proves the strict inequalities without relying on a numerically differentiated step.
]

#drawing("step-resonance",caption:[The leading Floquet multiplier modulus $ρ$ near the step fraction 0.292893 of a linear period at West order $M=2$. Crosses give the predicted excess radii at amplitude one thousandth.],placement:none) <fig-step-resonance>

The half-width in step length is $2γ ε/Ω$. At fixed larger cutoff and any consistent order at least two the same first-order block survives. Higher powers have derivative $O(ε^2)$. For the continuous small travelling branch, impose even elevation, odd potential and prescribe the first cosine. The stationary linear block at harmonic $k$ has determinant proportional to $k^2-k$, nonzero above one. At one the potential equation fixes the sine amplitude and division of the remaining equation by carrier amplitude gives the speed equation with derivative $2$ at unit speed. The finite-dimensional implicit function theorem gives a smooth branch, with no linear speed correction since the quadratic carrier product has no first harmonic. The continuous fast frequency $Ω$ is isolated in the signed spectrum by the irrationality argument with $m=1$. Hamiltonian symmetry pairs $x$ with $-overline(x)$, so a simple imaginary eigenvalue cannot leave the axis alone. The neutral pair comes from translation and differentiation along the branch. This conclusion concerns those modes. Other collisions on larger bands require their own analysis. Since the advective speed scale tends to zero with $ε$ at fixed band, a bound on a positive advective number alone cannot exclude this instability.

== A second test on the imaginary axis

For a commuting residual $i x/h$, remove the linear rotation. The explicit midpoint squared amplification is $1+x^4/4$. Classical RK4 gives $1+x^6(x^2-8)/576$, stable up to $2 sqrt(2)$. For Cash–Karp the advancing polynomial through fifth degree is the exponential series and the sixth coefficient is the product of the last weight and the five subdiagonal coefficients, $1/800$. Direct multiplication gives
$ |R(i x)|^2-1=x^6(9x^6-200x^4+1200x^2+1600)/5760000. $
The quadratic $9y^2-200y+1200$ has negative discriminant and positive leading coefficient. Hence every nonzero imaginary residual is amplified. Test the finite-horizon factor $|R|^n$ or $max_(j lt.eq.slant n) ‖A^j‖$ against the allowed gain. A matrix is power bounded precisely when all eigenvalues have modulus at most one and the unit ones are semisimple. The powers of a Jordan block contain binomial coefficients multiplying powers of its eigenvalue, proving both directions.

== Two comparisons for conservative calculations

The implicit canonical midpoint step $v=u+h J ∇ cal(H)((u+v)/2)$ uses the canonical skew matrix $J$. It is locally unique by contraction on a closed invariant ball if $(1/2) abs(h) sup norm(F') < 1$. Expanding the midpoint gives $v=u+h F+h^2 F'F/2+O(h^3)$. For two variations, the change of their symplectic pairing equals the sum of the pairings of each increment with the other midpoint variation. Substituting $h J cal(H)''$ for each increment cancels the two terms by Hessian symmetry. This proves symplecticity. The two-stage Gauss formula has nodes $1/2±sqrt(3)/6$, weights one half and rows $(1/4,1/4-sqrt(3)/6)$ and $(1/4+sqrt(3)/6,1/4)$. Substitution gives the order-four conditions in @step and $b_i a_(i j)+b_j a_(j i)=b_i b_j$, which cancels the double sum of paired stage increments. See @Hairer2002. On @pair-ode the pure nonlinear subflow is even simpler. The variables $a_2,b_1$ stay constant and $a_1,b_2$ move by the two constant quadratic terms times $h$. These are comparisons, separate from the explicit tutorial methods.

For a prescribed absorbing factor $0<C_"ref" lt.eq.slant 1$ per reference interval put $ν=-log(C_"ref")/Δ t_"ref"$. On a fixed orthogonal band $A=Π ν Π$ is positive by integration of $ν |u|^2$. Thus $exp(-t A)$ is contractive and depends only on total time. Projection of the pointwise exponential differs at degree two by $Π ν(I-Π)ν Π/2$. For a smooth damped finite system, stage-consistent order $p$ gives local defects $O(h^(p+1))$ and the stability sum of @subtraction. A symmetric half damping step around a full conservative step instead matches the exponential series through degree two by multiplication, leaving cubic commutators in general. This distinction applies when comparing calculations with damping against the unforced model.
