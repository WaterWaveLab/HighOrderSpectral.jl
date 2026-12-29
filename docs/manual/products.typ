// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Products that return to the band <padding>

A projected nonlinear rate asks for selected Fourier coefficients of a full product. Projecting each multiplication separately changes those coefficients. The distinction follows directly from the transform identity in @Loan1992.

#theorem[Let the inputs have signed supports $S_i$, the target be $J$ and the sampling lattice be $Λ=product_r N_r ℤ$. Assume distinct residues within the target and each input. Sampling is exact for arbitrary supported inputs precisely when $(S_1+…+S_p) ∩ (J+ℓ)$ is empty for every nonzero $ℓ in Λ$.]
#proof[
For exponential inputs the product frequency is the sum. The finite geometric series in each axis contributes one if that sum equals the requested frequency modulo the node count, zero otherwise. Linearity gives sufficiency. A single offending tuple of inputs gives a unit spurious coefficient, proving necessity. Complexification of a multilinear identity on real fields proves the same criterion for conjugation-symmetric bands.

For integer intervals of radii $K_i$ and target radius $J$ in one direction the closest translated target starts at $N-J$. Every integer between the extreme sums is attained by filling consecutive intervals. Thus the least length, also representing the individual signed bands, is
$ 1+max(2 max_i K_i,2J,sum_i K_i+J). $
Apply this calculation independently to every rectangular coordinate. For $q$ leaves of a product of $p$ equal bands an intermediate index can reach at most $q K$ and must lie within $(p-q)K$ of the target. The two integer intervals intersect up to radius $min(q K,J+(p-q)K)$. Every index there has both a producing tuple and a returning tuple by the same filling argument.
]

For target radius $K$ the consistent rates have degree at most $M$ and need $(M+1)K+1$ samples. The velocity-only surface rate reaches $M+2$ and its partner reaches $2M+2$, requiring $(M+3)K+1$ and $(2M+3)K+1$. The linear case still needs distinct input signs. These are sharp support requirements for general products. Derivatives may cancel contributions in a particular wave. Sampling once on a padded grid works if a multiplier never acts on a wrapped frequency capable of reaching the target. For a subtree, a wrapped alias into the required returning interval would itself give a prohibited full sum by adjoining the completing leaves. This proves the claim by induction.

#drawing("returning-mode",caption:[A harmonic outside the final band can feed it again. The lower diagram shows which endpoint signs the grid identifies.],placement:none) <fig-returning-mode>

== Energy created by wrapping <power>

Write the exact West rates as $(F,D)$ and the added numerical rates as $(e_η,e_ψ)$. The variational identity gives
$ dot(cal(H))=-〈D,e_η〉+〈F,e_ψ〉, quad
 |dot(cal(H))| lt.eq.slant ‖D‖ ‖e_η‖+‖F‖ ‖e_ψ‖. $
The bound is Cauchy–Schwarz. A small mean alone places no bound on either error.

Take deep water, $K=1$, $g=1$, order two, and amplitudes $(a,b)$ multiplying $cos x$. Exact quadratic products have no first harmonic. The constant part of the potential rate vanishes. On three nodes $cos(2x)=cos x$ and $sin(2x)=-sin x$. In the divergence term the product $η ψ_x$ therefore samples as $a b sin x/2$. The second quadratic flux term contributes $-a b cos x/2$. Together they give $-a b cos x$. The dynamic product is $b^2 cos x/2$. Hence
$ a'=b-a b, quad b'=-a+b^2/2. $
These signs depend on the operator form used before aliasing. For the equivalent trace evaluation $w_2-b_"cross"=-η Δ ψ-G(η G ψ)-η_x ψ_x$, forming the undifferentiated products first gives instead $a b cos x/2$. Indeed the first and third terms combine to $a b cos(2x)$ and the flat operator subtracts half. This second evaluation obeys
$ a'=b+a b/2, quad b'=-a+b^2/2. $ <aliased>
With initial values $(0,b_0)$ the normalized projected energy is $(a^2+b^2)/4$. Its initial derivative is $b_0^3/4$. Writing $(a,b)=r(sin t,cos t)$ in @aliased gives $r'=r^2 cos t/2$, whence $r=b_0/(1-b_0 sin t/2)$. At $b_0=2$ the solution diverges at $π/2$ while exact projection gives a bounded oscillator. The plotted case $b_0=1$ has no pole.

#drawing("alias-energy",caption:[The three-node calculation quadruples the energy at a quarter period for unit initial amplitude. Exact projection keeps it constant.],placement:none) <fig-alias-energy>

== Filtering a state, a rate or a velocity <filtering>

A mask on both rates freezes the omitted components at every explicit stage if the *whole* vector field is masked. They can still drive the retained band. With input $k<γ=N/(M+1)$ and rates $k<0.9γ$, the frozen indices run from $ceil(0.9γ)$ to $ceil(γ)-1$. At $N=256,M=4$ take $η=a cos(47x)$ and $ψ=b_0 cos x$. The difference harmonic in the divergence and the flat product gives $-23a b_0 cos(46x)$ from each in deep water, hence a nonzero quadratic forcing below the mask. A common orthogonal rate mask $P$ still gives $-〈D,P F〉+〈F,P D〉=0$ on this affine space. State filtering instead removes the source harmonic. A taper defined with a denominator $k_"max"-k_d$ requires $k_d<k_"max"$ or an explicit disabled branch, as in interpreting @Ducrozet2026, equation (17).

Under nonlinear adjustment following @Dommermuth2000 the canonical energy is $cal(H)_"lin"+λ(t)(cal(H)_M-cal(H)_"lin")$, where the first term is quadratic. Hamiltonian pairing cancels the state derivative, leaving $λ'(t)(cal(H)_M-cal(H)_"lin")$. Do not interpret that change as time-stepping drift.

Finally remove a velocity part $r$ with $Π r=0$ before multiplication. Subtracting the rates gives $-Π(s r)$ and $-Π[(1+s)(2 W r-r^2)]/2$, with a degree cutoff for West. For $η=a cos x$, $ψ=b_0 cos x$ in deep water, $w_2=a b_0 (1-cos(2x))/2$. Cutting its second harmonic gives $r=-a b_0 cos(2x)/2$. The leading potential correction $-Π(w_1 r)$ has first harmonic $a b_0^2/4$, cubic. The mean of $-s r$ is $-a^3 b_0/8$, quartic. An exact final projection cannot undo this earlier cut.
