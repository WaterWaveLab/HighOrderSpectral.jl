// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= A sea with a prescribed variance <spectrum>

The JONSWAP measurements of @Hasselmann1973 motivate a peaked frequency density. Use angular frequency, with peak $ω_p=2π/P$ and ratio $r=ω/ω_p$. Only relative weights matter because the final height is prescribed. With $σ=0.07$ below and at the peak and $0.09$ above, use
$ S(ω) ∝ r^(-5) exp(-5/(4 r^4)) γ^((exp(-(r-1)^2/(2 σ^2)))). $
The default $γ=3.3$ and inclusive band $0.6 lt.eq.slant r lt.eq.slant 1.8$ define a finite sample of this law. Choose a box with occupied forward modes in that interval.

== The change of variable matters

Differentiating the dispersion relation gives
$ c_g=(dif ω)/(dif k)=g/(2ω)(tanh(k d)+k d(1-tanh^2 (k d))). $
Its deep value is $g/(2ω)$. On a line the mass in a wavenumber bin is proportional to $S c_g Δ k$. In two dimensions $dif k_x dif k_y=k dif k dif θ$. A forward angular density proportional to $cos^s θ$ thus gives mass proportional to $S c_g (k_x/k)^s Δ k_x Δ k_y/k$ for $k_x>0$. Omitting spreading uses the line law with $k_y=0$. Zero exponent instead populates all admitted forward directions. The distinction follows the variance convention of @Holthuijsen2007.

Subtract the largest log weight before exponentiating half of each difference. Give each resulting amplitude an independent phase from the specified stream and put $hat(ψ)=-i(g/ω)hat(η)$. Substitution into $-i ω hat(ψ)=-g hat(η)$ fixes the sign and dimensions in interpreting @Bonnefoy2010, p. 134, and @Ducrozet2016a, p. 248 after equation (15). Leave the mean and endpoint planes empty. Parseval gives variance $2 sum |hat(η)|^2$ over the occupied forward modes. Rescale both spectra by $H_s$ divided by four times the measured standard deviation. This also handles $H_s=0$ after validating occupancy.

#drawing("directional-sea",caption:[The two surfaces ($L_x=16π$, $L_y=8π$, $d=4$, $g=1$, $H_s=0.1$ in consistent length units) have the same significant height and colour scale. The bottom panel gives each occupied forward mode’s share of directional variance in inverse length units.],placement:none) <fig-directional-sea>

== Repeating the same realization

The fixed-increment SplitMix64 stream follows @Steele2014 and @Vigna2015. Use unsigned 64-bit arithmetic with wraparound. Visit positive longitudinal indices in increasing order and then signed transverse indices in increasing order within each. Advance once per occupied mode. The code below produces the next state and a phase in turns.

```julia
function phase_turn(state::UInt64)
    state += 0x9e3779b97f4a7c15
    b = (state ⊻ (state >> 30))*0xbf58476d1ce4e5b9
    b = (b ⊻ (b >> 27))*0x94d049bb133111eb
    b = b ⊻ (b >> 31)
    state, Float64(b >> 11)*0x1.0p-53
end
```

Record the grid, band, depth, gravity, seed and generator. Changing the occupied set changes the order of draws. A grid study that needs identical low modes should transfer those coefficients explicitly.

== Letting bound waves form <ramp>

A linear superposition does not supply the bound harmonics of a nonlinear train. Following @Dommermuth2000 multiply just the nonlinear forcing by $λ(t)=1-exp(-(t/T_a)^n)$, with $t$ measured from the start of adjustment. The leading term is $t^n/T_a^n$. Thus derivatives of $λ F$ at zero vanish strictly below order $n$ and the derivative of order $n$ is $n! F(0)/T_a^n$. This qualification matters just below equation (6) on p. 309. Evaluate the ramp at stage times. The energy balance in @filtering distinguishes adjustment from dissipation.

For an isolated carrier test let $z_m$ be a coefficient multiplied by $(overline(hat(η)_1)/abs(hat(η)_1))^m$. Average over 193 times between periods 18 and 24. Split $overline(abs(z_m)^2)=abs(overline(z_m))^2+overline(abs(z_m-overline(z_m))^2)$ by expanding the square. Sum over modes two through five with weights one for elevation and $m$ for potential. The coherent part is a bound-wave diagnostic, the variance a measure of residual oscillation. Neither is a unique decomposition of an arbitrary sea.

#numbers-table("adjustment-scores")
#drawing("adjustment",caption:[The scores use harmonics two through five at West order $M=6$ over periods eighteen to twenty-four. The oscillatory component falls while coherent harmonics persist.],placement:none) <fig-adjustment>
