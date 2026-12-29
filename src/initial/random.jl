# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Fixed-increment SplitMix64, Sebastiano Vigna (2015). All operations wrap
# modulo 2⁶⁴. The high 53 bits give an exactly representable uniform turn.
function splitmix_phase(state::UInt64)
    next = state + 0x9e3779b97f4a7c15
    bits = (next ⊻ (next >> 30)) * 0xbf58476d1ce4e5b9
    bits = (bits ⊻ (bits >> 27)) * 0x94d049bb133111eb
    bits = bits ⊻ (bits >> 31)
    next, Float64(bits >> 11)*0x1.0p-53
end

"""
    random_sea(problem; peak_period, significant_height, seed, gamma=3.3,
               sigma_low=0.07, sigma_high=0.09, band=(0.6,1.8), spreading=nothing)

Return `(state, seed, generator)` for a linear JONSWAP sea. Frequencies are
angular frequencies and `band` gives inclusive multiples of the peak. The
realized elevation variance is `(significant_height/4)²`. Waves travel toward
positive x. On a rectangle set `spreading=s` for a density proportional to
`cos(θ)^s` on the forward half-plane, or omit it for a long-crested sea.
The frequency-to-wavenumber Jacobian is the group velocity in one dimension
and the group velocity divided by the wavenumber magnitude for spreading.

The seed is an unsigned 64-bit integer. SplitMix64 draws one phase per
occupied mode in increasing signed (longitudinal, transverse) mode order.
The high 53 bits divided by 2⁵³ give the phase in turns. The integer stream
is independent of Julia's random-number library. Real-field conjugates are
implicit in the packed spectrum. Mean and Nyquist planes are left empty.

For spectral synthesis see [Tanaka (2001)](@cite:Tanaka2001).

```jldoctest
julia> using HighOrderSpectral

julia> p = HOSProblem(PeriodicDomain(9,2pi); gravity=1);

julia> r = random_sea(p; peak_period=2pi, significant_height=0.04, seed=3);

julia> diagnostics(p,r.state).eta_rms ≈ 0.01
true
```
"""
function random_sea(p::HOSProblem{T,D}; peak_period, significant_height, seed::Integer,
                    gamma=33//10, sigma_low=7//100, sigma_high=9//100,
                    band=(3//5,9//5), spreading=nothing) where {T,D}
    P, Hs, enhancement, low, high = T.((peak_period,significant_height,gamma,sigma_low,sigma_high))
    all(x -> isfinite(x) && x > 0, (P,enhancement,low,high)) ||
        throw(ArgumentError("peak_period, gamma, sigma_low, and sigma_high must be finite and positive (got peak_period=$peak_period, gamma=$gamma, sigma_low=$sigma_low, sigma_high=$sigma_high)"))
    isfinite(Hs) && Hs >= 0 || throw(ArgumentError("significant_height must be finite and nonnegative (got significant_height=$significant_height)"))
    length(band) == 2 || throw(ArgumentError("band must be a 2-tuple (lower, upper) of frequency ratios relative to peak frequency (got band=$band)"))
    lower, upper = T.(band)
    0 < lower <= upper && isfinite(upper) || throw(ArgumentError("invalid frequency band=$band (need 0 < lower <= upper < Inf)"))
    if !isnothing(spreading)
        D == 2 && isfinite(T(spreading)) && spreading >= 0 ||
            throw(ArgumentError("directional spreading requires a 2D domain and a finite nonnegative exponent (got D=$D, spreading=$spreading)"))
    end
    0 <= seed <= typemax(UInt64) || throw(ArgumentError("seed must fit an unsigned 64-bit integer 0:$(typemax(UInt64)) (got seed=$seed)"))
    rng = UInt64(seed)
    peak = 2T(pi)/P
    state = WaveState(p)
    modes = Tuple{CartesianIndex{D},T,T,T}[]
    ny = isnothing(spreading) ? 0 : (p.domain.sizes[2]-1)÷2
    for mx in 1:(p.domain.sizes[1]-1)÷2, my in -ny:ny
        iy = D == 1 ? 1 : 1+mod(my,p.domain.sizes[2])
        I = D == 1 ? CartesianIndex(mx+1) : CartesianIndex(mx+1,iy)
        kx = p.domain.wavenumbers[1][mx+1]
        k = D == 1 ? kx : hypot(kx,p.domain.wavenumbers[2][iy])
        kh = k*p.depth
        t = tanh(kh)
        omega = sqrt(p.gravity*k*t)
        r = omega/peak
        lower <= r <= upper || continue
        sigma = r <= 1 ? low : high
        shape = -T(5)/(4r^4) + log(enhancement)*exp(-((r-1)/sigma)^2/2) - 5log(r)
        group = p.gravity/(2omega)*(isinf(kh) ? one(T) : t+kh*(1-t^2))
        jacobian = isnothing(spreading) ? log(group) : log(group)-log(k)+T(spreading)*log(kx/k)
        rng, turns = splitmix_phase(rng)
        push!(modes,(I,omega,shape+jacobian,T(turns)))
    end
    largest = isempty(modes) ? zero(T) : maximum(m -> m[3],modes)
    isfinite(largest) || throw(ArgumentError("spectral log weights out of range, rescale the sea"))
    for (I,omega,weight,turns) in modes
        state.eta[I] = exp((weight-largest)/2)*cispi(2turns)
        state.psi[I] = -im*(p.gravity/omega)*state.eta[I]
    end
    rms = elevation_rms(p,state)
    isfinite(rms) && rms > 0 || throw(ArgumentError(
        "no Fourier modes of domain N=$(p.domain.sizes), L=$(p.domain.lengths) fall inside frequency band $band around peak_period=$peak_period. " *
        "Enlarge the box length Lx (so fundamental period exceeds peak_period) or increase Nx to cover the peak frequency."
    ))
    scale = Hs/(4rms)
    state.eta .*= scale
    state.psi .*= scale
    finite_wave(state) || throw(ArgumentError("nonfinite normalized spectrum"))
    (; state, seed=UInt64(seed), generator=:SplitMix64)
end
