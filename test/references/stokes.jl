# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""Symmetric Stokes wave with k=g=1, zero Eulerian current and zero physical mean elevation."""
struct StokesWave{T}
    depth::T
    steepness::T
    strip::T
    mean_y::T
    speed::T
    bernoulli::T
    cosine::Vector{T}  # cosine coefficients of the elevation in the conformal variable, modes 1:N/2
    iterations::Int
    residual::T        # maximum Bernoulli residual at the surface nodes
    tail::T            # sum of the absolute surface coefficients in the highest quarter of modes
end

function strip_parameters(c, depth, σ)
    T = eltype(c)
    modes = 1:length(c)-1
    if isinf(depth)
        mean_y = -sum(m*c[m+1]^2*(m == last(modes) ? 1 : T(1)/2) for m in modes)
        return one(T), mean_y, T.(0:last(modes))
    end
    # Clamond2018b, (5.7)-(5.9). Computing mean_y from its moment avoids
    # subtracting nearly equal speeds, also for very small amplitudes.
    mean_y = zero(T)
    for _ in 1:32
        d = σ*depth
        C = [m/tanh(m*d) for m in modes]
        squares = [c[m+1]^2*(m == last(modes) ? 1 : T(1)/2) for m in modes]
        moment = sum(C .* squares)
        derivative = one(T)-sum((C .^ 2 .- modes .^ 2) .* squares)
        correction = ((σ-1)+moment/depth)/derivative
        σ -= correction
        σ > 0 && isfinite(σ) || error("invalid conformal strip in the depth iteration")
        mean_y = -moment
        if abs(correction) <= 4eps(one(T))*σ
            return σ, mean_y, vcat(inv(σ*depth), [m/tanh(m*σ*depth) for m in modes])
        end
    end
    error("conformal depth did not converge")
end

"""Compute a Stokes wave of steepness kH/2 and depth kh by a height-normalized Babenko iteration.

The tolerance controls the relative change of height. The final Fourier tail and
Bernoulli residual must also resolve the wave. Double the grid for an independent
discretization check near the limiting wave.
"""
function stokes_wave(depth::Real, steepness::Real; nodes=128, tol=nothing, maxiter=4000, initial=nothing)
    depth, ε = promote(float(depth),float(steepness))
    T = typeof(ε)
    depth > 0 && isfinite(ε) && ε >= 0 || throw(ArgumentError("positive depth and nonnegative steepness required"))
    tolerance = isnothing(tol) ? 16eps(one(T)) : T(tol)
    tolerance > 0 && maxiter > 0 || throw(ArgumentError("positive tolerance and iteration budget required"))
    grid = FourierGrid(T,nodes)
    if iszero(ε)
        return StokesWave(depth,ε,depth,zero(T),sqrt(tanh(depth)),tanh(depth),
                          zeros(T,nodes÷2),0,zero(T),zero(T))
    end
    height = 2ε
    σ = one(T)
    trough = nodes÷2+1
    U = if isnothing(initial)
        [ε*(1+cospi(2T(i)/nodes)) for i in 0:nodes-1]
    else
        initial.depth == depth && initial.steepness > 0 ||
            throw(ArgumentError("continuation needs a nonflat wave of the same physical depth"))
        coeff = zeros(T,nodes÷2+1)
        kept = min(length(initial.cosine),nodes÷2)
        coeff[2:kept+1] .= initial.cosine[1:kept]
        y = cosine_grid(grid,coeff)
        y .-= y[trough]
        y .* (height/y[1])
    end
    for it in 1:maxiter
        c = cosine_coefficients(grid,U)
        σ, mean_y, C = strip_parameters(c,depth,σ)
        δ = mean_y-c[1]
        CU = cosine_grid(grid,C .* c)
        c2 = cosine_coefficients(grid,U.^2)
        C2 = cosine_grid(grid,C .* c2)
        jump = CU[1]-CU[trough]
        # Clamond2018b, (5.10)-(5.12), crest minus trough. The scalar
        # Petviashvili factor cancels exactly in the height normalization (5.5).
        B = 2δ + height*((1+δ/depth)/σ+CU[1])/jump + (C2[1]-C2[trough])/(2jump)
        prod = cosine_coefficients(grid,U .* CU)
        next_c = zeros(T,length(c))
        for j in 2:length(c)
            next_c[j] = (c2[j]/2 + prod[j]/C[j])/((B-2δ)-(1+δ/depth)/(σ*C[j]))
        end
        V = cosine_grid(grid,next_c)
        V .-= V[trough]
        V .*= height/V[1]
        all(isfinite,V) || error("non-finite Babenko iterate")
        change = maximum(abs,V .- U)/height
        if change <= tolerance
            c[1] = 0
            Xα = 1 .+ cosine_grid(grid,C .* c)
            Yα = cosine_grid(grid,c; derivative=true)
            J = Xα.^2 .+ Yα.^2
            minimum(Xα)>0 && B>0 || error("the solution is outside the graph branch")
            speed = sqrt(B/(sum(Xα ./ J)/nodes)) # Clamond2018b, (5.13)
            residual = maximum(abs,speed^2 ./ J .+ 2 .* (U .+ δ) .- B)
            tail = sum(abs,c[max(2,3nodes÷8+1):end])
            tail <= 8height*tolerance*sqrt(T(nodes)) || error("unresolved Stokes Fourier tail; double the grid")
            if residual > 32*(1+abs(B))*max(tolerance,nodes*eps(one(T)))
                change > 4eps(one(T)) || error("unresolved Stokes Bernoulli condition; double the grid")
                U = V
                continue
            end
            return StokesWave(depth,ε,σ*depth,mean_y,speed,B,c[2:end],it,residual,tail)
        end
        U = V
    end
    error("Stokes iteration failed to converge in $maxiter iterations")
end

# Clamond2018b, (3.4), (3.12)-(3.18), restricted to the free surface.
function conformal_surface(wave::StokesWave{T}, α::Real) where T
    α = T(α)
    xshift = zshift = dx = dz = zero(T)
    for (m,a) in enumerate(wave.cosine)
        s,c = sincos(m*α)
        b = a/tanh(m*wave.strip)
        xshift += b*s
        zshift += a*c
        dx += m*b*c
        dz -= m*a*s
    end
    derivative = complex(dx,dz)
    velocity = wave.speed*derivative/(1+derivative)
    return (; alpha=α, x=α+xshift, z=wave.mean_y+zshift, xa=1+dx, za=dz,
            u=real(velocity), w=-imag(velocity), phi=wave.speed*xshift)
end

# Invert the horizontal coordinate on the free surface by safeguarded Newton iteration.
function surface_point(wave::StokesWave{T}, x) where T
    period = 2T(pi)
    x = mod(T(x),period)
    lo, hi = zero(T), period
    α = x
    for _ in 1:precision(T)+12
        p = conformal_surface(wave,α)
        dx = p.x-x
        abs(dx) <= 4eps(one(T))*max(one(T),abs(x)) && return p
        if dx > 0
            hi = α
        else
            lo = α
        end
        trial = α-dx/p.xa
        α = lo < trial < hi ? trial : (lo+hi)/2
    end
    error("horizontal conformal inversion did not converge")
end

"""Elevation, slope, trace, surface velocities and unnormalised normal flux at physical x."""
function stokes_surface(wave::StokesWave{T}, x::Real) where T
    p = surface_point(wave,x)
    slope = p.za/p.xa
    return (; eta=p.z, slope, psi=p.phi, u=p.u, w=p.w, flux=p.w-p.u*slope)
end

"""Excess mass, gravitational and kinetic energies and impulse per unit horizontal length."""
function stokes_invariants(wave::StokesWave{T}) where T
    # Clamond2018b, (3.30), (B.5), (C.4). In the zero-circulation frame
    # I = -c_E mean_α(y), K = c_E I/2, including the deep-water limit.
    impulse = -wave.speed*wave.mean_y
    kinetic = wave.speed*impulse/2
    # The cubic product y²x_α needs more than three times the highest mode.
    grid = FourierGrid(T,4length(wave.cosine))
    c = vcat(wave.mean_y,wave.cosine,zeros(T,length(wave.cosine)))
    X = copy(c)
    X[1] = 1
    for m in eachindex(wave.cosine)
        X[m+1] *= m/tanh(m*wave.strip)
    end
    y = cosine_grid(grid,c)
    potential = sum(y.^2 .* cosine_grid(grid,X))/(2length(y))
    return (; mass=zero(T), kinetic, potential, energy=kinetic+potential, momentum=impulse)
end

"""Fifth-order phase speed (k=g=1), Fenton1985, (13) and Table 1, pp. 221-222."""
function fenton_speed(depth, ε)
    depth, ε = promote(float(depth),float(ε))
    S = 2exp(-2depth)/(1+exp(-4depth))
    gap = expm1(-2depth)^2/(1+exp(-4depth))
    c0 = sqrt(tanh(depth))
    c2 = (2+7S^2)/(4*gap^2)
    c4 = (4+32S-116S^2-400S^3-71S^4+146S^5)/(32*gap^5)
    return c0*(1+ε^2*c2+ε^4*c4)
end

"""Fifth-order surface in physical x, Fenton1985, (14) and Table 1, pp. 221-222."""
function fenton_surface(depth, ε, x)
    depth, ε, x = promote(float(depth),float(ε),float(x))
    S = 2exp(-2depth)/(1+exp(-4depth))
    gap = expm1(-2depth)^2/(1+exp(-4depth))
    t = tanh(depth)
    b22 = (1+2S)/(2t*gap)
    b31 = -3evalpoly(S,(1,3,3,2))/(8*gap^3)
    b42 = evalpoly(S,(6,-26,-182,-204,-25,26))/(6t*(3+2S)*gap^4)
    b44 = evalpoly(S,(24,92,122,66,67,34))/(24t*(3+2S)*gap^4)
    common = (3+2S)*(4+S)*gap^6
    b53 = 9evalpoly(S,(132,17,-2216,-5897,-6292,-2687,194,467,82))/(128common)
    b55 = 5evalpoly(S,(300,1579,3176,2949,1188,675,1326,827,130))/(384common)
    c = ntuple(j->cos(j*x),5)
    return ε*c[1]+ε^2*b22*c[2]+ε^3*b31*(c[1]-c[3])+ε^4*(b42*c[2]+b44*c[4])+
           ε^5*(b53*(c[3]-c[1])+b55*(c[5]-c[1]))
end

"""Deep-water fifth-order elevation and surface velocity, Fenton1985, (17)-(19), pp. 223-224."""
function fenton_deep(ε,x)
    ε, x = promote(float(ε),float(x))
    c = ntuple(j -> cos(j*x),5)
    η = ε*c[1]+ε^2*c[2]/2+3ε^3*(c[3]-c[1])/8+ε^4*(c[2]+c[4])/3+
        ε^5*(-422c[1]+297c[3]+125c[5])/384
    b = (ε-ε^3/2-37ε^5/24, ε^4/2, ε^5/12)
    u = sum(j*b[j]*exp(j*η)*c[j] for j in 1:3)
    w = sum(j*b[j]*exp(j*η)*sin(j*x) for j in 1:3)
    return (; eta=η,u,w)
end
