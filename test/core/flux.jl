# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Compute Craig–Sulem coefficients using convolution of signed Fourier modes.
# The adjoint order of the factors is that of Xu2009, Eqs. (12) and (13).
# No intermediate is folded back to the grid or discarded.
function convolve(a::Dict{K,V}, b::Dict{K,V}) where {K,V}
    result = Dict{K,V}()
    for (k, ak) in a, (l, bl) in b
        mode = k .+ l
        result[mode] = get(result,mode,zero(V)) + ak*bl
    end
    result
end

function craig_sulem(eta::Dict{K,V}, psi, depth, order) where {K,V}
    function symbol(k,j)
        j == 0 && return 1.0
        κ = sqrt(sum(abs2,k))
        (iseven(j) || isinf(depth)) ? κ^j : κ^j*tanh(depth*κ)
    end
    G = [Dict(k => symbol(k,1)*v for (k,v) in psi)]
    q = [Dict(zero.(first(keys(eta))) => one(V))]
    for n in 1:order-1
        push!(q, Dict(k => v/n for (k,v) in convolve(last(q),eta)))
        g = Dict{K,V}()
        for (l, a) in q[n+1], (b, value) in psi
            k = l .+ b
            g[k] = get(g,k,zero(V)) + symbol(k,n-1)*sum(k .* b)*a*value
        end
        for j in 1:n, (k,value) in convolve(q[j+1],G[n-j+1])
            g[k] = get(g,k,zero(V)) - symbol(k,j)*value
        end
        push!(G, g)
    end
    G
end

function real_series(terms)
    modes = Dict(terms...)
    merge!(modes, Dict((.-k) => conj(v) for (k,v) in modes))
end

# Sum every signed representative of a retained real interpolation class.
function packed_reference(d, coefficients)
    result = zeros(ComplexF64,d.spectral_size)
    for (mode,v) in coefficients
        all(a -> abs(mode[a]) <= d.sizes[a]÷2, eachindex(mode)) || continue
        i = ntuple(a -> 1+mod(mode[a],d.sizes[a]), length(mode))
        i[1] <= d.spectral_size[1] && (result[i...] += v)
    end
    result
end

@testset "Each homogeneous normal flux equals Craig–Sulem convolution" begin
    worst = 0.0
    for ns in ((10,), (8,6)), h in (0.65, Inf)
        d = PeriodicDomain(ns, ntuple(_ -> 2pi,length(ns)))
        if length(ns) == 1
            eta = real_series(((1,)=>0.11+0.04im, (3,)=>0.02-0.03im, (5,)=>0.013+0im))
            psi = real_series(((2,)=>0.14-0.12im, (5,)=>0.03+0im))
        else
            eta = real_series(((1,-1)=>0.11+0.04im, (0,3)=>0.03+0im))
            psi = real_series(((1,2)=>0.14-0.12im, (4,0)=>0.03+0im))
        end
        exact = craig_sulem(eta,psi,h,6)
        u = WaveState(packed_reference(d,eta), packed_reference(d,psi))
        previous = zero(u.psi)
        for m in 1:6
            p = HOSProblem(d; order=m, depth=h)
            total = dirichlet_neumann!(similar(u.psi),p,u)
            expected = packed_reference(d,exact[m])
            # Six coefficient differences include several FFTs, products and
            # cancellation of the order-one flat flux on these O(1) inputs.
            discrepancy = maximum(abs, (total-previous)-expected)
            worst = max(worst,discrepancy)
            @test discrepancy < 200eps()
            @test iszero(total[1])
            rate = rhs!(WaveState(p),p,u)
            @test maximum(abs, rate.eta-total) < 200eps()
            previous = total
        end
    end
    @info "Maximum Craig–Sulem coefficient discrepancy" worst
end

function manufactured_errors(h)
    d = PeriodicDomain(64, 2pi)
    eta(x) = 0.13cos(x+0.2)
    slope(x) = -0.13sin(x+0.2)
    profile(z) = isinf(h) ? exp(2z) : cosh(2(z+h))/cosh(2h)
    vertical(z) = isinf(h) ? 2exp(2z) : 2sinh(2(z+h))/cosh(2h)
    psi(x) = cos(2x-0.3)*profile(eta(x))
    speed(x) = cos(2x-0.3)*vertical(eta(x))
    flux(x) = speed(x) + 2slope(x)*sin(2x-0.3)*profile(eta(x))
    errors = Float64[]
    velocity_errors = Float64[]
    for m in 1:8
        p = HOSProblem(d; order=m, depth=h)
        u = WaveState(p, sampled(eta,d), sampled(psi,d))
        z = similar(u.psi)
        out = zeros(d.sizes)
        physical!(out,p,dirichlet_neumann!(z,p,u))
        push!(errors, maximum(abs, out-sampled(flux,d)))
        physical!(out,p,surface_velocity!(z,p,u))
        push!(velocity_errors, maximum(abs, out-sampled(speed,d)))
        grid = velocity_grid(p)
        full = surface_velocity_grid!(zeros(grid.sizes),p,u)
        @test maximum(abs, full-sampled(speed,grid)) <= 1.1last(velocity_errors) + 1000eps()
    end
    errors, velocity_errors
end

@testset "An exact harmonic field has geometrically decreasing truncation error" begin
    for h in (0.7,Inf)
        flux, speed = manufactured_errors(h)
        @info "Maximum pointwise errors by wave order" depth=h flux=Tuple(flux) speed=Tuple(speed)
        if isinf(h)
            # G₁ has multiplier kl−|k||l| on a shift l→k. A unit
            # surface harmonic cannot connect opposite nonzero signs.
            @test abs(flux[2]-flux[1]) < 64eps()
            flux = flux[2:end]
        end
        # A two-order reduction by a factor below 1/4 gives an explicit
        # geometric envelope after the first nonconstant partial sum.
        @test all(flux[3:end] .< flux[1:end-2] ./ 4)
        @test all(speed[3:end] .< speed[1:end-2] ./ 4)
    end
end

@testset "Projected velocity agrees with quadrature of the full velocity on a wider grid" begin
    for ns in ((8,), (6,6)), m in (2,4,6)
        d = PeriodicDomain(ns, ntuple(_ -> 2pi,length(ns)))
        p = HOSProblem(d; order=m, depth=0.54)
        eta = [0.08sin(0.83i) for i in LinearIndices(ns)]
        psi = [0.11cos(0.52i) for i in LinearIndices(ns)]
        u = WaveState(p,eta,psi)
        kept = surface_velocity!(similar(u.psi),p,u)
        grid = velocity_grid(p)
        full = surface_velocity_grid!(zeros(grid.sizes),p,u)
        @test all(grid.sizes .> 2m .* (ns .÷ 2))
        for I in CartesianIndices(kept)
            modes = ntuple(length(ns)) do a
                k = d.modes[a][I[a]]
                2abs(k) == ns[a] ? (-k,k) : (k,)
            end
            coefficient = zero(ComplexF64)
            for k in Iterators.product(modes...), J in CartesianIndices(full)
                phase = sum((J[a]-1)*k[a]/grid.sizes[a] for a in eachindex(ns))
                coefficient += full[J]*cispi(-2phase)
            end
            # Direct quadrature sums up to four signed Nyquist representatives.
            @test abs(coefficient/length(full)-kept[I]) < 32eps()*sqrt(length(full))
        end
    end
end

@testset "The full vertical velocity can contain modes outside the state band" begin
    d = PeriodicDomain(5, 2pi)
    p = HOSProblem(d; order=2)
    u = WaveState(p)
    u.eta[3] = u.psi[3] = 1/2
    # For η=ψ=cos(2x), w₁=2 cos(2x), w₂=2−2 cos(4x).
    grid = velocity_grid(p)
    full = surface_velocity_grid!(zeros(grid.sizes),p,u)
    @test maximum(abs, full-sampled(x -> 2cos(2x)+2-2cos(4x),grid)) < 80eps()
    @test surface_velocity!(similar(u.psi),p,u) ≈ [2,0,1] atol=20eps()
end

@testset "A change of level preserves deep-water surface rates only" begin
    d = PeriodicDomain(16, 2pi)
    for truncation in (West(), DommermuthYue())
        p = HOSProblem(d; depth=Inf, order=4, gravity=2.0, truncation)
        u = WaveState(p)
        u.eta[2], u.psi[2] = 0.05, -0.05im
        v = copy(u)
        v.eta[1] = 1000
        a, b = residual(p,u), residual(p,v)
        @test a.eta == b.eta && a.psi[2:end] == b.psi[2:end]
        @test b.psi[1] - a.psi[1] ≈ -2000
        @test dirichlet_neumann!(similar(u.eta),p,u) == dirichlet_neumann!(similar(v.eta),p,v)
        @test surface_velocity!(similar(u.eta),p,u) == surface_velocity!(similar(v.eta),p,v)
        shift = WaveState(p)
        shift.eta[1] = 1
        rate = jacobian_action(p,v,shift)
        @test iszero(rate.eta) && rate.psi == -p.gravity * shift.eta
        @test v.eta[1] == 1000
    end

    # At finite depth the same shift changes the distance to the bed.
    q = HOSProblem(d; depth=1.0, order=2)
    u = WaveState(q)
    u.psi[2] = 0.5
    u.eta[1] = 0.25
    @test residual(q,u).eta[2] ≈ (tanh(1.0) + 0.25 * sech(1.0)^2) * u.psi[2]

    # The exported potential is evaluated at the original plane even in deep water.
    p = HOSProblem(d; depth=Inf, order=2)
    traces = [zeros(ComplexF64,velocity_grid(p).spectral_size) for _ in 1:p.order]
    flat_traces!(traces,p,u)
    @test traces[2][2] ≈ -u.eta[1] * u.psi[2]
end

@testset "Flat traces retain the harmonics of the order-by-order Dirichlet condition" begin
    p = HOSProblem(PeriodicDomain(6,2pi); order=3)
    u = WaveState(p)
    u.eta[2] = u.psi[3] = 1/2
    grid = velocity_grid(p)
    traces = [zeros(ComplexF64,grid.spectral_size) for _ in 1:p.order]
    flat_traces!(traces,p,u)
    # The input is η=cos x, ψ=cos(2x). Thus A₂=−cos x−cos(3x),
    # and A₃=cos x (cos x+3cos(3x))−2cos²x cos(2x).
    expected = (x -> cos(2x), x -> -cos(x)-cos(3x),
                x -> cos(x)*(cos(x)+3cos(3x))-2cos(x)^2*cos(2x))
    for (s,f) in zip(traces,expected)
        values = sampled(f,grid)
        for k in 0:length(s)-1
            coefficient = sum(v*cispi(-2k*(j-1)/length(values)) for (j,v) in pairs(values))/length(values)
            @test abs(s[k+1]-coefficient) < 12eps()*length(values)
        end
    end
end
