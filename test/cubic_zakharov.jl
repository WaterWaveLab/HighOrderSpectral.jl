# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module CubicTests

using Test, HighOrderSpectral

# Independent convolution on the integer lattice. A rectangular period
# (2π,π) gives wavevector (k,2l). The second index is zero on a line.
const Series = Dict{Tuple{Int,Int},ComplexF64}
function product(x,y)
    z = Series()
    for ((k,l),a) in x, ((i,j),b) in y
        q = (i+k,j+l)
        z[q] = get(z,q,0im) + a*b
    end
    z
end
function combine(terms...)
    z = Series()
    for (c,x) in terms, (q,v) in x
        z[q] = get(z,q,0im) + c*v
    end
    z
end
apply(f,x) = Series(q => f(q...)*v for (q,v) in x)
function unpack(z,nx,ny)
    a = Series()
    for k in -(nx÷2):nx÷2, l in -(ny÷2):ny÷2
        v = k < 0 ? conj(z[1-k,1+mod(-l,ny)]) : z[1+k,1+mod(l,ny)]
        a[k,l] = v/((1+(2abs(k)==nx))*(1+(2abs(l)==ny)))
    end
    a
end
function project(a,nx,ny)
    z = zeros(ComplexF64,1+nx÷2,ny)
    for ((k,l),v) in a
        (0 <= k <= nx÷2 || 2k == -nx) && abs(l) <= ny÷2 || continue
        z[abs(k)+1,1+mod(l,ny)] += v
    end
    ny == 1 ? vec(z) : z
end

# Clamond, Dutykh and Mitsotakis (2024), equations (B.2) to (B.4). All products precede projection,
# including those inside the two occurrences of the flat flux operator.
function cubic(u,nx,ny,h,g)
    η,ψ = unpack(u.eta,nx,ny),unpack(u.psi,nx,ny)
    L(k,l) = k^2+4l^2
    D(k,l) = (r = sqrt(L(k,l)); iszero(r) || isinf(h) ? r : r*tanh(r*h))
    X(k,l) = im*k
    Y(k,l) = 2im*l
    w,lb = apply(D,ψ),apply(L,ψ)
    x,y = apply(X,ψ),apply(Y,ψ)
    b = apply(D,product(η,w))
    η² = product(η,η)
    f = combine((1,w),(-1,apply(X,product(η,x))),(-1,apply(Y,product(η,y))),
        (-1,b),(1,apply(D,product(η,b))),
        (-0.5,apply(D,product(η²,lb))),(-0.5,apply(L,product(η²,w))))
    r = combine((-g,η),(0.5,product(w,w)),(-0.5,product(x,x)),(-0.5,product(y,y)),
                (1,product(w,combine((1,product(η,lb)),(-1,b)))))
    area = ny == 1 ? 2pi : 2pi^2
    H = area/2 * sum(g*abs2(η[q])+real(conj(ψ[q])*f[q]) for q in keys(η))
    project(f,nx,ny),project(r,nx,ny),H
end

@testset "Cubic surface equations by signed convolution" begin
    for (nx,ny) in ((7,1),(8,1),(7,5),(6,4)), depth in (0.75,Inf)
        d = ny == 1 ? PeriodicDomain(nx,2pi) : PeriodicDomain((nx,ny),(2pi,pi))
        p = HOSProblem(d;order=3,depth,gravity=1.7)
        j = reshape(collect(1:nx*ny),d.sizes)
        u = WaveState(p,0.025 .* sin.(j.^2),0.04 .* cos.(j.^2 .+ j))
        f,r,H = cubic(u,nx,ny,depth,1.7)
        v = residual(p,u)
        @test maximum(abs,v.eta-f) < 4e-15
        @test maximum(abs,v.psi-r) < 4e-15
        @test maximum(abs,dirichlet_neumann!(similar(f),p,u)-f) < 4e-15
        @test abs(energy(p,u)-H) < 4e-15
    end
end

@testset "Mean drift and signed finite-order energy" begin
    d = PeriodicDomain(9,2pi)
    p = HOSProblem(d;order=1,gravity=1,truncation=DommermuthYue())
    u = WaveState(p)
    u.eta[2] = u.psi[2] = 0.1
    @test excess_volume(p,residual(p,u)) ≈ -0.04pi
    @test sum(dirichlet_neumann(p,u))*2pi/9 ≈ -0.04pi
    @test isempty(conserved_quantities(p,u))
    p = HOSProblem(d;order=2,gravity=1)
    u = WaveState(p)
    u.eta[3],u.psi[2] = 1,0.5
    @test kinetic_energy(p,u) ≈ -pi/2
    @test energy(p,u) ≈ 1.5pi
    @test_throws DomainError time_problem(p).energy(u)
end

end
