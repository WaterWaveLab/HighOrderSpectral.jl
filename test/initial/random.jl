# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "JONSWAP modal energy and seeded phases" begin
    for h in (1.,Inf), dims in ((64,), (64,16))
        lengths = length(dims)==1 ? (16pi,) : (16pi,8pi)
        p = HOSProblem(PeriodicDomain(dims,lengths);gravity=1,depth=h,order=2)
        spreading = length(dims)==1 ? nothing : 4
        P, Hs, seed = 2pi/sqrt(tanh(h)), .2, 19871212
        kwargs = (; peak_period=P, significant_height=Hs, spreading)
        sea = random_sea(p;kwargs...,seed)
        repeat = random_sea(p;kwargs...,seed)
        other = random_sea(p;kwargs...,seed=seed+1)
        u = sea.state
        @test sea.seed === UInt64(seed) && sea.generator === :SplitMix64
        @test reinterpret(UInt64,vec(u.eta)) == reinterpret(UInt64,vec(repeat.state.eta))
        @test reinterpret(UInt64,vec(u.psi)) == reinterpret(UInt64,vec(repeat.state.psi))
        @test u.eta != other.state.eta

        # Compare normalized modal energies with an independent dispersion
        # Jacobian written in terms of the phase speed and sinh(2kh).
        weights = zero(real.(u.eta))
        for I in CartesianIndices(weights)
            kx = p.domain.wavenumbers[1][I[1]]
            ky = length(dims)==1 ? 0. : p.domain.wavenumbers[2][I[2]]
            k = hypot(kx,ky)
            w = sqrt(k*tanh(k*h))
            r = w*P/(2pi)
            if kx>0 && I[1]!=dims[1]÷2+1 && (length(dims)==1 || I[2]!=dims[2]÷2+1) &&
               .6 <= r <= 1.8
                group = w/(2k)*(1+(isinf(h) ? 0. : 2k*h/sinh(2k*h)))
                sigma = r <= 1 ? .07 : .09
                density = exp(-1.25r^-4 + log(3.3)*exp(-(r-1)^2/(2sigma^2)))/r^5
                weights[I] = density*group*(length(dims)==1 ? 1 : (kx/k)^4/k)
                @test abs(u.psi[I]+im*u.eta[I]/w) < 1e-16
                @test u.eta[I] != other.state.eta[I]
            end
        end
        @test abs2.(u.eta) ≈ (Hs/4)^2 .* weights ./ sum(p.domain.weights .* weights)
        @test sqrt(sum(p.domain.weights .* abs2.(u.eta))) ≈ Hs/4
        @test abs.(u.eta) ≈ abs.(other.state.eta)
        for field in (u.eta,u.psi)
            # The stored boundary planes and the negative-x conjugates make
            # a real field. A real inverse/forward round trip tests both.
            grid = zeros(dims)
            physical!(grid,p,field)
            restored = similar(field)
            spectrum!(restored,p,grid)
            @test restored ≈ field
            if length(dims)==2
                for ix in (1,dims[1]÷2+1), j in 0:dims[2]-1
                    @test field[ix,1+j] == conj(field[ix,1+mod(-j,dims[2])])
                end
            end
        end
        grid = physical!(zeros(dims),p,u.eta)
        @test sum(abs2,grid)/length(grid) ≈ (Hs/4)^2
    end
    p = HOSProblem(PeriodicDomain((33,7),(16pi,6.));gravity=1,depth=1)
    kwargs = (;peak_period=2pi,significant_height=.1,seed=0)
    sea = random_sea(p;kwargs...,gamma=1,band=(.7,1.6))
    @test all(iszero,sea.state.eta[:,2:end])
    # The first three standard SplitMix64 words from seed zero fix the
    # public phase order as well as the integer-to-turns conversion.
    words = (0xe220a8397b1dcdaf,0x6e789e6aa1b965f4,0x06c45d188009454f)
    waves = filter(!iszero,sea.state.eta[:,1])
    for (z,word) in zip(waves,words)
        @test z/abs(z) ≈ cispi(2ldexp(Float64(word >> 11),-53))
    end
    @test_throws ArgumentError random_sea(p;kwargs...,band=(11,15))
    @test_throws ArgumentError random_sea(p;kwargs...,spreading=-1)
    @test_throws ArgumentError random_sea(p;kwargs...,sigma_high=0)
    d = PeriodicDomain(49,16Double64(pi))
    p2 = HOSProblem(d;gravity=3,depth=2,order=1)
    wide = random_sea(p2;peak_period=Double64(5),significant_height=Double64(1)/8,seed=0)
    @test abs(sum(d.weights .* abs2.(wide.state.eta))*1024-1) < 16eps(Double64)
end
