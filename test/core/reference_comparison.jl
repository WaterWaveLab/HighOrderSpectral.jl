# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "The solver recovers oblique harmonic traces and their integrated invariants" begin
    d = PeriodicDomain((24,24), (2pi,2pi))
    graph = References.CosineGraph(0.015, 0.04, (1,-1), 0.2)
    modes = [References.HarmonicMode((2,1),0.23,-0.1),
             References.HarmonicMode((1,-1),0.16,0.11)]
    for h in (0.7,Inf)
        values = sampled(d) do x,y
            eta, slope = References.graph_surface(graph,(x,y))
            References.surface_trace(modes,(x,y),eta,slope,h)
        end
        exact = References.manufactured_invariants(modes,graph,h; g=1)
        errs = Float64[]
        for m in (3,6)
            p = HOSProblem(d; order=m, depth=h, gravity=1)
            u = WaveState(p, getproperty.(values,:eta), getproperty.(values,:psi))
            z, out = similar(u.psi), zeros(d.sizes)
            physical!(out,p,dirichlet_neumann!(z,p,u))
            err_flux = maximum(abs,out-getproperty.(values,:flux))
            physical!(out,p,surface_velocity!(z,p,u))
            err_w = maximum(abs,out-getproperty.(values,:w))
            area = prod(d.lengths)
            @test abs(excess_volume(p,u)/area-exact.mass) < 32eps()
            @test maximum(abs,momentum(p,u)./area .- exact.momentum) < 64eps()
            # Multiplying the flux error by half the maximum trace bounds
            # the kinetic-energy error. The grid resolves the analytic tail.
            bound = maximum(abs,getproperty.(values,:psi))*err_flux/2
            @test abs(energy(p,u)/area-exact.energy) < bound + 64eps()
            push!(errs,max(err_flux,err_w))
        end
        @info "Oblique harmonic field errors at orders three and six" depth=h errs
        @test errs[2] < errs[1]/100
    end
end

@testset "The conformal Stokes wave satisfies the travelling-wave flux identity" begin
    d = PeriodicDomain(64,2pi)
    for h in (0.9,Inf)
        wave = References.stokes_wave(h,0.06; nodes=128)
        exact = sampled(x -> References.stokes_surface(wave,x),d)
        errors = Float64[]
        for m in (3,6)
            p = HOSProblem(d; order=m, depth=h, gravity=1)
            u = WaveState(p,getproperty.(exact,:eta),getproperty.(exact,:psi))
            flux = physical!(zeros(d.sizes), p, dirichlet_neumann!(similar(u.psi),p,u))
            push!(errors,maximum(abs,flux + wave.speed*getproperty.(exact,:slope)))
        end
        # Three further powers of the steepness 0.06 give a resolved
        # reduction of more than two orders of magnitude on both depths.
        @info "Travelling-wave flux errors at orders three and six" depth=h errors
        @test errors[2] < errors[1]/100
    end
end
