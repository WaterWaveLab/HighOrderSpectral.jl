# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Run this file to print the reference table. Growth and frequency are temporal.
include(joinpath(@__DIR__,"..","references","References.jl"))
using .References
using LinearAlgebra
using Printf

# Independent physical-coordinate formulation. Linearize Deconinck2011,
# (2.5)-(2.6), p. 144, in the moving frame. With K the test wavenumber, C,S
# the normalized vertical cosh and signed sinh, and D the Bloch derivative:
# i λ <C δη>_K = <K C (ψ_x-c) δη + S Dδψ>_K,
#   λ (δψ-W δη) = -U Dδψ - δη + W U Dδη,  U = u-c.
# The first line follows by integrating the derivative of C δη by parts.
function physical_hill(wave, μ; cutoff=24, samples=256)
    x = [2pi*j/samples for j in 0:samples-1]
    surface = stokes_surface.(Ref(wave),x)
    η = getproperty.(surface,:eta)
    W = getproperty.(surface,:w)
    U = getproperty.(surface,:u) .- wave.speed
    ψx_c = U .+ W .* getproperty.(surface,:slope)
    grid = References.FourierGrid(Float64,samples)
    fftmean(v) = References.fourier(grid,v) ./ samples
    a, w, wu = fftmean(U), fftmean(W), fftmean(W .* U)
    modes = -cutoff:cutoff
    n = length(modes)
    mass = zeros(ComplexF64,2n,2n)
    rhs = similar(mass)
    for (i,l) in enumerate(modes)
        K = l+μ
        profiles = [References.surface_factors(abs(K),y,wave.depth) for y in η]
        C = first.(profiles)
        S = last.(profiles) ./ K
        fc, fs, fd = fftmean(C), fftmean(S), fftmean(C .* ψx_c)
        for (j,m) in enumerate(modes)
            ij = mod(l-m,samples)+1
            p = m+μ
            mass[i,j] = fc[ij]
            mass[n+i,j] = -w[ij]
            mass[n+i,n+j] = i==j
            rhs[i,j] = -im*K*fd[ij]
            rhs[i,n+j] = p*fs[ij]
            rhs[n+i,j] = -(i==j)+im*p*wu[ij]
            rhs[n+i,n+j] = -im*p*a[ij]
        end
    end
    λ = eigvals(rhs,mass)
    carrier = filter(z -> 0 < imag(z) < wave.speed*μ,λ)
    return carrier[argmax(real.(carrier))]
end

function print_table(io)
    println(io,"# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io,"kh,epsilon,mu,base_nodes,coarse_cutoff,fine_cutoff,growth,frequency,cutoff_difference,physical_difference,leading_growth")
    for (h,ε,μ) in [(Inf,.005,.01),(Inf,.01,.02),(Inf,.02,.04),
                     (Inf,.1,.18),(Inf,.2,.32),(2.,.12,.15)]
        coarse = stokes_wave(h,ε;nodes=128)
        fine = stokes_wave(h,ε;nodes=256)
        a = hill_growth(coarse,μ;cutoff=20)
        b = hill_growth(fine,μ;cutoff=32)
        λ = complex(b.growth,b.frequency)
        physical = physical_hill(fine,μ;cutoff=24,samples=256)
        difference = abs(λ-complex(a.growth,a.frequency))
        check = abs(λ-physical)
        max(check,difference) < 1e-10 || error("Hill reference unresolved at ($h,$ε,$μ)")
        @printf(io,"%.12g,%.12g,%.12g,256,20,32,%.17g,%.17g,%.4g,%.4g,%.17g\n",
                h,ε,μ,b.growth,b.frequency,difference,check,isinf(h) ? benjamin_feir(ε,μ) : NaN)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    print_table(stdout)
end
