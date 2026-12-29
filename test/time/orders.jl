# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# For a root with child trees tⱼ, its stage weight is the componentwise
# product of A times the children's weights. The exact elementary weight
# is 1/(n ∏γ(tⱼ)), with n the number of vertices and γ(leaf)=1.
function check_tableau(tab)
    T = eltype(tab.b)
    vectors, orders, densities = [ones(T,length(tab.b))],[1],[1]
    worst, companion = zeros(T,tab.order),zeros(T,tab.order)
    low = isempty(tab.defect) ? tab.b : tab.b-tab.defect
    worst[1], companion[1] = abs(sum(tab.b)-1),abs(sum(low)-1)
    function attach_children(n,left,first,v,density)
        if left == 0
            push!(vectors,v)
            push!(orders,n)
            push!(densities,n*density)
            exact = inv(T(n*density))
            worst[n] = max(worst[n],abs(sum(tab.b.*v)-exact))
            companion[n] = max(companion[n],abs(sum(low.*v)-exact))
            return
        end
        for j in first:length(orders)
            orders[j] > left && break
            attach_children(n,left-orders[j],j,v.*(tab.a*vectors[j]),density*densities[j])
        end
    end
    for n in 2:tab.order
        attach_children(n,n-1,1,vectors[1],1)
    end
    tolerance = T <: Rational ? zero(T) : 1000eps(T)
    @test maximum(abs,tab.c-vec(sum(tab.a;dims=2))) <= tolerance
    @test maximum(worst) <= tolerance
    if !isempty(tab.defect)
        @test maximum(companion[1:end-1]) <= tolerance
        @test companion[end] > tolerance
    end
end

@testset "Runge–Kutta order conditions, including both weights of every pair" begin
    setprecision(BigFloat,256) do
        for method in one_step_methods[1:11]
            irrational = method isa LawsonTsit54 || (method isa LawsonVerner && method.order == 9)
            T = irrational ? BigFloat : Rational{BigInt}
            check_tableau(tableau(T,method))
        end
    end
end

function linear_test(T,depth,method)
    d = PeriodicDomain((5,5),(2T(pi),2T(pi)); T)
    p = HOSProblem(d;order=1,gravity=1,depth)
    initial = WaveState(p)
    initial.eta[1] = T(1)/16
    initial.psi[1] = -T(1)/8
    a,b = complex(T(1)/8,T(1)/16),complex(T(1)/7,-T(1)/11)
    initial.eta[2,2],initial.psi[2,2] = a,b
    κ = sqrt(T(2))
    symbol = κ*tanh(κ*depth)
    ω = sqrt(symbol)
    errors = T[]
    classical = method isa ClassicalRK4 || method isa Relaxation{ClassicalRK4}
    for n in (classical ? (4,8) : (4,))
        u,s,t = copy_state(initial),TimeStepper(p,method),zero(T)
        for j in 1:n
            step!(u,p,-one(T)/n,s)
            t += last_dt(s)
        end
        function modal_error(state,time)
            sn,cs = sincos(ω*time)
            max(abs(state.eta[2,2]-(cs*a+sn/ω*symbol*b)),abs(state.psi[2,2]-(cs*b-sn/ω*a)))
        end
        err = modal_error(u,t)
        @test abs(u.psi[1]-(initial.psi[1]-t*initial.eta[1])) < 50eps(T)
        if !classical
            τ = 3last_dt(s)/8
            out = interpolate!(WaveState(p),s,left(s)+τ)
            time = t-last_dt(s)+τ
            @test modal_error(out,time) < 50eps(T)
            @test abs(out.psi[1]-(initial.psi[1]-time*initial.eta[1])) < 50eps(T)
        end
        push!(errors,err)
    end
    if classical
        @test abs(log2(errors[1]/errors[2])-4) < 0.2
    else
        @test only(errors) < 50eps(T)
    end
end

@testset "Signed linear-wave propagation, oblique modes and the mean shear" begin
    setprecision(BigFloat,112) do
        for T in (Float64,Double64,BigFloat), depth in (T(2),T(Inf)), method in methods
            linear_test(T,depth,method)
        end
    end
end

function fixed_interval(p,initial,series,method,n)
    T = eltype(p.domain)
    u,s = copy_state(initial),TimeStepper(p,method)
    dt,t = one(T)/n,zero(T)
    first_defect,drift = zero(T),zero(T)
    H0 = energy(p,u)
    for j in 1:n
        measured_step!(u,p,dt,s)
        t += last_dt(s)
        j == 1 && has_error_estimate(method) && (first_defect=wave_norm(defect(s)))
        if s.method isa Relaxation
            drift = max(drift,abs(energy(p,u)/H0-1))
        end
    end
    wave_error(u,series_value(series,t)),first_defect,drift
end

function temporal_orders(p,initial,series,method)
    T = eltype(p.domain)
    s = TimeStepper(p,method)
    order = method_order(inner(s).method)
    # High orders reach double-precision roundoff on the finer grids.
    n = method isa LawsonAdamsBashforth ? 16 : order >= 8 ? 2 : 8
    coarse,dc,hc = fixed_interval(p,initial,series,method,n)
    fine,df,hf = fixed_interval(p,initial,series,method,2n)
    rate = log2(coarse/fine)
    @test abs(rate-order) < 0.5
    estimator_departure = 0.0
    if has_error_estimate(inner(s).method)
        estimator_departure = Float64(abs(log2(dc/df)-order))
        @test estimator_departure < 0.4
    end
    if s.method isa Relaxation
        @test max(hc,hf) < 12eps(T)
    end
    Float64(rate),estimator_departure,Float64(max(hc,hf))
end

# The symmetric crest has real elevation and imaginary potential coefficients.
# Time reversal therefore puts the leading error of an odd-order method in
# real elevation and imaginary potential (and reverses these for even order).
# This parity projection removes the term of order p+2 from the local test.
# Adams methods use both components at a fixed horizon after their startup.
function physical_order(p,initial,speed,method,steepness)
    T = eltype(p.domain)
    s = TimeStepper(p,method)
    order = method_order(inner(s).method)
    adams = method isa LawsonAdamsBashforth
    errors = T[]
    for j in (1,2)
        n = adams ? 16j : 1
        subdivision = order>=6 ? 2 : order==5 ? (steepness > T(3)/20 ? 12 : 8) : 4
        h = adams ? one(T)/n : one(T)/(subdivision*j)
        u,t = copy_state(initial),zero(T)
        for _ in 1:n
            step!(u,p,h,s)
            t += last_dt(s)
        end
        target = translated_wave(initial,speed,t)
        read_eta,read_psi = adams ? (abs,abs) : isodd(order) ? (real,imag) : (imag,real)
        err = maximum(2:3) do i
            max(abs(read_eta(u.eta[i]-target.eta[i])),abs(read_psi(u.psi[i]-target.psi[i])))
        end
        push!(errors,err)
    end
    Float64(log2(errors[1]/errors[2]) - !adams)
end

function stokes_tests(T,wave,projection)
    depth,steepness = T(wave.depth),T(wave.steepness)
    initial = WaveState(Complex{T}.(projection.eta),Complex{T}.(projection.psi))
    low = WaveState(initial.eta[1:3],initial.psi[1:3])
    small = HOSProblem(PeriodicDomain(5,2T(pi);T);order=2,depth,gravity=1)
    series = reference_series(low,depth;degree=44)
    @test wave_error(series_value(series,one(T)),series_value(series,one(T);terms=39)) < T(1e-18)
    du = rhs!(WaveState(small),small,low)
    @test wave_error(du,WaveState(series[1][:,2],series[2][:,2])) < 10eps(T)
    M = steepness < T(3)/20 ? 10 : 18
    resolved = HOSProblem(PeriodicDomain(2length(initial.eta)-1,2T(pi);T);order=M,depth,gravity=1)
    worst_temporal,worst_estimator,worst_physical,drift = 0.,0.,0.,0.
    for method in methods
        @testset "$method" begin
            order = method_order(method)
            rate,estimator_departure,dH = temporal_orders(small,low,series,method)
            drift = max(drift,dH)
            worst_temporal = max(worst_temporal,abs(rate-order))
            worst_estimator = max(worst_estimator,estimator_departure)
            measured = physical_order(resolved,initial,T(wave.speed),method,steepness)
            @test abs(measured-order) < 0.5
            worst_physical = max(worst_physical,abs(measured-order))
        end
    end
    @info "Stokes temporal orders and peak relative energy error" T depth steepness worst_temporal worst_estimator worst_physical drift
end

@testset "Stokes time convergence across depth, steepness and precision" begin
    setprecision(BigFloat,112) do
        for depth in (2,Inf), steepness in (1//10,1//5)
            wave = References.stokes_wave(BigFloat(depth),BigFloat(steepness);nodes=256,tol=big"1e-23")
            projection = projected_stokes(wave,steepness==1//10 ? 16 : 23)
            for T in (Float64,Double64)
                @testset "$T, kh=$depth, kH/2=$steepness" begin
                    stokes_tests(T,wave,projection)
                end
            end
        end
    end
end
