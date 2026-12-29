# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The travelling profiles are even in the conformal abscissa. Keep normalized
# cosine spectra in the same half-complex convention as the evolution.
function even_spectrum(plan, values::Vector{T}) where T
    coefficients = similar(plan.scratch)
    forward!(coefficients, plan, values)
    real.(coefficients)
end

function profile_values(plan::RealTransforms{T}, coefficients) where T
    values = Vector{T}(undef, 2(length(plan.scratch)-1))
    backward!(values, plan, complex.(coefficients))
end

function check_profile_controls(nodes, tol, maxiter, center, quadrature)
    nodes isa Integer && iseven(nodes) && nodes >= 16 ||
        throw(ArgumentError("use an even conformal grid with at least 16 nodes"))
    isfinite(tol) && 0 < tol < 1 && maxiter > 0 ||
        throw(ArgumentError("use a relative tolerance between zero and one and a positive iteration limit"))
    isfinite(center) || throw(ArgumentError("the crest position must be finite"))
    quadrature isa Integer && quadrature >= 0 ||
        throw(ArgumentError("the minimum quadrature size must be a nonnegative integer"))
end

# Continuous projection with the physical Jacobian. The conformal map has
# x = Lθ/(2π) + X(θ), while the periodic potential is c X(θ).
function projected_profile(yhat::Vector{T}, strip, period, conformal_period, speed, K, n) where T
    plan = RealTransforms(T, (n,))
    y = zeros(T, n÷2+1)
    copyto!(y, 1, yhat, 1, length(yhat))
    y[length(yhat)] /= 2  # split the original collocation Nyquist cosine
    shift = zeros(Complex{T}, length(y))
    jac = zeros(T, length(y))
    jac[1] = one(T)
    for m in 1:length(yhat)-1
        k = 2T(pi)*m/conformal_period
        b = y[m+1]/tanh(k*strip)
        shift[m+1] = -im*b
        jac[m+1] = 2T(pi)*m/period*b
    end
    elevation = profile_values(plan, y)
    X = profile_values(plan, shift)
    weight = profile_values(plan, jac)
    minimum(weight) > 0 || error("the conformal surface folds over in physical space")
    eta, psi = zeros(T,K+1), zeros(T,K+1)
    eta_carry, psi_carry = zero(eta), zero(psi)
    for j in 0:n÷2
        index = j+1
        # Pair opposite abscissas before accumulation to impose exact parity.
        w = (j == 0 || j == n÷2 ? 1 : 2)*weight[index]/n
        z = cispi(2*(T(j)/n + X[index]/period))
        harmonic = one(z)
        for m in eachindex(eta)
            # Compensated summation also resolves a narrow pulse on a long grid.
            dy = w*elevation[index]*real(harmonic)-eta_carry[m]
            dp = -w*speed*X[index]*imag(harmonic)-psi_carry[m]
            surface, potential = eta[m]+dy, psi[m]+dp
            eta_carry[m], psi_carry[m] = (surface-eta[m])-dy, (potential-psi[m])-dp
            eta[m], psi[m] = surface, potential
            harmonic *= z
        end
    end
    (; eta, psi)
end

function project_travelling(p::HOSProblem{T}, yhat, strip, conformal_period, speed;
                            mode, center, quadrature, tol, zero_mean) where T
    L = p.domain.lengths[1]
    period = L/mode
    K = (p.domain.sizes[1]÷2)÷mode
    n = nextpow(2, max(4(length(yhat)-1), 4(K+1), quadrature))
    params = (yhat, strip, period, conformal_period, speed, K)
    prev = projected_profile(params..., n)
    for _ in 1:6
        n *= 2
        coeff = projected_profile(params..., n)
        close(a,b) = maximum(abs,a-b) <= max(64eps(T),tol)*maximum(abs,b)
        if close(prev.eta, coeff.eta) && close(prev.psi, coeff.psi)
            state = WaveState(p)
            state.eta[1] = zero_mean ? zero(T) : coeff.eta[1]
            origin = mod(T(center),period)/period
            for m in 1:K
                j = mode*m
                phase = cispi(-2m*origin)
                eta = phase*coeff.eta[m+1]
                psi = phase*im*coeff.psi[m+1]
                if isnyquist(j,p.domain.sizes[1])
                    eta, psi = 2real(eta), 2real(psi)
                end
                # Long-crested waves occupy only the first transverse column.
                state.eta[j+1], state.psi[j+1] = eta, psi
            end
            return state
        end
        prev = coeff
    end
    error("physical Fourier projection did not converge under quadrature doubling")
end
