# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The WaveTimeSteppers 0.3 state protocol has no public error mask. The scalar
# quadrature restores the Bernoulli gauge but must not set the physical step.
W.scaled_error(e::GaugeState,u::GaugeState,v::GaugeState,a::Tuple,r) =
    W.scaled_error(e.u,u.u,v.u,(a[1],a[2]),r)
@inline function W.separate(x::GaugeState)
    a,b,c = components(x)
    disjoint(a,b)
    disjoint(a,c)
    disjoint(b,c)
    true
end

# The counted force wraps the actual callable once at stepper construction.
function owner(s::TimeStepper)
    q = s.problem
    q isa W.SemilinearProblem && q.nonlinear!.evaluate! isa HOSForce ||
        throw(ArgumentError("a stepper made by TimeStepper(problem, state) is required"))
    q.nonlinear!.evaluate!.problem
end
owner(s::GaugeStepper) = owner(s.inner)
