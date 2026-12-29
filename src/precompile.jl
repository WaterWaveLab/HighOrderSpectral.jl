# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@setup_workload begin
    @compile_workload begin
        for dims in ((17,), (9,9))
            p = HOSProblem(PeriodicDomain(dims,map(_ -> 2pi,dims));order=3,gravity=1)
            u = WaveState(p)
            u.eta[2] = 0.01
            rhs!(similar(u),p,u)
            step!(u,p,0.01)
            s = TimeStepper(p,u)
            adaptive_step!(u,p,0.01,s;atol=(1e-9,1e-9))
        end
    end
end
