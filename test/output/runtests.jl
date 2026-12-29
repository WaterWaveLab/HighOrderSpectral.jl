# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module OutputTests

using Test
using HighOrderSpectral
using WaveTimeSteppers

if isnothing(Base.find_package("HDF5"))
    @info "Skipping HDF5 output tests because HDF5 is unavailable in this environment"
else
    using HDF5
    using DoubleFloats: Double64
    include("hdf5.jl")
    @testset "RecordWriter display summary" begin
        p = HOSProblem(PeriodicDomain(17, 2pi); order = 2, depth = 1.0, gravity = 1.0)
        u = WaveState(p)
        mktempdir() do dir
            path = joinpath(dir, "show_test.h5")
            w = open_record(path, p; layout = :native)
            record!(w, 0.0, u)
            s_open = sprint(show, w)
            @test occursin("layout=:native", s_open) && occursin("open=true", s_open) && occursin("samples=1", s_open)
            close(w)
            s_closed = sprint(show, w)
            @test occursin("open=false", s_closed)
        end
    end
end

end
