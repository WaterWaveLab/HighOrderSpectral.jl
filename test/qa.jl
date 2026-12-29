# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module QualityTests
using Test, Aqua, Documenter, ExplicitImports, HDF5
using WaterWaveBase, WaveTimeSteppers, HighOrderSpectral, WaterWaveTestSuite

const H = HighOrderSpectral
const S = WaterWaveTestSuite
const Ext = Base.get_extension(H,:HighOrderSpectralHDF5Ext)

@testset "Package quality" begin
    Aqua.test_all(H)
    packages = (H,WaterWaveBase,WaveTimeSteppers,S)
    for (i,m) in enumerate(packages), n in packages[i+1:end]
        for name in intersect(names(m),names(n))
            @test getfield(m,name) === getfield(n,name)
        end
    end
    @test isempty(Test.detect_ambiguities(packages...,Ext))

    # These Base hooks rebuild plans and check potentially overlapping storage.
    # WaveTimeSteppers 0.3 has no public error mask or separation hook for a
    # third component. The two specializations live in time/wts_compat.jl.
    core = (:deepcopy_internal,:mightalias,:scaled_error,:separate)
    # The extension shares the parent package's internal storage and validators.
    # Exact continuation needs the step policy and both words of the WTS clock.
    # HDF5 has no public equivalent for resizing the appendable time dimension.
    codec = (:DommermuthAdjustment,:GaugeState,:check_restart,:check_state,:isnyquist,
             :AdaptiveSteps,:EqualSteps,:Moment,:set_extent_dims)
    for m in (H,Ext)
        @testset "Explicit imports in $m" begin
            @test isnothing(check_no_implicit_imports(m))
            @test isnothing(check_no_stale_explicit_imports(m))
            @test isnothing(check_all_explicit_imports_via_owners(m))
            @test isnothing(check_all_explicit_imports_are_public(m))
            @test isnothing(check_all_qualified_accesses_via_owners(m))
            # ExplicitImports also visits loaded extensions when checking H.
            ignore = m === H ? (core...,codec...) : codec
            @test isnothing(check_all_qualified_accesses_are_public(m;ignore))
            @test isnothing(check_no_self_qualified_accesses(m))
        end
    end
    @testset "Executable help" begin
        # Documenter.doctest(m; manual=false) uses a default HTML formatter
        # which probes the Git remote even for a source archive. Use the same
        # doctest-only build with edit links explicitly disabled for offline CI.
        function doctests(m)
            mktempdir() do root
                mkdir(joinpath(root,"src"))
                format = Documenter.HTML(edit_link=nothing,disable_git=true)
                Documenter.makedocs(;root,format,remotes=nothing,sitename=string(m),
                                    doctest=:only,modules=[m])
                true
            end
        end
        result = S.check_help(H;run=doctests)
        @test S.passed(result)
    end
end

end
