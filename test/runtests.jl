# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using HighOrderSpectral
using WaveTimeSteppers

const VALID_TEST_GROUPS = ("core", "time", "initial", "output", "usability", "docs", "qa",
                           "ecosystem", "cubic", "adversarial", "variable_bed", "mel_hos",
                           "adjoint_coupling", "all")

function selected_test_groups(args)
    isempty(args) && return Set(VALID_TEST_GROUPS)
    requested = Set(lowercase.(String.(args)))
    unknown = setdiff(requested, Set(VALID_TEST_GROUPS))
    if !isempty(unknown)
        throw(ArgumentError(
            "unknown test group(s): $(join(sort!(collect(unknown)), ", ")). " *
            "Valid groups are: $(join(VALID_TEST_GROUPS, ", "))"
        ))
    end
    "all" in requested ? Set(VALID_TEST_GROUPS) : requested
end

const RUN_GROUPS = selected_test_groups(ARGS)

@testset verbose=true "HighOrderSpectral.jl" begin
    if "core" in RUN_GROUPS
        @testset "HighOrderSpectral" begin
            include("core/domain.jl")
            include("core/flux.jl")
            include("core/evolution.jl")
            include("core/transforms.jl")
        end

        reference_tests = joinpath(@__DIR__, "references_selftest.jl")
        if isfile(reference_tests)
            include(reference_tests)
            include("core/reference_comparison.jl")
        end
    end

    if "usability" in RUN_GROUPS
        include("core/usability.jl")
    end

    if "time" in RUN_GROUPS
        include("time/runtests.jl")
    end

    if "initial" in RUN_GROUPS
        include("initial/runtests.jl")
    end

    if "output" in RUN_GROUPS
        include("output/runtests.jl")
    end

    if "docs" in RUN_GROUPS
        @testset "Every exported name has a description" begin
            undocumented = [n for n in names(HighOrderSpectral) if n !== :HighOrderSpectral &&
                            !haskey(Base.Docs.meta(HighOrderSpectral), Base.Docs.Binding(HighOrderSpectral, n))]
            @test isempty(undocumented)
        end
    end

    for (group,source) in (("qa","qa"),("ecosystem","ecosystem"),
                           ("cubic","cubic_zakharov"),("adversarial","adversarial"),
                           ("variable_bed","variable_bed"),("mel_hos","mel_hos"),
                           ("adjoint_coupling","adjoint_coupling"))
        group in RUN_GROUPS && include(source * ".jl")
    end
end
