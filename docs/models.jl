# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using HighOrderSpectral
for (tag, method, m) in (("west1", West(), 1), ("west2", West(), 2),
                         ("west3", West(), 3), ("west4plus", West(), 4),
                         ("dy", DommermuthYue(), 1))
    for (name, d) in (("finite", 2.0), ("deep", Inf))
        for dom in (PeriodicDomain(9, 2pi), PeriodicDomain((9, 7), (2pi, 2pi)))
            p = HOSProblem(dom; order=m, depth=d, truncation=method)
            @assert p.order == m && p.depth == d && p.truncation isa typeof(method)
        end
        println(tag, "-", name)
    end
end
for dom in (PeriodicDomain(9, 2pi), PeriodicDomain((9, 7), (2pi, 2pi)))
    vb = VariableBedHOSProblem(dom; bathymetry=2.0, order=3, bottom_order=2)
    @assert vb.bottom_order == 2
    mel = MELHOSProblem(dom; order=3, depth=2.0)
    @assert mel.eulerian.order == 3
end
println("variable-bed-hos")
println("mel-hos")
