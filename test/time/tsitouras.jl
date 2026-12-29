# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using LinearAlgebra: norm

# Reconstruct the root selected by Table 1 of Tsitouras (2011, p. 772) from
# its printed decimals, the column condition (2) of p. 771 and the order
# conditions listed in the Appendix, p. 774.
function tsit_parameters()
    parse.(BigFloat,[
        "0.9800255409045097", "0.3354806554923570", "-6.359448489975075", "4.362295432869581",
        "-11.74888356406283", "7.495539342889836", "-0.09249506636175525",
        "-12.92096931784711", "8.159367898576159", "-0.07158497328140100", "-0.02826905039406838",
        "0.4798896504144996", "1.379008574103742", "-3.290069515436081", "2.324710524099774",
        "0.000816434459657", "-0.007880878010262", "0.144711007173263", "-0.582357165452555", "0.458082105929187"])
end

function tsit_arrays(x)
    T = eltype(x)
    c = T[0,161//1000,327//1000,9//10,x[1],1,1]
    a = zeros(T,7,7)
    next = 2
    for i in 2:6
        for j in 2:i-1
            a[i,j] = x[next]
            next += 1
        end
        a[i,1] = c[i]-sum(a[i,:])
    end
    b = T[0,1//100,x[12:15]...,0]
    b[1] = 1-sum(b)
    a[7,:] = b
    difference = T[0,x[16:20]...,-1//66]
    difference[1] = -sum(difference)
    (;a,b,c,difference)
end

function tsit_conditions(x)
    (;a,b,c,difference) = tsit_arrays(x)
    ac = a*c
    aac = a*ac
    ac2 = a*(c.^2)
    low = hcat(c,c.^2,ac,c.^3,c.*ac,ac2,aac)
    fifth = hcat(c.^4,c.^2 .* ac,ac.^2,c.*ac2,c.*aac,a*(c.^3),a*(c.*ac),a*ac2,a*aac)
    vcat(transpose(low)*b - [1//2,1//3,1//6,1//4,1//8,1//12,1//24],
         transpose(low)*difference,
         transpose(fifth)*b - [1//5,1//10,1//20,1//15,1//30,1//20,1//40,1//60,1//120],
         (transpose(a)*b + (c.-1).*b)[2:5])
end

@testset "Reconstruction of the Tsitouras weights from the printed table" begin
    setprecision(BigFloat,384) do
        x = tsit_parameters()
        δ = sqrt(eps(BigFloat))
        for _ in 1:5
            # The residual is polynomial. Its complex-step derivative has
            # O(δ²) truncation error and avoids subtracting nearby residuals.
            jac = hcat((imag.(tsit_conditions(x + im*δ*(eachindex(x).==j)))/δ for j in eachindex(x))...)
            x -= jac \ tsit_conditions(x)
        end
        @test norm(tsit_conditions(x),Inf) < big"1e-105"
        rebuilt = tsit_arrays(x)
        tab = tableau(BigFloat,LawsonTsit54())
        @test maximum(abs,rebuilt.a-tab.a) < big"1e-81"
        @test maximum(abs,rebuilt.b-tab.b) < big"1e-81"
        @test maximum(abs,rebuilt.difference-tab.defect) < big"1e-81"
    end
end
