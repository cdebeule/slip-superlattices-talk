# stacking energy of bilayer graphene along the armchair line AA -> AB -> SP -> BA -> AA (the study's parameters)
using MoireRelaxBuckling, JLD2, StaticArrays, Printf
p = load("/home/claude/moirerelaxbuckling/studies/Patterned-Bernal/data_corrugation/params_L2309.4_phi22.3_freebox_40.jld2")
c, γ0, a = SVector{5}(p["Vγ"]), p["γ0"], p["a"]
ϕAB = (a1 + a2) / 3
u = ϕAB / sqrt(sum(abs2, ϕAB))                       # unit vector from AA towards AB (units a)
open("/tmp/mock_build/gamma_cut.csv", "w") do io
    println(io, "s_A,gamma_meV_per_cell")
    for s in range(0, 2 * sqrt(3) * a, 601)           # AA (0) to AA (2√3 a/√3·... = 4.26 Å)
        @printf(io, "%.5f,%.5f\n", s, γ0 + first(VdV_fast(u * s / a, c...)))
    end
end
for (name, s) in (("AA", 0.0), ("AB", a / sqrt(3)), ("SP", 1.5a / sqrt(3)), ("BA", 2a / sqrt(3)))
    @printf("%s at %.3f Å: %.3f meV/cell\n", name, s, γ0 + first(VdV_fast(u * s / a, c...)))
end
