# Flat bands of twisted bilayer graphene in the Bistritzer–MacDonald model (the data of the talk's figure),
# with checks of the conventions. Usage: julia -t auto bm_flat_bands.jl [output folder]
include(joinpath(@__DIR__, "BMContinuum.jl"))
using .BMContinuum, LinearAlgebra, DelimitedFiles, Printf
BLAS.set_num_threads(1)

out = mkpath(get(ARGS, 1, "bm_output"))

for c in (3.0, 4.0, 5.0, 6.0)
    m = BM(0.975; cutoff = c)
    @printf "cutoff %.0f|b|: %3d plane waves, central bandwidth at 0.975° %.3f meV\n" c length(m.G) 1000central_width(m)
end

θs = 0.90:0.0025:1.02
Wc = [central_width(BM(θ; w0 = 0.0)) for θ in θs]
mc = BM(θs[argmin(Wc)]; w0 = 0.0)
@printf "chiral limit (w0 = 0): bandwidth %.4f meV at θ = %.4f°, α = w1/(ħv kθ) = %.4f\n" 1000minimum(Wc) mc.θ mc.w1 / (mc.ħv * mc.kθ)

fine = 0.95:0.0025:1.05
Wf = [central_width(BM(θ)) for θ in fine]
θm = fine[argmin(Wf)]
@printf "magic angle (w0 = w1 = 110 meV): %.4f°, central bandwidth %.2f meV\n" θm 1000minimum(Wf)
θscan = [0.80:0.01:1.19; 1.20:0.05:3.0]
W = [central_width(BM(θ)) for θ in θscan]
writedlm(joinpath(out, "bandwidth.csv"), [θscan W], ',')
writedlm(joinpath(out, "magic_scan.csv"), [fine Wf], ',')

for θ in (2.0, θm)
    m = BM(θ)
    ks, xs, ticks = kpath(m; n = 120)
    E = bands(m, ks; nbands = 24)
    @assert maximum(E[1, :]) < -0.2 && minimum(E[end, :]) > 0.2 "too few bands for ±200 meV"
    writedlm(joinpath(out, @sprintf("bands_%.4f.csv", θ)), [xs E'], ',')
    writedlm(joinpath(out, "ticks.csv"), ticks, ',')
end

m = BM(θm)
H = hamiltonian(m, 0.3m.b[1] + 0.1m.b[2])
E, U = bands(m, kmesh(m, 6); nbands = 4, vectors = true)
Λ0 = formfactor(m, U[:, :, 8], U[:, :, 8], (0, 0))
Λ1 = formfactor(m, U[:, :, 8], U[:, :, 8], (1, 0))
@printf "checks: ‖H - H†‖ = %.1e, ‖Λ(q = 0) - 1‖ = %.1e, ‖Λ(G = b₁)‖ = %.3f\n" norm(H - H') norm(Λ0 - I) opnorm(Λ1)
