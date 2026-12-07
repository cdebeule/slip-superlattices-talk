# relaxed_tbg.jl: in-plane relaxation of flat twisted bilayer graphene with MoireRelax (C3, 30 shells), with the
# stacking energy of the talk (Zhou et al., PRB 92, 155438 (2015), as studies/Suspended-TBG: AA 17.6, SP 3.06 meV/cell
# above AB) and the Lamé constants of that study, swept down to θ; writes the stacking energy V (meV/cell) and the
# relative displacement u = u1 - u2 (units a) at points of a square grid (units L) for the talk's figure.
# Run with an environment that has MoireRelax (e.g. MoireRelaxBuckling's studies/Suspended-TBG):
#   julia -t 2 --project=<env> tools/relaxed_tbg.jl tools/data/relaxed/tbg_0.50.bin 0.5
using MoireRelax, StaticArrays, Printf

const μ, λ = 43985.0, 26327.0                          # meV per monolayer cell (studies/Suspended-TBG)
const Vg = [2.004185, -0.184488, -0.046776, 0.0, 0.0]
const P = SVector{5}(Vg)
const N_shell = 30

function relax_bilayer(θ; u0 = ComplexF64[])
    ws = WorkspaceC3(N_shell, 1)
    moire = MoireGeometry(moire_matrix(θ), ws)
    K = [2 / (λ + 2μ)  2 / μ]
    C = fill(stiffness(Vg, ws), 1, 1)
    potential!(dVdu, u) = stacking_energy!((ϕ0, w) -> VdV_fast(ϕ0 + w, P...), dVdu, u, moire, ws)
    res = relax_moire(potential!, K, C, moire, ws; u0, label = @sprintf("θ = %.2f°", θ))
    return res.u, res.E_el, res.E_V
end

out = ARGS[1]
θt = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 0.5
θs = [1.2, 1.0, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3][[1.2, 1.0, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3] .>= θt - 1e-9]
sols = Matrix{ComplexF64}[]
for θ in θs
    n = length(sols)
    u0 = n == 0 ? ComplexF64[] : extrapolate(θ, θs[max(1, n - 2):n], sols[max(1, n - 2):n])
    u, E_el, E_V = relax_bilayer(θ; u0)
    push!(sols, u)
    @printf("θ = %.2f°: E_el = %.4f, E_V = %.4f, E = %.4f meV/cell\n", θ, E_el, E_V, E_el + E_V)
end

u = sols[end]
wsf = WorkspaceC3(N_shell, 1, 240)
moire = MoireGeometry(moire_matrix(θt), wsf)
D = to_grid!(wsf, u, moire)[:, :, 1]
V = [first(VdV_fast(ϕ0 + SA[real(w), imag(w)], P...)) for (ϕ0, w) in zip(wsf.ϕ0, D)]
xs = ys = collect(range(-0.65, 0.65, 261))      # the Wigner-Seitz cell of the moiré (|r| <= L/sqrt3) and a margin
Vxy = grid_to_points(V, wsf, moire, xs, ys)
uxy = grid_to_points(D, wsf, moire, xs, ys)
s = range(0, 1, 401)[1:end-1]
reg = [first(VdV_fast(s1 * SA[-0.5, sqrt(3) / 2] + s2 * SA[-1.0, 0.0], P...)) for s1 in s, s2 in s]
Vlo, Vhi = extrema(reg)
@printf("θ = %.2f°, L = %.2f nm; V over all registries %.3f..%.3f, on the relaxed map %.3f..%.3f meV/cell; max |u| = %.3f a\n",
        θt, moire.L * 0.246, Vlo, Vhi, extrema(Vxy)..., maximum(abs, uxy))
open(out, "w") do io
    write(io, Int64(length(xs)), Float64(θt), Float64(moire.L), Float64(Vlo), Float64(Vhi))
    write(io, Float32.(xs), Float32.(Vxy), Float32.(real.(uxy)), Float32.(imag.(uxy)))   # column-major: [i, j] at (xs[i], ys[j])
end
println("wrote ", out)
