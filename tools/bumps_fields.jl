# bumps_fields.jl: the real-space fields of the relaxed AB bilayer on the lattice of bumps (studies/Patterned-Bernal,
# period 20 nm, the poster amplitude), for the talk's tunneling maps: substrate and top heights, interlayer distance (Å),
# the lattice coordinates s of the local registry ϕ = ϕAB + u + (d0 + χ h) ∇h̄, and the slip u = u1 - u2 (units a).
# Run from studies/Patterned-Bernal: julia --project=. /tmp/checks/bumps_fields.jl OUTFILE
using JLD2
task_local_storage(:definitions_only, true) do
    include(joinpath(pwd(), "Patterned-Bernal-Plot.jl"))
end
out = ARGS[1]
p = PATTERNS.bumps
folder, tag, A = datafolder("bumps"), runtag(p.L, p.φs[1], p.box, N_SHELL), last(p.A)
xs = collect(range(-0.8, 0.8, 321))
q = bernal_fields(folder, tag, A, xs)
println("bumps: A = $A (rms of the substrate, Å), L = $(q.nm) nm, tag $tag; hsub $(extrema(q.hsub)) Å, dist $(extrema(q.dist)) Å")
open(out, "w") do io
    write(io, Int64(length(xs)), Float64(q.nm), Float64(A), Float64(q.a))
    write(io, Float64.(xs))
    for F in (q.hsub, q.htop, q.dist, first.(q.s), last.(q.s), q.ux, q.uy)
        write(io, Float64.(F))                                  # column-major: F[i, j] at (xs[i], xs[j])
    end
end
println("wrote ", out)
