# aa_registry.jl: the local stacking of the saved lowest states of MoireRelaxBuckling's studies/Suspended-TBG, for the
# dots of the talk's free-standing maps (CDB, Dec 8, 23:10: "find the new AA after relaxation"). For every state of
# Export-Fields.jl (the same picks, cells and grid: 401 × 401 points over ±2.5 L, x along zigzag) it writes the
# registry ϕ = ϕ0 + u + χ (d0 + h) ∇hbar (units of a, the lab frame) exactly as Export-Fields.jl computes it for the
# stacking energy. tools/aa_points.py finds the AA points, where ϕ is a lattice vector.
# Run from the study folder (about 20 s):
#   julia --project=. <talk>/tools/aa_registry.jl OUTDIR [tbg ghbn ghbnsc]
# Writes OUTDIR/<system>_<theta>_<box>.bin: n (Int64), x0, x1 (Float64), then ϕx and ϕy (Float32, n × n, column-major:
# [i, j] at (xs[i], xs[j]), units of L).
using MoireRelaxBuckling, JLD2, StaticArrays, Printf

const N = 18
const PICKS = Dict("tbg" => [0.6, 0.85, 1.0, 2.0, 3.0, 3.5], "ghbn" => [0.0, 1.2, 2.0, 3.0],
                   "ghbnsc" => [0.0, 0.6, 1.2, 2.0, 3.0])

# the lowest cell of (θ, box), as chosen in the CSV of the sweep (as Export-Fields.jl)
function chosen_cells(name)
    lines = readlines(joinpath("data_$(name)_N$(N)", "phases_$(name).csv"))
    head = split(lines[1], ',')
    col = Dict(Symbol(h) => i for (i, h) in enumerate(head))
    out = Dict{Tuple{Float64,Symbol},String}()
    for l in lines[2:end]
        r = split(l, ',')
        out[(parse(Float64, r[col[:theta]]), Symbol(r[col[:box]]))] = String(r[col[:cell]])
    end
    return out
end

function export_registry(outdir, name, st, par, ϵ0, θ, box, cell; n = 401, w = 2.5)
    q = st["$(θ)_$(box)_$(cell)"]
    moire = MoireGeometry(moire_matrix(θ, ϵ0), q.bvecs)
    a, d0, χ = par.a, par.d0, Float64(par.hshift)
    xs = range(-w, w, n)
    f = field_synthesizer(moire, xs, xs)
    F = real_space_fields(q.X, q.h0, moire, xs, xs; a)
    gx, gy = real.(moire.g), imag.(moire.g)
    sx, sy = f(@. im * gx * q.X[:, 4] / moire.L), f(@. im * gy * q.X[:, 4] / moire.L)   # ∇hbar
    lever = d0 / a .+ F.h ./ a
    px, py = similar(sx), similar(sx)
    for j in eachindex(xs), i in eachindex(xs)
        ϕ0 = rigid_disregistry(moire, SA[xs[i], xs[j]])
        px[i, j] = ϕ0[1] + F.ux[i, j] / a + χ * lever[i, j] * sx[i, j]
        py[i, j] = ϕ0[2] + F.uy[i, j] / a + χ * lever[i, j] * sy[i, j]
    end
    out = joinpath(outdir, @sprintf("%s_%.2f_%s.bin", name, θ, box))
    open(out, "w") do io
        write(io, Int64(n), Float64(-w), Float64(w))
        write(io, Float32.(px), Float32.(py))
    end
    return out
end

outdir = mkpath(isempty(ARGS) ? "aa_registry" : ARGS[1])
for name in (length(ARGS) > 1 ? ARGS[2:end] : ["tbg", "ghbn", "ghbnsc"])
    st = load(joinpath("data_$(name)_N$(N)", "states_$(name).jld2"))
    states, par, ϵ0 = st["states"], st["par"], st["ϵ0"]
    cells = chosen_cells(name)
    for θ in PICKS[name], box in (:fixed, :iso, :free)
        println(export_registry(outdir, name, states, par, ϵ0, θ, box, cells[(θ, box)]))
    end
end
