# fields of one bumps run of the Patterned-Bernal study (AB bilayer graphene on a triangular lattice of bumps,
# period L = 20 nm, rms height A = 6 Å, phi = 0, isotropic box): heights of the substrate and of the top layer (Å)
# and the stacking energy (meV/cell) on a grid xs × xs (units of L), via bernal_fields of Patterned-Bernal-Plot.jl
include(joinpath(pwd(), "Patterned-Bernal-Plot.jl"))
folder, tag, A = datafolder("bumps"), runtag(200.0, 0.0, :iso, 20), 6.0
xs = range(-1.3, 1.3, 421)
q = bernal_fields(folder, tag, A, xs)
open(ARGS[1], "w") do io
    write(io, Int64(length(xs)), Float64(first(xs)), Float64(last(xs)), Float64(q.nm))
    write(io, Float64.(q.hsub), Float64.(q.htop), Float64.(q.γ))
end
println("A = $A Å rms: γ range ", extrema(q.γ), " meV/cell; top layer ", extrema(q.htop), " Å; L = ", q.nm, " nm")
