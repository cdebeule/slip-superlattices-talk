"""
Bistritzer–MacDonald continuum model of twisted bilayer graphene: one valley, small-angle form
[R. Bistritzer and A. H. MacDonald, PNAS 108, 12233 (2011)].

Momenta are complex numbers, k = kx + i ky (1/nm); energies in eV. Both layers use the plane waves k + G,
G = m b₁ + n b₂ with |G| ≤ cutoff |b₁| around Γ; the layer Dirac points sit at the mBZ corners K₁, K₂.
Basis index of (G number g, layer ℓ, sublattice σ): 4(g - 1) + 2(ℓ - 1) + σ.
"""
module BMContinuum

using LinearAlgebra

export BM, hamiltonian, hamiltonian!, bands, kpath, kmesh, central_width, formfactor

struct BM
    θ::Float64
    w0::Float64
    w1::Float64
    ħv::Float64
    kθ::Float64
    b::NTuple{2,ComplexF64}
    K::NTuple{2,ComplexF64}
    G::Vector{ComplexF64}
    mn::Vector{NTuple{2,Int}}
    index::Dict{NTuple{2,Int},Int}
    T::Matrix{ComplexF64}
end

"""
    BM(θ; w0 = 0.11, w1 = 0.11, ħv = 0.6582, a = 0.246, cutoff = 4.0)

Twist angle θ in degrees, AA and AB tunneling w0 and w1 (eV), ħv_F (eV nm), lattice constant a (nm).
"""
function BM(θ; w0 = 0.11, w1 = 0.11, ħv = 0.6582, a = 0.246, cutoff = 4.0)
    kθ = 8π / (3a) * sind(θ / 2)
    q = kθ .* (-1im, cis(π / 6), cis(5π / 6))
    b = (q[2] - q[1], q[3] - q[1])
    K = (-q[2], q[3])
    M = ceil(Int, 2cutoff) + 1
    mn = [(m, n) for m in -M:M for n in -M:M if abs(m * b[1] + n * b[2]) <= cutoff * abs(b[1]) * (1 + 1e-12)]
    G = [m * b[1] + n * b[2] for (m, n) in mn]
    index = Dict(x => g for (g, x) in enumerate(mn))

    ϕ = cis(2π / 3)
    Tj = [[w0*conj(ϕ)^j w1; w1*ϕ^j w0*conj(ϕ)^j] for j in 0:2]
    shift = ((0, 0), (1, 0), (0, 1))
    T = zeros(ComplexF64, 4length(G), 4length(G))
    for (g, x) in enumerate(mn), j in 1:3
        g2 = get(index, x .+ shift[j], 0)
        g2 == 0 && continue
        i1, i2 = 4(g - 1) .+ (1:2), 4(g2 - 1) .+ (3:4)
        T[i1, i2] = Tj[j]
        T[i2, i1] = Tj[j]'
    end
    return BM(θ, w0, w1, ħv, kθ, b, K, G, mn, index, T)
end

Base.show(io::IO, m::BM) =
    print(io, "BM(θ = $(m.θ)°, w0 = $(m.w0) eV, w1 = $(m.w1) eV, $(length(m.G)) plane waves)")

function hamiltonian!(H::AbstractMatrix, m::BM, k::Number)
    copyto!(H, m.T)
    for (g, G) in enumerate(m.G), ℓ in 1:2
        i = 4(g - 1) + 2(ℓ - 1) + 1
        p = -m.ħv * (k + G - m.K[ℓ])
        H[i, i+1] = p
        H[i+1, i] = conj(p)
    end
    return H
end

hamiltonian(m::BM, k::Number) = hamiltonian!(similar(m.T), m, k)

"""
    bands(m, ks; nbands = 2, vectors = false)

The `nbands` bands around charge neutrality at the k points `ks` (an nbands × length(ks) matrix, eV) and,
with `vectors = true`, their eigenvectors (dim × nbands × length(ks)).
"""
function bands(m::BM, ks::AbstractArray{<:Number}; nbands::Int = 2, vectors::Bool = false)
    iseven(nbands) || throw(ArgumentError("nbands must be even"))
    dim = size(m.T, 1)
    r = dim ÷ 2 - nbands ÷ 2 + 1:dim ÷ 2 + nbands ÷ 2
    E = Matrix{Float64}(undef, nbands, length(ks))
    U = Array{ComplexF64,3}(undef, vectors ? dim : 0, nbands, length(ks))
    chunks = collect(Iterators.partition(eachindex(ks), cld(length(ks), Threads.nthreads())))
    Threads.@threads for chunk in chunks
        H = similar(m.T)
        for (ik, k) in zip(chunk, view(ks, chunk))
            F = eigen!(Hermitian(hamiltonian!(H, m, k)), r)
            E[:, ik] = F.values
            vectors && (U[:, :, ik] = F.vectors)
        end
    end
    return vectors ? (E, U) : E
end

"""
    kpath(m; n = 100)

K₁ → Γ → M → K₂ with about n points per kθ: (k points, positions in [0, 1], positions of K₁, Γ, M, K₂).
"""
function kpath(m::BM; n::Int = 100)
    K1, K2 = m.K
    nodes = (K1, zero(K1), (K1 + K2) / 2, K2)
    ks, xs, ticks = ComplexF64[], Float64[], [0.0]
    for (A, B) in zip(nodes[1:end-1], nodes[2:end])
        L = abs(B - A) / m.kθ
        for t in range(0, 1; length = max(2, round(Int, n * L)))[1:end-1]
            push!(ks, A + t * (B - A))
            push!(xs, ticks[end] + t * L)
        end
        push!(ticks, ticks[end] + L)
    end
    push!(ks, K2)
    push!(xs, ticks[end])
    return ks, xs ./ ticks[end], ticks ./ ticks[end]
end

"Spread in energy of the two central bands along K₁ → Γ → M → K₂ (eV)."
function central_width(m::BM; n::Int = 60)
    lo, hi = extrema(bands(m, kpath(m; n)[1]))
    return hi - lo
end

"N × N mesh of the mBZ: k[i, j] = ((i - 1) b₁ + (j - 1) b₂) / N."
kmesh(m::BM, N::Int) = [((i - 1) * m.b[1] + (j - 1) * m.b[2]) / N for i in 1:N, j in 1:N]

"""
    formfactor(m, U′, U, s)

Λ[m, n] = ⟨u′ₘ| exp(i(q + G)·r) |uₙ⟩ for eigenvectors U at k and U′ at k′ with k + q = k′ + G₀, where
s are the integer coordinates of G + G₀ on (b₁, b₂). Plane waves shifted out of the basis are dropped.
"""
function formfactor(m::BM, U′::AbstractMatrix, U::AbstractMatrix, s::NTuple{2,Int})
    src, dst = Int[], Int[]
    for (g, x) in enumerate(m.mn)
        g′ = get(m.index, x .+ s, 0)
        g′ == 0 && continue
        append!(src, 4(g - 1) .+ (1:4))
        append!(dst, 4(g′ - 1) .+ (1:4))
    end
    return U′[dst, :]' * U[src, :]
end

end
