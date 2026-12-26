# Energy-preservation checks built on BSeries.jl.
#
#  (N)  native_raw        : BSeries.is_energy_preserving, untouched
#  (T)  native_tol        : BSeries' own per-order routine (BSeries._is_energy_preserving) fed with the
#                           coefficients of BSeries.modified_equation as Float64, where bushy-tree
#                           coefficients with |x| < tol are set to 0 (native code tests them with iszero)
#  (P)  projection        : 256-bit distance of the modified-equation coefficients to the span of the basis
#                           that BSeries builds from rightmost_energy_preserving_tree / equivalent_trees
#  (F)  free-tree residual: NOT from BSeries. Uses only  grad(H)'F(t) = +-(elementary scalar of the free tree
#                           obtained by attaching a leaf to the root of t).  Validates BSeries' basis.
using BSeries, RootedTrees, LinearAlgebra

# ---------------------------------------------------------------- modified equation, grouped by order
"Dict order => (trees::Vector{Vector{Int}}, coefficients) of the renormalized modified equation."
function flow_by_order(series)
    flow = modified_equation(series)
    BSeries.renormalize!(flow)
    out = Dict{Int, Tuple{Vector{Vector{Int}}, Vector{valtype(flow)}}}()
    for (t, c) in flow
        ls = copy(t.level_sequence)
        isempty(ls) && continue
        trees, coeffs = get!(out, length(ls), (Vector{Int}[], valtype(flow)[]))
        push!(trees, ls); push!(coeffs, c)
    end
    return out
end

# ---------------------------------------------------------------- BSeries' own basis
"Columns e_t + (-1)^m e_{t'} exactly as assembled in BSeries._is_energy_preserving_dense."
function bseries_basis(trees)
    cols = Vector{Int}[]
    for (i, t) in enumerate(trees)
        (length(t) > 1 && BSeries.is_bushy(t)) && continue
        for g in BSeries.equivalent_trees(t)
            m = BSeries.num_branches(g)
            idx = findfirst(isequal(BSeries.rightmost_energy_preserving_tree(g)), trees)
            idx === nothing && continue
            v = zeros(Int, length(trees)); v[i] += 1; v[idx] += (-1)^m
            iszero(v) || push!(cols, v)
        end
    end
    unique!(cols)
    return isempty(cols) ? zeros(Int, length(trees), 0) : reduce(hcat, cols)
end

"Indices of a maximal independent set of columns, exact rational elimination."
function independent_columns(M)
    R = Rational{BigInt}.(M); nr, nc = size(R); piv = Int[]; r = 1
    for c in 1:nc
        r > nr && break
        k = findfirst(!iszero, view(R, r:nr, c)); k === nothing && continue
        k += r - 1
        k != r && (R[[r, k], :] = R[[k, r], :])
        for i in (r + 1):nr
            iszero(R[i, c]) && continue
            f = R[i, c] / R[r, c]
            for j in c:nc
                iszero(R[r, j]) || (R[i, j] -= f * R[r, j])
            end
        end
        push!(piv, c); r += 1
    end
    return piv
end

# ---------------------------------------------------------------- free-tree functional (independent of BSeries)
function rooted_string(adj, v, parent)
    return "(" * join(sort!([rooted_string(adj, w, v) for w in adj[v] if w != parent])) * ")"
end

function bfs_dist(adj, s)
    d = fill(-1, length(adj)); d[s] = 0; queue = [s]
    while !isempty(queue)
        v = popfirst!(queue)
        for w in adj[v]
            d[w] < 0 && (d[w] = d[v] + 1; push!(queue, w))
        end
    end
    return d
end

"(canonical name, sign) of the free tree t + leaf at the root; sign 0 if superfluous."
function free_tree(ls)
    n = length(ls); adj = [Int[] for _ in 1:(n + 1)]          # vertex n+1 is the attached leaf (grad H)
    for i in 2:n
        par = findlast(j -> ls[j] == ls[i] - 1, 1:(i - 1))
        push!(adj[par], i); push!(adj[i], par)
    end
    push!(adj[1], n + 1); push!(adj[n + 1], 1)
    ecc = [maximum(bfs_dist(adj, v)) for v in 1:(n + 1)]
    centers = findall(==(minimum(ecc)), ecc)
    if length(centers) == 1
        v = centers[1]; name = rooted_string(adj, v, 0)
    else
        a, b = centers
        sa, sb = rooted_string(adj, a, b), rooted_string(adj, b, a)
        name = join(sort([sa, sb]), "|")
        sa == sb && return name, 0                             # superfluous: scalar vanishes identically
        v = sa < sb ? a : b
    end
    return name, isodd(bfs_dist(adj, v)[n + 1]) ? -1 : 1
end

"Integer matrix W (trees x non-superfluous free trees); energy preservation at this order <=> W'v = 0."
function free_tree_conditions(trees)
    names = String[]; entries = Tuple{Int, Int, Int}[]
    for (i, t) in enumerate(trees)
        name, sgn = free_tree(t)
        sgn == 0 && continue
        k = findfirst(==(name), names)
        k === nothing && (push!(names, name); k = length(names))
        push!(entries, (i, k, sgn))
    end
    W = zeros(Int, length(trees), length(names))
    for (i, k, s) in entries; W[i, k] = s; end
    return W
end

# ---------------------------------------------------------------- cached per-order data
struct OrderData
    trees::Vector{Vector{Int}}
    M::Matrix{Int}
    rankM::Int
    X::Any                         # independent columns of M
    QR::Any                        # BigFloat QR of X
    W::Matrix{Int}
end

function order_data(trees)
    M = bseries_basis(trees)
    piv = independent_columns(M)
    X = M[:, piv]
    F = isempty(piv) ? nothing : qr(BigFloat.(X))
    return OrderData(trees, M, length(piv), X, F, free_tree_conditions(trees))
end

function projection_distance(od::OrderData, v::Vector{BigFloat})
    od.QR === nothing && return norm(v)
    y = od.QR.Q' * v
    return norm(y[(od.rankM + 1):end])
end

function freetree_distance(od::OrderData, v::Vector{BigFloat})   # columns of W have disjoint support => orthogonal
    size(od.W, 2) == 0 && return big(0.0), big(0.0)
    r = od.W' * v
    return sqrt(sum(r[k]^2 / sum(abs2, od.W[:, k]) for k in eachindex(r))), maximum(abs, r)
end

"BSeries' own rank criterion on Float64 coefficients, bushes snapped with tolerance `tol`."
function native_tol_order(trees, v, tol)
    w = map(trees, v) do t, x
        length(t) > 1 && BSeries.is_bushy(t) && abs(x) < tol ? 0.0 : Float64(x)
    end
    return BSeries._is_energy_preserving(trees, w)
end

function native_tol_low(flow, tol)      # BSeries treats orders 1..4 in one block
    trees = reduce(vcat, [flow[n][1] for n in 1:4]); v = reduce(vcat, [flow[n][2] for n in 1:4])
    return native_tol_order(trees, v, tol)
end

"Largest n such that orders 1..n all pass."
function leading_true(flags)
    k = findfirst(!, flags)
    return k === nothing ? length(flags) : k - 1
end

function ep_report(series, data::Dict{Int, OrderData}, tol)
    flow = flow_by_order(series); nmax = maximum(keys(flow))
    proj = BigFloat[]; free = BigFloat[]; freemax = BigFloat[]; native = Bool[]
    low = native_tol_low(flow, tol)
    for n in 1:nmax
        trees, v = flow[n]
        od = data[n]; @assert od.trees == trees
        push!(proj, projection_distance(od, v))
        d, m = freetree_distance(od, v); push!(free, d); push!(freemax, m)
        # for n < 5 the native routine only gives a verdict on the block 1..4 ; also try the block restricted to <= n
        if n <= 4
            tr = reduce(vcat, [flow[k][1] for k in 1:n]); vv = reduce(vcat, [flow[k][2] for k in 1:n])
            push!(native, low ? true : (n <= 2 ? (n == 1 || abs(flow[2][2][1]) < tol) : native_tol_order(tr, vv, tol)))
        else
            push!(native, native_tol_order(trees, v, tol))
        end
    end
    return (; proj, free, freemax, native,
            q_native_tol = leading_true(native),
            q_projection = leading_true(proj .< tol),
            q_freetree = leading_true(freemax .< tol))
end

function classical_defects(series)
    ex = ExactSolution{BigFloat}(); d = Dict{Int, BigFloat}()
    for (t, c) in series
        o = order(t); d[o] = max(get(d, o, big(0.0)), abs(c - ex[t]))
    end
    return [d[o] for o in 1:maximum(keys(d))]
end
