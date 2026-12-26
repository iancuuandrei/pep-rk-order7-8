# Diagnosis of every row that did not meet the pre-set criteria in run_crosscheck.jl.
# Adds a "diagnostics" key to julia_crosscheck.json; does not alter the recorded pass/fail flags.
using BSeries, RootedTrees, LinearAlgebra, JSON3, Printf
import SciMLBase
using DiffEqBase, OrdinaryDiffEqExplicitRK
include(normpath(joinpath(@__DIR__, "..", "results", "PEP_Champions_OrdinaryDiffEq.jl")))
include(joinpath(@__DIR__, "ep_check.jl"))
src = read(joinpath(@__DIR__, "run_crosscheck.jl"), String)
# reuse the exact ODE definitions of the main run
include_string(Main, src[first(findfirst("function ham(u)", src)):(first(findfirst("# the right-hand side really", src)) - 1)])

diag = Dict{String, Any}()

# A. Why does the Float64 rank criterion reject two published 6th-order tables?
pub = JSON3.read(read(joinpath(@__DIR__, "published_methods.json"), String))
A_rows = Dict{String, Any}[]
for key in ("PEP(5,2,6)", "PEP(6,3,6)", "PEP(7,4,6)", "PEP(7,5,6)")
    m = pub[Symbol(key)]; s = m.s
    A = [parse(BigFloat, m.A[i][j]) for i in 1:s, j in 1:s]; b = parse.(BigFloat, collect(m.b))
    flow = flow_by_order(bseries(RungeKuttaMethod(A, b), 7))
    for n in 4:7
        trees, v = n == 4 ? (reduce(vcat, [flow[k][1] for k in 1:4]), reduce(vcat, [flow[k][2] for k in 1:4])) : flow[n]
        w = [length(t) > 1 && BSeries.is_bushy(t) && abs(x) < 1e-10 ? 0.0 : Float64(x) for (t, x) in zip(trees, v)]
        M = Float64.(bseries_basis(trees)); Mv = [M w]
        sv = svdvals(Mv); r = rank(M)
        default_tol = minimum(size(Mv)) * eps() * sv[1]
        extra = length(sv) > r ? sv[r + 1] : 0.0
        row = Dict{String, Any}("method" => key, "order_block" => n == 4 ? "1-4" : string(n), "singular_value_beyond_rank_M" => extra,
            "default_rank_tolerance" => default_tol, "default_rank_says_ep" => rank(Mv) == r, "rank_atol_1e-10_says_ep" => rank(Mv; atol = 1e-10) == r)
        push!(A_rows, row)
        @printf("%s order %-3s extra sv %.2e  default tol %.2e  default verdict %-5s  atol=1e-10 verdict %s\n", key, row["order_block"], extra,
                default_tol, row["default_rank_says_ep"], row["rank_atol_1e-10_says_ep"])
    end
end
diag["published_float_tables_rank_tolerance"] = A_rows

# B. PEP(7,2,7)_clean : asymptotic energy slope with finer steps, signed errors
function signed_err(tab, n)
    T = BigFloat
    sol = solve(ODEProblem(rhs, u0(T), (zero(T), one(T))), ExplicitRK(tableau = tab), dt = one(T) / n, adaptive = false, save_everystep = false)
    return ham(sol.u[end]) - ham(u0(T))
end
B = Dict{String, Any}()
for f in (construct_PEP_7_2_7_clean, construct_PEP_12_6_8)
    ns = [16, 32, 64, 128, 256, 512, 1024, 2048, 4096]
    e = [signed_err(f(BigFloat), n) for n in ns]
    sl = [Float64(log2(abs(e[i] / e[i + 1]))) for i in 1:(length(e) - 1)]
    B[string(f)] = Dict("n_steps" => ns, "signed_energy_errors" => Float64.(e), "eoc" => sl)
    println(f); for i in eachindex(ns); @printf("   n=%5d  dH=% .4e  %s\n", ns[i], e[i], i == 1 ? "" : @sprintf("%.3f", sl[i - 1])); end
end
diag["fine_step_energy_eoc"] = B

path = joinpath(@__DIR__, "julia_crosscheck.json")
d = copy(JSON3.read(read(path, String); allow_inf = true)); d[:diagnostics] = diag
open(path, "w") do io; JSON3.pretty(io, d; allow_inf = true); end
