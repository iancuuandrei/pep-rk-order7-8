# Independent Julia cross-check of results/PEP_Champions_OrdinaryDiffEq.jl
# Run:  $env:JULIA_DEPOT_PATH="D:\julia-depot"; $env:TMP=$env:TEMP="D:\tmp"
#       D:\julia\julia-1.11.9\bin\julia.exe --startup-file=no --project=D:\pep-rk-arena\julia_verify run_crosscheck.jl
using BSeries, RootedTrees, LinearAlgebra, SHA, Pkg, Printf, JSON3
import SciMLBase
using DiffEqBase, OrdinaryDiffEqExplicitRK

const CHAMPIONS = normpath(joinpath(@__DIR__, "..", "results", "PEP_Champions_OrdinaryDiffEq.jl"))
setprecision(BigFloat, 256)
include(CHAMPIONS)                       # loaded byte-for-byte as exported
include(joinpath(@__DIR__, "ep_check.jl"))

const TOL = big"1e-25"                   # requested tolerance for the certified (high precision) tables
const TOL_PUB = big"1e-10"               # published tables are only given to 15-17 digits
const NMAX = 9                           # one order beyond q = 8, so that "exactly q" is tested, not just ">= q"

f64(x) = Float64(x)
attempt(f) = try f() catch e; string(nameof(typeof(e))) end

names_ = [Symbol(m.captures[1]) for m in eachmatch(r"^function (construct_PEP_\w+)"m, read(CHAMPIONS, String))]
spq(n) = Tuple(parse.(Int, match(r"construct_PEP_(\d+)_(\d+)_(\d+)", String(n)).captures))
println(length(names_), " constructors, ", length(unique(spq.(names_))), " (s,p,q) families")

# ------------------------------------------------------------------ 0. validate BSeries' basis, orders 1..9
data = Dict{Int, OrderData}()
let s = bseries(RungeKuttaMethod(BigFloat[0 0; 1 0], BigFloat[1, 1] / 2), NMAX)
    for (n, (trees, _)) in flow_by_order(s); data[n] = order_data(trees); end
end
basis_report = map(1:NMAX) do n
    od = data[n]
    r = (; order = n, rooted_trees = length(od.trees), bseries_basis_rank = od.rankM,
         ep_conditions_freetree = size(od.W, 2),
         basis_satisfies_freetree_conditions = iszero(od.W' * od.M),
         dimensions_complementary = od.rankM + size(od.W, 2) == length(od.trees))
    println(r); r
end

# ------------------------------------------------------------------ 1. B-series checks
function check_method(rk, p, q; tol, nmax = NMAX)
    s8 = bseries(rk, 8)
    defects = classical_defects(bseries(rk, nmax))
    ep = ep_report(bseries(rk, nmax), data, tol)
    rk64 = RungeKuttaMethod(Float64.(rk.A), Float64.(rk.b))
    p_found = order_of_accuracy(s8; atol = tol)
    ok = p_found == p && ep.q_native_tol == ep.q_projection == ep.q_freetree == q
    return (; p_claimed = p, p_bseries = p_found, q_claimed = q,
            q_bseries_algorithm_with_tol = ep.q_native_tol,
            q_projection_on_bseries_basis = ep.q_projection,
            q_freetree_independent = ep.q_freetree,
            native_raw_BigFloat_is_ep_at_q = attempt(() -> is_energy_preserving(rk, q)),
            native_raw_Float64_is_ep_at_q = attempt(() -> is_energy_preserving(rk64, q)),
            native_raw_Float64_energy_preserving_order = attempt(() -> energy_preserving_order(rk64, 8)),
            classical_defect_max_up_to_p = f64(maximum(defects[1:p])),
            classical_defect_at_p_plus_1 = f64(defects[p + 1]),
            ep_residual_max_up_to_q = f64(maximum(ep.proj[1:q])),
            ep_residual_at_q_plus_1 = q < nmax ? f64(ep.proj[q + 1]) : nothing,
            ep_projection_residual_by_order = f64.(ep.proj),
            ep_freetree_residual_by_order = f64.(ep.free),
            native_tol_verdict_by_order = ep.native,
            projection_vs_freetree_max_diff = f64(maximum(abs.(ep.proj .- ep.free))),
            passed = ok)
end

champions = Dict{String, Any}[]
for n in names_
    ctor = getfield(Main, n); s, p, q = spq(n)
    tab = ctor(BigFloat); t64 = ctor(Float64); t32 = ctor(Float32)
    A, b, c = tab.A, tab.α, tab.c
    rk = RungeKuttaMethod(A, b)
    struct_ok = size(A) == (s, s) && length(b) == length(c) == s == tab.stages && tab.order == p &&
        all(iszero, UpperTriangular(A)) && eltype(A) == BigFloat && eltype(t64.A) == Float64 && eltype(t32.A) == Float32 &&
        ctor().A == t64.A
    r = check_method(rk, p, q; tol = TOL)
    d = Dict{String, Any}(String(k) => v for (k, v) in pairs(r))
    d["constructor"] = String(n); d["s"] = s
    d["structure_ok"] = struct_ok
    d["max_abs_c_minus_rowsum_A"] = f64(maximum(abs, c - vec(sum(A, dims = 2))))
    d["float64_branch_equals_rounded_bigfloat"] = Float64.(A) == t64.A && Float64.(b) == t64.α && Float64.(c) == t64.c
    d["abs_sum_b_minus_1"] = f64(abs(sum(b) - 1))
    # negative control: 1e-6 perturbation of one coefficient must be detected
    A2 = copy(A); A2[s, 1] += big"1e-6"
    ep2 = ep_report(bseries(RungeKuttaMethod(A2, b), NMAX), data, TOL)
    d["mutant_A_s1_plus_1e-6_q"] = Dict("bseries_algorithm" => ep2.q_native_tol, "projection" => ep2.q_projection, "freetree" => ep2.q_freetree)
    d["mutant_detected"] = max(ep2.q_native_tol, ep2.q_projection, ep2.q_freetree) < q
    d["passed"] = r.passed && struct_ok && d["mutant_detected"]
    push!(champions, d)
    @printf("%-28s p=%d q: native_tol=%d proj=%d free=%d | raw f64=%s big=%s | EP res<=q %.1e, q+1 %.1e | p-def %.1e / %.1e | mutant q=%d | %s\n",
            n, r.p_bseries, r.q_bseries_algorithm_with_tol, r.q_projection_on_bseries_basis, r.q_freetree_independent,
            r.native_raw_Float64_is_ep_at_q, r.native_raw_BigFloat_is_ep_at_q, r.ep_residual_max_up_to_q,
            r.ep_residual_at_q_plus_1, r.classical_defect_max_up_to_p, r.classical_defect_at_p_plus_1,
            ep2.q_projection, d["passed"] ? "PASS" : "FAIL")
end

# ------------------------------------------------------------------ 2. calibration on published methods
pubjson = JSON3.read(read(joinpath(@__DIR__, "published_methods.json"), String))
torat(x) = (y = split(x, "/"); length(y) == 2 ? parse(BigInt, y[1]) // parse(BigInt, y[2]) : parse(BigInt, x) // big(1))
calibration = Dict{String, Any}[]
for (key, m) in pairs(pubjson)
    s = m.s; exact = m.exact
    if exact
        Ar = [torat(m.A[i][j]) for i in 1:s, j in 1:s]; br = torat.(collect(m.b))
        A, b = BigFloat.(Ar), BigFloat.(br)
    else
        A = [parse(BigFloat, m.A[i][j]) for i in 1:s, j in 1:s]; b = parse.(BigFloat, collect(m.b))
    end
    r = check_method(RungeKuttaMethod(A, b), m.p, m.q; tol = exact ? TOL : TOL_PUB)
    d = Dict{String, Any}(String(k) => v for (k, v) in pairs(r)); d["name"] = String(key); d["source"] = m.source
    d["tolerance"] = exact ? "1e-25" : "1e-10"
    # completely unmodified BSeries.jl on exact rationals
    d["native_unmodified_rational_energy_preserving_order"] = exact ?
        attempt(() -> energy_preserving_order(RungeKuttaMethod(Rational{Int128}.(Ar), Rational{Int128}.(br)), 8)) : nothing
    push!(calibration, d)
    @printf("%-12s claimed p=%d q=%d | p=%d native_tol=%d proj=%d free=%d native_rational=%s | res<=q %.1e, q+1 %.1e | %s\n", key, m.p, m.q,
            r.p_bseries, r.q_bseries_algorithm_with_tol, r.q_projection_on_bseries_basis, r.q_freetree_independent,
            d["native_unmodified_rational_energy_preserving_order"], r.ep_residual_max_up_to_q, r.ep_residual_at_q_plus_1, r.passed ? "PASS" : "FAIL")
end

# ------------------------------------------------------------------ 3. OrdinaryDiffEqExplicitRK integration
# H(q1,q2,p1,p2) = (q1^2+p1^2+q2^2+p2^2)/2 + (q1 p2 - q2 p1)^2/4 + q1^2 p1/3 + q1 q2 p2/5 + sin(q1 p1 + q2)/2
function ham(u)
    T = eltype(u); q1, q2, p1, p2 = u; L = q1 * p2 - q2 * p1
    return (q1^2 + p1^2 + q2^2 + p2^2) / 2 + L^2 / 4 + q1^2 * p1 / 3 + q1 * q2 * p2 / 5 + sin(q1 * p1 + q2) / 2
end
function rhs(u, _, t)
    q1, q2, p1, p2 = u; L = q1 * p2 - q2 * p1; cs = cos(q1 * p1 + q2)
    Hq1 = q1 + L * p2 / 2 + 2 * q1 * p1 / 3 + q2 * p2 / 5 + cs * p1 / 2
    Hq2 = q2 - L * p1 / 2 + q1 * p2 / 5 + cs / 2
    Hp1 = p1 - L * q2 / 2 + q1^2 / 3 + cs * q1 / 2
    Hp2 = p2 + L * q1 / 2 + q1 * q2 / 5
    return [Hp1, Hp2, -Hq1, -Hq2]
end
rhs!(du, u, p, t) = (du .= rhs(u, p, t); nothing)
u0(T) = T.([big"0.6", big"-0.4", big"0.5", big"0.3"])

# the right-hand side really is J*grad(H): 256-bit central differences
gradcheck = let u = u0(BigFloat), e = big"1e-25"
    g = [(v = copy(u); w = copy(u); v[i] += e; w[i] -= e; (ham(v) - ham(w)) / 2e) for i in 1:4]
    f64(maximum(abs, rhs(u, nothing, 0) - [g[3], g[4], -g[1], -g[2]]))
end
println("max |f - J grad H| (finite differences) = ", gradcheck)

function run_solver(tab, T, n; inplace = false)
    prob = inplace ? ODEProblem(rhs!, u0(T), (zero(T), one(T))) : ODEProblem(rhs, u0(T), (zero(T), one(T)))
    sol = solve(prob, ExplicitRK(tableau = tab), dt = one(T) / n, adaptive = false)
    return (; u = sol.u[end], err = abs(ham(sol.u[end]) - ham(u0(T))), steps = length(sol.t) - 1,
            ok = SciMLBase.successful_retcode(sol) && sol.t[end] == one(T))
end

function handwritten(tab, T, n)          # textbook RK loop to confirm the package applies our tableau
    u = u0(T); h = one(T) / n; s = tab.stages
    for _ in 1:n
        k = Vector{Vector{T}}(undef, s)
        for i in 1:s
            y = copy(u); for j in 1:(i - 1); y .+= h * tab.A[i, j] .* k[j]; end
            k[i] = rhs(y, nothing, 0)
        end
        for i in 1:s; u = u .+ h * tab.α[i] .* k[i]; end
    end
    return u
end

flagships = [:construct_PEP_6_2_7, :construct_PEP_8_4_7, :construct_PEP_8_2_8, :construct_PEP_10_4_8, :construct_PEP_11_4_8]
slopes(e) = [f64(log2(e[i] / e[i + 1])) for i in 1:(length(e) - 1)]
NS = [16, 32, 64, 128]; NS64 = [2, 4, 8, 16, 32, 64]
integration = Dict{String, Any}[]
for n in names_
    ctor = getfield(Main, n); s, p, q = spq(n)
    tab = ctor(BigFloat)
    R = [run_solver(tab, BigFloat, k) for k in NS]
    e = [r.err for r in R]
    du = [norm(R[i].u - R[i + 1].u) for i in 1:(length(R) - 1)]
    eoc = slopes(e)
    hand = f64(maximum(abs, handwritten(tab, BigFloat, 16) - R[1].u))
    iip = f64(maximum(abs, run_solver(tab, BigFloat, 16; inplace = true).u - R[1].u))
    # Float64: same solver, same step sizes, compare with the BigFloat energy errors
    t64 = ctor(Float64)
    R64 = [run_solver(t64, Float64, k) for k in NS64]
    eb = [f64(run_solver(tab, BigFloat, k).err) for k in NS64]
    f64dev = maximum(abs(R64[i].err - eb[i]) for i in eachindex(NS64))
    flag = n in flagships
    ok = all(r.ok for r in R) && all(r.ok for r in R64) && [r.steps for r in R] == NS &&
        abs(eoc[end] - q) < 0.25 && hand < 1e-65 && iip < 1e-65 && f64dev < 5e-15
    push!(integration, Dict{String, Any}("constructor" => String(n), "flagship" => flag, "q" => q, "p" => p,
        "n_steps" => NS, "energy_errors_BigFloat" => f64.(e), "energy_eoc_BigFloat" => eoc,
        "state_self_convergence_eoc" => slopes(du), "max_diff_vs_handwritten_rk" => hand,
        "max_diff_inplace_vs_outofplace" => iip, "n_steps_Float64" => NS64,
        "energy_errors_Float64" => [r.err for r in R64], "energy_errors_BigFloat_same_steps" => eb,
        "max_abs_dev_Float64_vs_BigFloat_energy_error" => f64dev, "passed" => ok))
    @printf("%s %-28s q=%d energy EOC %s | state EOC %s | err %.1e..%.1e | hand %.0e iip %.0e f64dev %.0e | %s\n", flag ? "*" : " ", n, q,
            join([@sprintf("%.3f", x) for x in eoc], " "), join([@sprintf("%.2f", x) for x in slopes(du)], " "),
            e[1], e[end], hand, iip, f64dev, ok ? "PASS" : "FAIL")
end

# usability probes of the documented call
probe_adaptive = attempt(() -> (solve(ODEProblem(rhs, u0(Float64), (0.0, 1.0)), ExplicitRK(tableau = construct_PEP_8_4_7())); "ran"))
probe_header = isdefined(Main, :construct_PEP_8_4_7_maxstab)
println("solve without adaptive=false: ", probe_adaptive, " | header example constructor exists: ", probe_header)

# ------------------------------------------------------------------ 4. lock + output
lockfile = normpath(joinpath(@__DIR__, "..", "referee", "LOCK.sha256"))
lock = JSON3.read(read(lockfile, String))
lock_ok = Dict(String(k) => bytes2hex(open(sha256, joinpath(dirname(lockfile), String(k)))) == v for (k, v) in pairs(lock))
versions = Dict(d.name => string(d.version) for d in values(Pkg.dependencies()) if d.is_direct_dep)
summary = Dict("constructors" => length(names_), "families" => length(unique(spq.(names_))),
    "bseries_passed" => count(d["passed"] for d in champions), "calibration_passed" => count(d["passed"] for d in calibration),
    "calibration_total" => length(calibration),
    "integration_passed" => count(d["passed"] for d in integration),
    "flagship_integration_passed" => count(d["passed"] for d in integration if d["flagship"]), "flagships" => length(flagships),
    "basis_validated_orders_1_to_9" => all(r.basis_satisfies_freetree_conditions && r.dimensions_complementary for r in basis_report),
    "referee_lock_intact" => all(values(lock_ok)))
out = Dict("julia_version" => string(VERSION), "package_versions" => versions, "precision_bits" => precision(BigFloat),
    "champions_file" => CHAMPIONS, "champions_file_sha256" => bytes2hex(open(sha256, CHAMPIONS)), "champions_file_modified" => false,
    "tolerance" => "1e-25", "max_order_checked" => NMAX, "summary" => summary, "bseries_basis_validation" => basis_report,
    "champions" => champions, "calibration" => calibration, "integration_nonseparable_4d" => integration,
    "rhs_vs_J_gradH_max_diff" => gradcheck,
    "usability_probes" => Dict("solve_without_adaptive_false" => probe_adaptive, "header_example_constructor_PEP_8_4_7_maxstab_exists" => probe_header),
    "referee_lock" => lock_ok)
open(joinpath(@__DIR__, "julia_crosscheck.json"), "w") do io; JSON3.pretty(io, out; allow_inf = true); end
println(summary)
