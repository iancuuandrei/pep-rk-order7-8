# Probe: what does BSeries.jl's UNMODIFIED energy check do, out of the box, for different number types?
# No GenericLinearAlgebra loaded here on purpose.
using BSeries, RootedTrees, LinearAlgebra
include(normpath(joinpath(@__DIR__, "..", "results", "PEP_Champions_OrdinaryDiffEq.jl")))

function attempt(f)
    try
        return string(f())
    catch e
        return string(typeof(e), ": ", first(sprint(showerror, e), 160))
    end
end

A425(T) = T[0 0 0 0; T(1)/10 0 0 0; -T(35816)/35721 T(56795)/35721 0 0;
            T(11994761)/5328000 -T(11002961)/4420800 T(215846127)/181744000 0]
b425(T) = T[-T(17)/222, T(6250)/15657, T(5250987)/10382126, T(4000)/23307]

for T in (Rational{Int64}, Rational{Int128}, Rational{BigInt}, Float64, BigFloat)
    println("PEP(4,2,5) ", rpad(T, 18), " energy_preserving_order(rk,8) = ",
            attempt(() -> energy_preserving_order(RungeKuttaMethod(A425(T), b425(T)), 8)))
    for q in (4, 5, 6)
        println("     is_energy_preserving(rk,$q) = ",
                attempt(() -> is_energy_preserving(RungeKuttaMethod(A425(T), b425(T)), q)))
    end
end

for T in (Float64, BigFloat)
    tab = construct_PEP_8_4_7(T)
    rk = RungeKuttaMethod(tab.A, tab.α)
    println("PEP(8,4,7) ", T, " energy_preserving_order(rk,8) = ", attempt(() -> energy_preserving_order(rk, 8)))
    m = modified_equation(bseries(rk, 4))
    println("   order-2 bush coefficient (native code requires == 0 exactly): ", m[rootedtree([1, 2])])
end
println("rank(BigFloat matrix): ", attempt(() -> rank(BigFloat[1 2; 3 4])))

tab = construct_PEP_12_6_8(BigFloat)
rk = RungeKuttaMethod(tab.A, tab.α)
for o in (6, 8, 9)
    t = @elapsed s = bseries(rk, o)
    t2 = @elapsed modified_equation(s)
    println("order $o: bseries $(round(t; digits=2)) s, modified_equation $(round(t2; digits=2)) s, ntrees=$(length(s))")
end
