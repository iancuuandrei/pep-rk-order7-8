# Fills the <<...>> table placeholders of JULIA_CROSSCHECK_REPORT.md from julia_crosscheck.json
using JSON3, Printf
d = JSON3.read(read(joinpath(@__DIR__, "julia_crosscheck.json"), String); allow_inf = true)
e(x) = @sprintf("%.1e", x)
yn(x) = x ? "yes" : "no"
champ = ["| Constructor | p | q (BSeries routine / basis distance / free tree) | EP residual, orders <= q | EP residual, order q+1 | Order-condition defect <= p | at p+1 | Pass |",
         "|---|---|---|---|---|---|---|---|"]
for c in d.champions
    push!(champ, "| `$(c.constructor)` | $(c.p_bseries) | $(c.q_bseries_algorithm_with_tol) / $(c.q_projection_on_bseries_basis) / $(c.q_freetree_independent) | $(e(c.ep_residual_max_up_to_q)) | $(e(c.ep_residual_at_q_plus_1)) | $(e(c.classical_defect_max_up_to_p)) | $(e(c.classical_defect_at_p_plus_1)) | $(yn(c.passed)) |")
end
cal = ["| Method | Claimed p, q | p | q (BSeries routine / basis distance / free tree) | q, unmodified BSeries.jl on rationals | EP residual <= q | at q+1 | All checks agree |",
       "|---|---|---|---|---|---|---|---|"]
for c in d.calibration
    r = c.native_unmodified_rational_energy_preserving_order
    push!(cal, "| $(c.name) | $(c.p_claimed), $(c.q_claimed) | $(c.p_bseries) | $(c.q_bseries_algorithm_with_tol) / $(c.q_projection_on_bseries_basis) / $(c.q_freetree_independent) | $(r === nothing ? "n/a (decimal table)" : r) | $(e(c.ep_residual_max_up_to_q)) | $(e(c.ep_residual_at_q_plus_1)) | $(yn(c.passed)) |")
end
int = ["| Constructor | q | Energy slopes | State slopes (p) | Energy error, 16 to 128 steps | Pass |", "|---|---|---|---|---|---|"]
for c in d.integration_nonseparable_4d
    push!(int, "| `$(c.constructor)`$(c.flagship ? " *" : "") | $(c.q) | $(join([@sprintf("%.3f", x) for x in c.energy_eoc_BigFloat], ", ")) | $(join([@sprintf("%.2f", x) for x in c.state_self_convergence_eoc], ", ")) ($(c.p)) | $(e(c.energy_errors_BigFloat[1])) to $(e(c.energy_errors_BigFloat[end])) | $(yn(c.passed)) |")
end
f = joinpath(@__DIR__, "JULIA_CROSSCHECK_REPORT.md")
s = read(f, String)
for (k, t) in ("<<CHAMPIONS>>" => champ, "<<CALIBRATION>>" => cal, "<<INTEGRATION>>" => int); global s = replace(s, k => join(t, "\n")); end
write(f, s)
