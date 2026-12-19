# Demo: closest point on a circle, by Listing 1 as printed and as corrected,
# and boundary point search by Listing 2 as printed and as corrected.
# Run: julia --project=. demo.jl

include("src/Listings.jl")
using .Listings, IntervalArithmetic

# Circle of radius 1 centred at (3, 0); query point x = (0, 0).
# True closest point (2, 0); true minimum of |y - x|^2 is 4.
x = (0.0, 0.0)
g(Y) = (Y[1] - x[1])^2 + (Y[2] - x[2])^2

# Two inclusion functions of the same f:
F_tight(Y)    = (Y[1] - 3)^2 + Y[2]^2 - 1                  # centred form
F_expanded(Y) = Y[1] * Y[1] - 6 * Y[1] + Y[2] * Y[2] + 8    # expanded polynomial

tol = 1e-3
A = accept_width(tol)
domains = [("D1 = [-5,5]^2", [interval(-5.0, 5.0), interval(-5.0, 5.0)]),
           ("D2 = [-4.7,5.3]x[-5.1,4.9]", [interval(-4.7, 5.3), interval(-5.1, 4.9)])]

report(res) = isempty(res) ? "EMPTY (minimiser pruned)" :
              string("lower bound of min = ", round(minimum(first, res); digits = 5))

println("MINIMIZE, min |y - x|^2 s.t. f(y) = 0, true value 4, tolerance $tol")
for (dname, X) in domains, (fname, F) in (("tight", F_tight), ("expanded", F_expanded))
    G = equality_constraint(F)
    rp, ip = minimize_printed(g, G, A, X)
    rc, ic = minimize_corrected(g, G, A, X; E = corner_sign_change(F))
    rn, in_ = minimize_corrected(g, G, A, X)               # no existence test, no UB pruning
    println(rpad("$dname, $fname:", 38),
            "printed: ", rpad(report(rp), 30),
            "  corrected: ", rpad(report(rc), 30),
            "  corrected, no UB: ", report(rn))
end

println()
println("SOLVE, boxes covering f(y) = 0 inside [0,5]x[-2,2], tolerance 1e-2")
X = [interval(0.0, 5.0), interval(-2.0, 2.0)]
G = equality_constraint(F_tight)
A2 = accept_width(1e-2)
rp, ip, okp = solve_printed(G, A2, X; maxiter = 10^5)
rc, ic, okc = solve_corrected(G, A2, X)
println("printed:   ", length(rp), " boxes accepted, ",
        okp ? "terminated" : "did not terminate within $ip iterations")
println("corrected: ", length(rc), " boxes accepted, ",
        okc ? "terminated after $ic iterations" : "did not terminate")
cov = all(any(all(in_interval(p[k], Y[k]) for k in 1:2) for Y in rc)
          for p in ((3 + cos(t), sin(t)) for t in range(0, 2pi; length = 1000)))
println("corrected boxes cover 1000 sampled points of the circle: ", cov)
