# Minimal implementations of Listings 1 and 2 of
#   T. Huang, "Geometric Queries on Closed Implicit Surfaces for Walk on Stars",
#   SIGGRAPH Asia 2025 Technical Communications, doi:10.1145/3757376.3771378,
# as printed and corrected. See README.md.

module Listings

using IntervalArithmetic

export Tri, NEGATIVE, POSITIVE, UNKNOWN, equality_constraint,
       minimize_printed, minimize_corrected, solve_printed, solve_corrected,
       corner_sign_change, accept_width

# Three-valued result of a constraint inclusion function on a box.
@enum Tri NEGATIVE POSITIVE UNKNOWN

const Box = Vector{Interval{Float64}}

# Inclusion function of the constraint f = 0 from an inclusion function F of f.
#   negative: 0 is not in F(Y), so no point of Y satisfies f = 0;
#   positive: F(Y) = [0, 0], so every point of Y satisfies f = 0;
#   unknown:  otherwise. An inclusion function can only say "undecided" here:
#             an unknown box need not contain any point with f = 0.
function equality_constraint(F)
    return Y -> begin
        v = F(Y)
        !in_interval(0.0, v) && return NEGATIVE
        (isthin(v) && inf(v) == 0.0) && return POSITIVE
        return UNKNOWN
    end
end

# Acceptance test: every side of the box is shorter than tol.
accept_width(tol) = Y -> maximum(diam, Y) < tol

# Split a box at its midpoint into 2^d boxes.
function subdivide(Y::Box)
    halves = [(interval(inf(y), mid(y)), interval(mid(y), sup(y))) for y in Y]
    return [collect(c) for c in Iterators.product(halves...)][:]
end

# Existence test for f = 0 on a box, by the intermediate value theorem:
# one corner with certified f < 0 and one with certified f > 0 imply a zero in the box.
function corner_sign_change(F)
    return Y -> begin
        neg = pos = false
        for c in Iterators.product(((inf(y), sup(y)) for y in Y)...)
            v = F([interval(x) for x in c])
            neg |= sup(v) < 0.0
            pos |= inf(v) > 0.0
        end
        neg && pos
    end
end

# Minimal priority queue keyed by the lower bound (fine for a small demo).
function pq_insert!(L, a, Y)
    i = searchsortedfirst(L, (a, Y); by = first)
    insert!(L, i, (a, Y))
end

# Listing 1 exactly as printed: UB is updated from every box that is not negative.
function minimize_printed(g, G, A, X::Box; maxiter = 10^7)
    L = Tuple{Float64,Box}[(inf(g(X)), X)]
    UB = Inf
    results = Tuple{Float64,Box}[]
    it = 0
    while !isempty(L)
        (it += 1) > maxiter && error("maxiter")
        aY, Y = popfirst!(L)                       # best candidate
        if A(Y)
            push!(results, (aY, Y))                # accept Y
        else
            for Yi in subdivide(Y)
                G(Yi) == NEGATIVE && continue      # prune constraint-violating boxes
                ai, bi = inf(g(Yi)), sup(g(Yi))
                ai > UB && continue                # prune suboptimal boxes
                pq_insert!(L, ai, Yi)
                UB = min(UB, bi)                   # printed: also for unknown boxes
            end
        end
    end
    return results, it
end

# Corrected Listing 1: UB is updated only from boxes that provably contain a feasible
# point (G = positive, or an existence test E succeeds). Without such a test, set
# E = Y -> false: no pruning by UB, still correct. With stop_at_first = true the search
# returns as soon as the box with the smallest lower bound is accepted; its lower bound
# is then a certified lower bound of the constrained minimum.
function minimize_corrected(g, G, A, X::Box; E = Y -> false, stop_at_first = true,
                            maxiter = 10^7)
    L = Tuple{Float64,Box}[(inf(g(X)), X)]
    UB = Inf
    results = Tuple{Float64,Box}[]
    it = 0
    while !isempty(L)
        (it += 1) > maxiter && error("maxiter")
        aY, Y = popfirst!(L)
        aY > UB && continue                        # UB may have dropped since insertion
        if A(Y)
            push!(results, (aY, Y))
            stop_at_first && break
        else
            for Yi in subdivide(Y)
                c = G(Yi)
                c == NEGATIVE && continue
                ai, bi = inf(g(Yi)), sup(g(Yi))
                ai > UB && continue
                pq_insert!(L, ai, Yi)
                if c == POSITIVE || E(Yi)          # corrected: certified feasible only
                    UB = min(UB, bi)
                end
            end
        end
    end
    return results, it
end

# Listing 2 exactly as printed: only positive boxes are accepted.
function solve_printed(G, A, X::Box; maxiter = 10^5)
    L = Box[X]
    results = Box[]
    it = 0
    while !isempty(L)
        (it += 1) > maxiter && return results, it, false   # did not terminate
        Y = pop!(L)
        c = G(Y)
        if c == POSITIVE && A(Y)
            push!(results, Y)
        elseif c == UNKNOWN
            append!(L, subdivide(Y))
        end
    end
    return results, it, true
end

# Corrected Listing 2 (as in Snyder 1992): a box that is not negative and passes the
# acceptance test is accepted; it may contain a solution.
function solve_corrected(G, A, X::Box; maxiter = 10^7)
    L = Box[X]
    results = Box[]
    it = 0
    while !isempty(L)
        (it += 1) > maxiter && return results, it, false
        Y = pop!(L)
        c = G(Y)
        c == NEGATIVE && continue
        if A(Y)
            push!(results, Y)
        else
            append!(L, subdivide(Y))
        end
    end
    return results, it, true
end

end # module
