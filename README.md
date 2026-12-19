# Errata: Listings 1 and 2 of "Geometric Queries on Closed Implicit Surfaces for Walk on Stars"

These errata are published by the author of the paper; they are not an official correction by the publisher. They concern

> Tianyu Huang. 2025. *Geometric Queries on Closed Implicit Surfaces for Walk on Stars.* SIGGRAPH Asia 2025 Technical Communications. doi:[10.1145/3757376.3771378](https://doi.org/10.1145/3757376.3771378), arXiv:[2510.07275](https://arxiv.org/abs/2510.07275).

Listings 1 (MINIMIZE) and 2 (SOLVE) in Section 2 have two errors as printed:
- Listing 1 can discard the true minimiser.
- Listing 2 never accepts a box for an equality constraint.

This repository gives corrected pseudocode and a minimal Julia implementation that shows both errors and the fix on a small example.

## What is wrong

Section 2 defines three values for the constraint inclusion function □G on a box Y:
- *positive*: G holds at every point of Y;
- *negative*: G fails at every point of Y;
- *unknown*: both kinds of point exist in Y.

An inclusion function can prove *negative*, for example when 0 ∉ □f(Y) for G: f = 0. It cannot in general prove that a satisfying point exists. In practice, *unknown* therefore means *undecided*, and an undecided box may contain no feasible point. With this reading, both listings are wrong.

**Listing 1, line `UB ← min(UB, b_i)`.**
- As printed, this line runs for every box that is not negative, including undecided ones.
- If such a box holds no feasible point, its upper bound b_i can be smaller than the true constrained minimum.
- `UB` then drops below the minimum, and the boxes that contain the minimiser are pruned by `a_i > UB`.
- The result is an empty or wrong set of boxes.
- In Walk on Stars this is the unsafe direction. A missed closest point or silhouette point gives a radius that is too large, or no radius at all.

**Listing 2, line `if □G(Y) = positive ∧ □A(Y) = true`.**
- For an equality constraint such as f = 0, a box is essentially never *positive*.
- So no box is accepted, and undecided boxes keep being subdivided.

The listings are correct only if *unknown* is read literally as "a feasible point exists in Y". The fix below makes them correct with the inclusion functions one can actually build.

## Corrected pseudocode

```python
def MINIMIZE( □g, □G, □A, X, □E=None ):
    # □E(Y) = true only if Y provably contains a feasible point
    # (existence test; may be omitted, see notes)
    L ← PriorityQueue({X})
    UB ← +∞                         # upper bound of the constrained minimum
    results ← ∅
    while L ≠ ∅:
        Y ← L.pop_min_lower_bound()
        if lower_bound(Y) > UB:
            continue                # UB may have dropped since Y was inserted
        if □A(Y) = true:
            results ← results ∪ {Y}
            # optional: stop here; lower_bound(Y) is a certified lower bound
            # of the minimum
        else:
            for Y_i in subdivide(Y):
                c ← □G(Y_i)
                if c = negative:
                    continue        # prune constraint-violating boxes
                [a_i, b_i] ← □g(Y_i)
                if a_i > UB:
                    continue        # prune suboptimal boxes
                L.insert(Y_i, priority=a_i)
                if c = positive or (□E ≠ None and □E(Y_i) = true):
                    UB ← min(UB, b_i)   # only boxes proven to contain a feasible point
    return results
```

```python
def SOLVE( □G, □A, X ):
    L ← {X}, results ← ∅
    while L ≠ ∅:
        Y ← remove(L)
        if □G(Y) = negative:
            continue                # no solution in Y
        if □A(Y) = true:
            results ← results ∪ {Y} # fine box that may contain a solution
        else:
            L ← L ∪ subdivide(Y)
    return results
```

### Notes

- **Existence tests.**
  - For a single equality f = 0, a certified sign change of f between two corners of Y proves a zero in Y, by the intermediate value theorem.
  - For the systems in the paper, such as the silhouette query (Eq. 3) with f = 0 and ∇f · (z − x) = 0, an interval Newton or Krawczyk test can prove a solution.
  - Without any existence test, leave □E out. The search stays correct, and only the pruning by `UB` is lost.
- **Best-first stopping.** Boxes are popped in order of their lower bound. So the lower bound of the first accepted box is a certified lower bound of the constrained minimum.
  - This is what Walk on Stars needs: a radius that is never too large.
  - Collecting further boxes is only needed when all near-minimal solutions are wanted.
- **SOLVE.** Accepted boxes may contain a solution but need not. Point sampling on reflecting boundaries (Section 3.4) should treat them as candidates, as in Snyder 1992.

## Minimal Julia implementation

`src/Listings.jl` implements both listings as printed and as corrected with [IntervalArithmetic.jl](https://github.com/JuliaIntervals/IntervalArithmetic.jl) (version pinned in `Manifest.toml`). `demo.jl` runs two examples:
- **MINIMIZE:** the closest point on the circle (y₁ − 3)² + y₂² = 1 from x = (0, 0). The true minimum of |y − x|² is 4. Two inclusion functions of the same f are used: the centred form (y₁ − 3)² + y₂² − 1, and the expanded polynomial y₁·y₁ − 6y₁ + y₂·y₂ + 8. The expanded one overestimates ranges (the dependency problem), as many practical inclusion functions do.
- **SOLVE:** boxes covering the same circle.

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. demo.jl
```

Output (Julia 1.13.5, IntervalArithmetic.jl 1.0.15), also in `demo_output.txt`:

```
MINIMIZE, min |y - x|^2 s.t. f(y) = 0, true value 4, tolerance 0.001
D1 = [-5,5]^2, tight:                 printed: lower bound of min = 3.99805    corrected: lower bound of min = 3.99805    corrected, no UB: lower bound of min = 3.99805
D1 = [-5,5]^2, expanded:              printed: EMPTY (minimiser pruned)        corrected: lower bound of min = 3.99317    corrected, no UB: lower bound of min = 3.99317
D2 = [-4.7,5.3]x[-5.1,4.9], tight:    printed: lower bound of min = 3.99932    corrected: lower bound of min = 3.99932    corrected, no UB: lower bound of min = 3.99932
D2 = [-4.7,5.3]x[-5.1,4.9], expanded: printed: EMPTY (minimiser pruned)        corrected: lower bound of min = 3.99444    corrected, no UB: lower bound of min = 3.99444

SOLVE, boxes covering f(y) = 0 inside [0,5]x[-2,2], tolerance 1e-2
printed:   0 boxes accepted, did not terminate within 100001 iterations
corrected: 922 boxes accepted, terminated after 3677 iterations
corrected boxes cover 1000 sampled points of the circle: true
```

With the tight inclusion function, the printed listing happens to give the right answer. With the expanded one, it prunes the minimiser and returns nothing. The corrected listing returns a certified lower bound slightly below 4 in every case, with or without the existence test.

## Reference

John M. Snyder. 1992. Interval analysis for computer graphics. *SIGGRAPH '92*. doi:[10.1145/133994.134024](https://doi.org/10.1145/133994.134024)
