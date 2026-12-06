# Review of SurveyDataWeighting.jl: 6 December 2026

This is a sceptical review of SurveyDataWeighting.jl version 1.1.0, at commit `2292f04`. It was written by Claude (Opus 5.5) in a Claude Code session with Graham Stark.

All the test runs and timings below used Julia 1.13.4 with one thread. The probe scripts were temporary and are not part of the repository.

## Summary

The numbers are right. The weights match Creedy's published tables, the maths checks out, and all 186 tests pass. The problems are in the packaging around that core:

- it is heavy to load and slow to run;
- it rejects common kinds of input;
- every error is an `@assert`;
- the documentation describes a return value that the code doesn't produce.

Raking, the multiplicative or "entropy" distance function, is missing. It is easy to add, and the experiment in the [Entropy and raking](#entropy-and-raking) section suggests it should be one of the default recommendations.

## What checks out

### Matches Creedy's published weights

Creedy (2003), WP 03/17, works through a 20-person example. I ran it through the package and compared the results with his Table 4, which gives weights to 3 decimal places.

| Distance function | Largest difference from Table 4 |
|---|---|
| Case A | 0.00050 |
| Case B | 0.00044 |
| Bounded Deville–Särndal, limits 0.2–3 | 0.00050 |
| Bounded Deville–Särndal, limits 0.8–1.3 | 0.00050 |
| Bounded Deville–Särndal, limits 0.8–1.25 | 0.00107 |
| Chi-square | 0.00045 |

All but the last are within rounding. The 0.8–1.25 case is close to its bounds, which probably explains the slightly larger difference.

### The maths

I checked the Newton step and each distance function's g = F(u) and its derivative by hand: chi-square, bounded chi-square, Case A, Case B and the bounded Deville–Särndal ("logit") function. They are all correct, including the overflow-safe form of the logit function.

### Infeasible bounds fail as they should

Creedy says limits of 0.83 and 1.25 have no solution. Both bounded methods refuse them:

- bounded chi-square stops with "line search failed; targets may be infeasible…";
- bounded Deville–Särndal stops with "no convergence after 100 iterations".

### Repeated columns

I added a column equal to the sum of columns 1 and 2, with a matching target. Chi-square and Case B both still solved and gave the same weights.

### A gap in the tests

The test called "Reproduce the basic test case in Creedy…" only checks that the targets are hit. It doesn't check the weights against Creedy's. Adding Table 4 as expected values, with a tolerance of about 0.0011, would make it a real reproduction test.

## Problems

1. **Whole-number starting weights crash.** If `initial_weights` is a vector of `Int`, the call fails with `InexactError: Int64(2.753…)`. The cause is `new_weights = copy(initial_weights)`, which keeps the integer type. Design weights are often whole numbers.

2. **Views and other array types are rejected.** `do_reweighting` accepts any `AbstractArray`, but `compute_f_and_hessian` requires a `Matrix` and a `Vector`. Passing `view(data,:,:)` gives a `MethodError` from deep inside the code.

3. **Every error is an `@assert`.** This covers bad input, non-convergence and the final check that the targets were hit.
   - Julia's documentation warns that assertions may be turned off at some optimisation levels.
   - Callers can't tell infeasible limits apart from a bug.
   - Use `ArgumentError` for bad input, and a dedicated exception type (or a returned status) for non-convergence.

4. **The documentation contradicts the code on the return value.**
   - The docstring says `do_reweighting` returns a Dict with convergence information.
   - `docs/src/index.md` says it returns a NamedTuple.
   - It actually returns a bare `Vector` of weights.
   - The iteration count, λ and the final error are all thrown away. They are what you need when a weighting run looks odd.

5. **The tolerances can contradict each other.** `tol` controls when Newton's method stops. The final check that the targets were hit uses a separate, hard-coded `rtol=0.0001`. With `tol=1e-3`, the routine converges and then fails its own check.

Fixing problem 4 changes the return type, so it is a breaking change and needs version 2.0.

## Load time and speed

### Load time

| | Time |
|---|---|
| `using SurveyDataWeighting` | 3.2 s |
| `using LinearAlgebra, DelimitedFiles` | 0.007 s |
| First precompile of LinearSolve and DataFrames | about 140 s |

- LinearSolve pulls in the SciML stack to solve a 51×51 system. That matrix is symmetric positive (semi)definite, so `cholesky`, or `Symmetric(H) \ f`, from LinearAlgebra is enough.
- DataFrames and TableTraits are only used to convert a table into a matrix. `Tables.istable` and `Tables.matrix` from Tables.jl do the same job with a much lighter dependency.

This is the same load-time cost that was kept out of the Scottish model in BudgetConstraints.jl.

### Speed

The hand-written threaded loops read the matrix row by row, which is slow for Julia's column-major arrays. I tried a vectorised version:

```julia
u = X*λ
g, dg = …                      # g_and_derivative over u
f = t .- X'*(w .* g)
H = X' * ((w .* dg) .* X)
h = Symmetric(H) \ f
```

The timings below are on the Scottish dataset (11,048 rows × 51 targets), with limits 0.25 and 4.8 for the bounded methods. The vectorised weights matched the package's to within about 3e-10 relative.

| Method | Package | Vectorised | Iterations |
|---|---|---|---|
| Chi-square | 189 ms | (compile time only) | 1 |
| Bounded chi-square | 781 ms | 82 ms | 9 |
| Bounded Deville–Särndal | 1195 ms | 186 ms | 12 |
| Case A | 801 ms | 58 ms | 6 |
| Case B | 1663 ms | 110 ms | 9 |

The vectorised version is roughly 7–15 times faster. `make_start_stops` and the threading code could then be removed; the BLAS library is already multi-threaded.

## Statistical points

- **Unbounded methods give extreme weights on real data.** On the Scottish data, the ratio of final to starting weight ranges as follows:

  | Method | Range of weight ratios |
  |---|---|
  | Chi-square | −2.36 to 7.33 |
  | Case A | 0.32 to 55.0 |
  | Case B | 0.44 to 82.5 |

  The documentation should say plainly to use the bounded methods for real surveys.

- **The documentation's account of non-convergence is out of date.** It still says the Deville–Särndal methods "sometimes fail to converge… whether this is because of something inherent or some mistake I've made". The step-halving fix answered that question. The failures were Newton overshooting past the poles of the functions, plus targets that genuinely can't be reached within the limits.

- **Calmar isn't commercial.** It is INSEE's free SAS macro, though running it needs SAS. R's `survey::calibrate` and `sampling::calib` would be fairer comparisons, and would be useful cross-checks.

## Entropy and raking

The TODO in `docs/src/index.md` asks for "the Entropy measure I remember from an old Atkinson and Gomulka working paper".

### Two different "entropy" distances

There are two distance functions that get called entropy, and they are mirror images of each other. Here s is the starting weight and w the final one.

| | Distance G(w, s) | Weight ratio g = F(u) | In the package? |
|---|---|---|---|
| Raking (Kullback–Leibler of w from s) | w log(w/s) − w + s | exp(u) | No |
| Creedy's Case B (Kullback–Leibler of s from w) | −s log(w/s) + w − s | 1/(1 − u) | Yes, as `d_and_s_type_b` |

- In Deville and Särndal's (1992) list of cases, the first is "raking" and the second is, I believe, the one they call "minimum entropy". This is from memory, so check it against their Table 1. Either way, the package already has one entropy measure and lacks the other.
- Raking is the one Merz's (1994) "minimum information loss principle" uses. It is probably also the one in Atkinson and Gomulka, though I haven't seen that paper.
- Raking is the most widely used calibration method. When the targets are category counts, it gives the same answer as iterative proportional fitting.
- Its weights are always positive, and unlike Case A and Case B, F(u) = exp(u) has no pole, so the solver can't overshoot past one.

### The package already has bounded raking

The bounded Deville–Särndal ("logit") function, `d_and_s_constrained`, becomes raking as the limits widen. As the lower limit goes to 0 and the upper limit to infinity, α tends to 1 and F(u) tends to exp(u).

I checked this numerically. On Creedy's example, `d_and_s_constrained` with limits 1e-6 and 1e6 matches unbounded raking to within 1.2e-8.

So `d_and_s_constrained` is best described as **bounded raking**, and the documentation should say so.

### Experiment

I tried raking with the same Newton method and step-halving as the package.

**Creedy's example.** Raking converged in 4 iterations and hit the targets. Its weights lie between Case A's and chi-square's:

| k | s | Raking | Case A | Case B | Chi-square (Table 4) |
|---|---|---|---|---|---|
| 1 | 3 | 2.697 | 2.674 | 2.654 | 2.753 |
| 2 | 3 | 2.193 | 2.228 | 2.260 | 2.109 |
| 3 | 5 | 5.982 | 5.998 | 6.012 | 5.945 |
| 6 | 5 | 4.495 | 4.456 | 4.423 | 4.589 |
| 12 | 4 | 3.870 | 3.814 | 3.762 | 3.985 |
| 17 | 4 | 5.150 | 5.191 | 5.232 | 5.070 |

**Scottish data.** Raking converged in 5 iterations and hit all 51 targets. Its spread of weights is much narrower than the other unbounded positive methods:

| Method | Range of weight ratios |
|---|---|
| Raking | 0.081 to 23.8 |
| Case A | 0.32 to 55.0 |
| Case B | 0.44 to 82.5 |

### Implementation

Raking needs one new value in `DistanceFunctionType` and one branch in `g_and_derivative`:

```julia
elseif functiontype == raking
    g = exp( u )
    dg = g
```

The existing `isfinite` check already catches overflow. Tests should cover:

- that the targets are hit;
- that all weights are positive;
- that it agrees with `d_and_s_constrained` with very wide limits.

## Housekeeping

- `src/attempt_rewrite.jl` is unused and stale, and it lists the distance types in a different order. Delete it.
- There is no CI test workflow.
  - `.travis.yml` is dead; it tests Julia 1.0 and 1.4.
  - The Travis and Codecov badges in the README are broken.
- `DelimitedFiles` is listed as a package dependency, but only the tests use it, and it has no compat entry. Move it to the test extras.
- Two docstring problems:
  - The module docstring is a loose string that isn't attached to anything.
  - `do_reweighting`'s docstring opens with four quotes, so it starts with a stray `"`.
- The distance types are exported under generic names, such as `chi_square`, which could clash with other packages.
- `.gitignore` ignores `*.pdf`, but two papers were force-added to `docs/`. `AJLE-v7n1-Creedy.pdf` in particular is probably someone else's copyright.
- `data/scotmat.csv` looks like FRS-derived microdata. Check whether the End User Licence allows publishing it.
- The Documenter workflow uses outdated actions, and `make.jl` uses the old `repo=` string. The setup from BudgetConstraints.jl could be copied over.
- `do_chi_square_reweighting` computes `m^-1` explicitly. `m \ (…)` is more accurate. This matters less, as it is kept only as a test reference.

## Suggested plan

1. Fix problems 1–5, and return a result that includes convergence information. This is a breaking change, so it means version 2.0.
2. Replace LinearSolve, DataFrames and TableTraits with LinearAlgebra and Tables.jl, and vectorise the Hessian.
3. Add raking, and describe `d_and_s_constrained` as bounded raking in the documentation.
4. Turn Creedy's Table 4 into tests.
5. Add a CI test workflow and clear up the housekeeping items.

## References

- Creedy, John. "Survey Reweighting for Tax Microsimulation Modelling." Treasury Working Paper 03/17, New Zealand Treasury, September 2003. https://ideas.repec.org/p/nzt/nztwps/03-17.html
- Deville, Jean-Claude, and Carl-Erik Särndal. "Calibration Estimators in Survey Sampling." *Journal of the American Statistical Association* 87, no. 418 (1992): 376–82. https://doi.org/10.1080/01621459.1992.10475217
- Merz, Joachim. "Microdata Adjustment by the Minimum Information Loss Principle." FFB Discussion Paper 10, July 1994. https://papers.ssrn.com/abstract=1417310
