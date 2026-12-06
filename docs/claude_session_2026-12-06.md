# Claude Code session: SurveyDataWeighting.jl, 6 December 2026

This is a record of a Claude Code session between Graham Stark and Claude (Opus 5.5), which took SurveyDataWeighting.jl from version 1.1.0 to 2.0.0.

The user's messages are quoted exactly. Claude's replies are condensed, and tool output is left out except where the numbers matter. The full review is in [claude_review_2026-12-06.md](claude_review_2026-12-06.md).

---

## 1. A sceptical review

> **User:** We're done with that, thanks. Next I'd like you to have a sceptical look at ../SurveyDataWeighting.jl

**Claude** started by running the tests, which all passed. It then wrote probe scripts to test the package against published results and against awkward inputs. Its findings were as follows.

**The core is correct.**

- The weights reproduce Creedy (2003) Table 4 for every distance function. All cases are within the published 3 decimal places except one, the case with limits 0.8–1.25, which is out by up to 0.0011.
- The Newton step and all the derivatives check out by hand.
- Creedy's infeasible example, with limits 0.83 and 1.25, is correctly refused.
- A repeated column is handled.

**Real problems.**

- Integer starting weights crashed with an `InexactError`.
- Views of a matrix were rejected with a `MethodError`.
- Every error was an `@assert`, and Julia warns that assertions may be turned off.
- The documentation said the function returned a Dict or a NamedTuple, but it actually returned a plain vector of weights.
- The hard-coded final check, with a tolerance of 1e-4, could contradict `tol`.

**Heavy and slow.**

- Loading took 3.2 s, and the first precompile took about 140 s. LinearSolve was being used to solve a 51×51 system, and DataFrames only to convert tables to a matrix.
- The hand-written threaded loops were 7–15 times slower than a vectorised version.

**Statistics.**

- Raking, the most widely used calibration method, was missing.
- Without limits, the methods produced weights up to 83 times the starting weight on the Scottish data.
- The documentation's explanation of non-convergence was out of date.

**Housekeeping.**

- There was a dead file and a dead Travis setup, but no CI test workflow.
- There were two docstring problems, and the exported names were generic.
- Two PDFs were in the repository, and the FRS-derived data raised a licensing question.

Claude suggested a version 2.0 that fixed all of these.

## 2. Entropy

> **User:** I was going to ask about entropy!

**Claude** explained that two different distance functions both get called "entropy", and that they mirror each other.

- **Raking** uses the distance w log(w/s) − w + s, which gives weights s·exp(u). This is the Kullback–Leibler or "minimum information loss" distance used by Merz (1994). The package didn't have it.
- **Creedy's Case B** uses −s log(w/s) + w − s. This is the reverse version, and the package already had it.

Claude then tried raking in a scratch script:

- On Creedy's example it converged in 4 iterations.
- On the Scottish data it converged in 5 iterations. The ratio of final to starting weight ranged from 0.08 to 24, far tamer than Case A (up to 55) or Case B (up to 83).

The package's bounded Deville–Särndal ("logit") function turned out to be **bounded raking**. As its limits widen, it becomes raking: with limits of 1e-6 and 1e6 it matched raking to within 1.2e-8.

> **User:** could you export all this to a markdown file please?

**Claude** wrote the review to `docs/claude_review_2026-12-06.md`.

> **User:** commit the review file

This was committed as `e22a431`.

## 3. Exceptions, not return codes

> **User:** read all that now, thank. That all sounds good, except I definitely don't want any failure to be dealt with by a return code: it's just too easy to ignore problms that way. The whole user's program must die! I'm happy with breaking changes.

**Claude** checked how the Scottish model calls the package before making changes. Then it rewrote `src/SurveyDataWeighting.jl`.

**Errors.**

- Bad input throws `ArgumentError` or `DimensionMismatch`.
- A new `WeightingError` is thrown when no weights can be found. It records the number of iterations and how far the weighted totals were from the targets.
- `do_reweighting` still returns a plain vector of weights. Since every failure throws, a returned vector always means success.

**Speed.**

- The dependencies are now just LinearAlgebra and Tables.
- The Newton step is vectorised and uses a Cholesky solve, with a pivoted QR fallback when the matrix is singular.
- Loading now takes 0.03 s instead of 3.2 s. Runs on the Scottish data take 11–85 ms instead of 189–1663 ms, and the weights are unchanged.

**Other changes.**

- Integer weights, views and any Tables.jl table are accepted.
- Raking was added.
- New tests cover Creedy's Table 4, raking, the different input types, and every kind of error.
- The docs were rewritten. A CI test workflow was added, and the docs workflow now matches BudgetConstraints.jl.
- Dead files were removed, and the version was bumped to 2.0.0.

> **User:** I'm happy to rename the types if it aids clarity. Scotben is under heavy editing anyway

**Claude** renamed the distance types so that each name describes the method:

| Old name | New name |
|---|---|
| `chi_square` | `chi_square` (unchanged) |
| `constrained_chi_square` | `bounded_chi_square` |
| `d_and_s_constrained` | `bounded_raking` |
| `d_and_s_type_a` | `hellinger` |
| `d_and_s_type_b` | `empirical_likelihood` |
| (none) | `raking` (new) |

`empirical_likelihood` fits Case B because its weights take the form s/(1 − u), the same as pseudo-empirical-likelihood calibration. The docs include this table as a migration guide. The local docs build failed at first because the module docstring wasn't included in the manual; after that was fixed, it built cleanly.

> **User:** Let me look first, please. Bear with me.

> **User:** would you mind reinstating the check at the end that the weighted population matches the targets? Just for my peace of mind.

> **User:** otherwise that all looks excellent

**Claude** added `check_targets_hit`. It recomputes the weighted totals from the weights about to be returned, and throws a `WeightingError` if any total is further from its target than the stopping rule allows. That way the check can't contradict `tol`.

The same check was added to `do_chi_square_reweighting`, with a tolerance of 1e-6 relative. There it catches a real problem: when a repeated column has inconsistent targets, the closed-form solution would otherwise return weights that silently miss the targets. New tests cover this, and all 79 tests pass.

> **User:** brilliant, thanks. commit everything, please.

This was committed as `3951f4d`, version 2.0.0.

> **User:** for changes to scotben, please remind me of the old/new distance function mappings.

**Claude** repeated the table above and listed the places in Scotben that need changing:

- `src/Weighting.jl`: the `using SurveyDataWeighting:` list (lines 24–31), the default `weight_type` (line 149), and the check against the bounded types (line 200);
- `src/LocalWeightGeneration.jl`: the same check at line 106;
- `src/RunSettings.jl`, line 207: the default `weight_type` string `"constrained_chi_square"`, which is looked up by name at run time, so settings files that use an old name need changing too;
- the SurveyDataWeighting compat entry in `Project.toml`, so that version 2 is allowed.

> **User:** please write this transcript into docs as markdown, then push everything. Thanks.

That is this file.

## Still to do

- **Release:** comment `@JuliaRegistrator register` on the version 2.0.0 commit. Because it is a breaking release, the registry waits 3 days before merging it.
- **Scotben:** update the type names and the compat entry, as listed above.
- **For you to decide:** the two PDFs in `docs/`, and whether the FRS End User Licence allows publishing `data/scotmat.csv`.
