"""
Generates survey weights that hit a set of target totals while staying as close as
possible to a set of initial weights.

Implements the calibration methods in:

* Deville, J.-C. and C.-E. Särndal (1992), "Calibration Estimators in Survey Sampling",
  *Journal of the American Statistical Association* 87(418), 376–82;
* Creedy, J. (2003), "Survey Reweighting for Tax Microsimulation Modelling",
  New Zealand Treasury Working Paper 03/17.

The main entry point is [`do_reweighting`](@ref). Any failure throws an exception:
an `ArgumentError` or `DimensionMismatch` for bad input, or a [`WeightingError`](@ref)
if no weights can be found.
"""
module SurveyDataWeighting

using LinearAlgebra
using Tables

export do_chi_square_reweighting, do_reweighting, WeightingError
export DistanceFunctionType, chi_square, bounded_chi_square, bounded_raking,
    hellinger, empirical_likelihood, raking

"""
The measure of distance between the initial and final weights that
[`do_reweighting`](@ref) minimises. Here `s` is an initial weight, `w` the final
weight, and `g = w/s`.

* `chi_square`: `(w - s)²/2s`, Deville and Särndal's linear case. Has a closed-form
  solution, but weights can be negative.
* `bounded_chi_square`: chi-square, with `g` kept between `lower_multiple` and
  `upper_multiple` (Deville and Särndal's truncated linear case). Formerly
  `constrained_chi_square`.
* `raking`: `w log(w/s) - w + s`, the Kullback–Leibler (minimum information loss)
  distance, giving `g = exp(u)`. Weights are always positive but have no upper limit.
  When the targets are counts in categories, this gives the same weights as
  iterative proportional fitting.
* `bounded_raking`: Deville and Särndal's "logit" case, which keeps `g` strictly
  between `lower_multiple` and `upper_multiple`. As the limits widen towards 0 and ∞,
  it becomes `raking`. Formerly `d_and_s_constrained`.
* `hellinger`: `2(√w - √s)²`, the Hellinger distance; Creedy's (2003) Case A.
  Weights are always positive but have no upper limit. Formerly `d_and_s_type_a`.
* `empirical_likelihood`: `-s log(w/s) + w - s`, the Kullback–Leibler distance the
  other way round, giving `g = 1/(1 - u)` as in pseudo-empirical-likelihood
  calibration; Creedy's (2003) Case B. Weights are always positive but have no
  upper limit. Formerly `d_and_s_type_b`.

On real data the unbounded methods can give very large weights; for real surveys,
`bounded_chi_square` or `bounded_raking` is usually the better choice.
"""
@enum DistanceFunctionType chi_square bounded_chi_square raking bounded_raking hellinger empirical_likelihood

const BOUNDED_TYPES = (bounded_chi_square, bounded_raking)

"""
    WeightingError(msg, iterations, residual)

Thrown when [`do_reweighting`](@ref) can't find weights that hit the targets. This
usually means the targets can't be reached with the chosen distance function and
limits. `iterations` is the number of Newton iterations done; `residual` is the norm
of the difference between the weighted totals and the targets at that point.
"""
struct WeightingError <: Exception
    msg :: String
    iterations :: Int
    residual :: Float64
end

Base.showerror( io::IO, e::WeightingError ) = print( io,
    "WeightingError: ", e.msg,
    " (after $(e.iterations) iterations; norm of the difference from the targets = $(e.residual))" )

"""
Converts `data` to a floating-point matrix. `data` can be any `AbstractMatrix` of
real numbers, or any table that supports the Tables.jl interface (for example a
DataFrame).
"""
function to_matrix( data ) :: AbstractMatrix{<:AbstractFloat}
    X = if data isa AbstractMatrix
        data
    elseif Tables.istable( data )
        Tables.matrix( data )
    else
        throw( ArgumentError( "data must be a matrix or a Tables.jl-compatible table; got a $(typeof(data))" ))
    end
    eltype( X ) <: Real || throw( ArgumentError(
        "data must contain only real numbers (no missing values); its element type is $(eltype(X))" ))
    return float( X )
end

"""
Checks the shapes and values of the inputs, and returns them as floating-point arrays.
"""
function check_inputs( data, initial_weights::AbstractVector, target_populations::AbstractVector )
    X = to_matrix( data )
    nrows, ncols = size( X )
    length( initial_weights ) == nrows || throw( DimensionMismatch(
        "initial_weights has $(length(initial_weights)) entries but data has $nrows rows" ))
    length( target_populations ) == ncols || throw( DimensionMismatch(
        "target_populations has $(length(target_populations)) entries but data has $ncols columns" ))
    all( isfinite, X ) || throw( ArgumentError( "data contains NaN or infinite values" ))
    all( w -> isfinite( w ) && w >= 0, initial_weights ) || throw( ArgumentError(
        "initial_weights must all be finite and non-negative" ))
    all( isfinite, target_populations ) || throw( ArgumentError(
        "target_populations contains NaN or infinite values" ))
    return X, float( initial_weights ), float( target_populations )
end

"""
Solves `H h = f` for the Newton step. `H` is symmetric positive semidefinite, so try
Cholesky first. If `H` is singular (for example, two data columns are identical, or
every row affecting a column is at a bound in the constrained chi-square case), fall
back to a pivoted QR, which still gives a usable step.
"""
function newton_step( H::AbstractMatrix, f::AbstractVector )::Vector{Float64}
    C = cholesky( Symmetric( H ); check=false )
    if issuccess( C )
        return C \ f
    end
    return qr( H, ColumnNorm() ) \ f
end

"""
internal use only. For distance function `functiontype`, returns `(g, dg, ok)`:
`g` is the ratio final/initial weight for `u = x'λ` (`F(u)` in Deville and Särndal),
`dg` its derivative with respect to `u`, and `ok` false if `u` is outside the domain
of `F`.
"""
function g_and_derivative(
    functiontype :: DistanceFunctionType,
    u  :: Real,
    ru :: Real,
    rl :: Real ) :: Tuple{Float64, Float64, Bool}
    g = 0.0
    dg = 0.0
    ok = true
    if functiontype == chi_square
        g = 1.0 + u
        dg = 1.0
    elseif functiontype == bounded_chi_square
        if u < rl - 1.0
            g = rl
        elseif u > ru - 1.0
            g = ru
        else
            g = 1.0 + u
            dg = 1.0
        end
    elseif functiontype == raking
        g = exp( u )
        dg = g
    elseif functiontype == hellinger
        ok = u < 2.0 # pole at u=2; F isn't monotone beyond it
        g = ( 1.0 - u/2.0 ) ^ ( -2 )
        dg = ( 1.0 - u/2.0 ) ^ ( -3 )
    elseif functiontype == empirical_likelihood
        ok = u < 1.0 # pole at u=1; weights negative beyond it
        g = ( 1.0 - u ) ^ ( -1 )
        dg = ( 1.0 - u ) ^ ( -2 )
    elseif functiontype == bounded_raking
        α = ( ru - rl ) / (( 1.0 - rl )*( ru - 1.0 ))
        au = α*u
        if au > 0 # divide through by exp(αu) so it never overflows
            e = exp( -au )
            g = ( rl*( ru - 1.0 )*e + ru*( 1.0 - rl )) / (( ru - 1.0 )*e + ( 1.0 - rl ))
        else
            e = exp( au )
            g = ( rl*( ru - 1.0 ) + ru*( 1.0 - rl )*e ) / (( ru - 1.0 ) + ( 1.0 - rl )*e )
        end
        g = clamp( g, rl, ru ) # rounding can push g a hair past the limits
        dg = α*( g - rl )*( ru - g )/( ru - rl )
    end
    return g, dg, ok && isfinite( g ) && isfinite( dg )
end

"""
internal use only. At multipliers `λ`, returns `(f, H, g, ok)`: `f` is the targets
minus the weighted column totals, `H` the matrix of derivatives of the weighted totals
with respect to `λ`, `g` the ratios final/initial weight, and `ok` false if any row
is outside the domain of the distance function.
"""
function evaluate(
    λ    :: AbstractVector,
    X    :: AbstractMatrix,
    functiontype :: DistanceFunctionType,
    initial_weights :: AbstractVector,
    target_populations :: AbstractVector,
    ru :: Real,
    rl :: Real )
    u = X*λ
    g = similar( u )
    dg = similar( u )
    ok = true
    for i in eachindex( u )
        g[i], dg[i], row_ok = g_and_derivative( functiontype, u[i], ru, rl )
        ok &= row_ok
    end
    f = target_populations .- X'*( initial_weights .* g )
    H = X'*(( initial_weights .* dg ) .* X )
    return f, H, g, ok
end

"""
    do_reweighting(; data, initial_weights, target_populations, functiontype,
                     upper_multiple=0.0, lower_multiple=0.0, tol=1e-10,
                     max_iterations=100) -> Vector{Float64}

Returns a vector of weights, as close as possible to `initial_weights` by the measure
`functiontype` (see [`DistanceFunctionType`](@ref)), such that the weighted column
totals of `data` equal `target_populations`.

* `data`: an `N×K` matrix, or a table (for example a DataFrame), with one row per
  observation and one column per target. Merz (1994) discusses how to lay it out.
* `initial_weights`: `N` non-negative initial weights.
* `target_populations`: `K` target totals.
* `functiontype`: the distance measure; see [`DistanceFunctionType`](@ref).
* `lower_multiple`, `upper_multiple`: for the bounded types `bounded_chi_square`
  and `bounded_raking`, each final weight is kept between `lower_multiple` and
  `upper_multiple` times its initial weight. Needs `0 ≤ lower_multiple < 1 < upper_multiple`.
  Ignored for the other types.
* `tol`: stop when the norm of the difference between the weighted totals and the
  targets is at most `tol * max(1, norm(target_populations))`.
* `max_iterations`: the most Newton iterations allowed.

Throws `ArgumentError` or `DimensionMismatch` for bad input, and [`WeightingError`](@ref)
if no solution is found within `max_iterations`. Narrow limits can make the targets
impossible to reach; Creedy (2003) section 4.4 has examples.

Uses Newton's method, halving the step whenever a full step would leave the domain of
the distance function or fail to reduce the difference from the targets.
"""
function do_reweighting(
    ;
    data,
    initial_weights    :: AbstractVector,
    target_populations :: AbstractVector,
    functiontype       :: DistanceFunctionType,
    upper_multiple     :: Real = 0.0,
    lower_multiple     :: Real = 0.0,
    tol                :: Real = 1e-10,
    max_iterations     :: Integer = 100 ) :: Vector{Float64}
    X, w, t = check_inputs( data, initial_weights, target_populations )
    ru = Float64( upper_multiple )
    rl = Float64( lower_multiple )
    if functiontype in BOUNDED_TYPES
        0.0 <= rl < 1.0 < ru || throw( ArgumentError(
            "$functiontype needs 0 ≤ lower_multiple < 1 < upper_multiple; got lower_multiple=$rl, upper_multiple=$ru" ))
        isfinite( ru ) || throw( ArgumentError( "upper_multiple must be finite" ))
    end
    tol > 0 || throw( ArgumentError( "tol must be positive; got $tol" ))
    max_iterations > 0 || throw( ArgumentError( "max_iterations must be positive; got $max_iterations" ))

    λ = zeros( size( X, 2 ))
    f, H, g, _ = evaluate( λ, X, functiontype, w, t, ru, rl ) # λ = 0 is always inside the domain
    stop_at = tol * max( 1.0, norm( t ))
    iterations = 0
    while norm( f ) > stop_at
        iterations < max_iterations || throw( WeightingError(
            "no convergence after $max_iterations iterations; the targets may be unreachable with $functiontype and these limits",
            iterations, norm( f )))
        iterations += 1
        h = newton_step( H, f )
        nf = norm( f )
        step = 1.0
        while true
            trial = λ .+ step .* h
            f_t, H_t, g_t, ok = evaluate( trial, X, functiontype, w, t, ru, rl )
            if ok && norm( f_t ) <= ( 1.0 - 1e-4*step )*nf
                λ, f, H, g = trial, f_t, H_t, g_t
                break
            end
            step /= 2
            step > 1e-12 || throw( WeightingError(
                "line search failed; the targets may be unreachable with $functiontype and these limits",
                iterations, nf ))
        end
    end
    weights = w .* g
    check_targets_hit( X, weights, t, stop_at, iterations )
    return weights
end

"""
internal use only. A final check, independent of the solver: recomputes the weighted
totals from `weights` and throws a [`WeightingError`](@ref) if any is more than
`allowed` away from its target.
"""
function check_targets_hit(
    X :: AbstractMatrix,
    weights :: AbstractVector,
    target_populations :: AbstractVector,
    allowed :: Real,
    iterations :: Integer )
    totals = X'*weights
    diffs = abs.( totals .- target_populations )
    worst = argmax( diffs )
    diffs[worst] <= allowed || throw( WeightingError(
        "the weighted totals don't match the targets: target $worst is $(target_populations[worst]) but its weighted total is $(totals[worst])",
        iterations, norm( totals .- target_populations )))
    return nothing
end

"""
    do_chi_square_reweighting(data, initial_weights, target_populations) -> Vector{Float64}

Chi-square reweighting by its closed-form solution (Creedy 2003, section 2).
[`do_reweighting`](@ref) with `functiontype=chi_square` gives the same weights; this is
kept mainly for testing. The weights can be negative.

Throws a [`WeightingError`](@ref) if any weighted total misses its target by more than
`1e-6 * max(1, norm(target_populations))`. That can happen if the data has repeated
columns whose targets aren't consistent with each other.
"""
function do_chi_square_reweighting(
    data,
    initial_weights    :: AbstractVector,
    target_populations :: AbstractVector ) :: Vector{Float64}
    X, w, t = check_inputs( data, initial_weights, target_populations )
    M = X'*( w .* X )
    λ = newton_step( M, t .- X'*w )
    weights = w .* ( 1.0 .+ X*λ )
    check_targets_hit( X, weights, t, 1e-6 * max( 1.0, norm( t )), 1 )
    return weights
end

end # module
