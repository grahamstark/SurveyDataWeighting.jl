```@meta
CurrentModule = SurveyDataWeighting
```

# SurveyDataWeighting: generating sample weights for a dataset

This package generates weights for a sample dataset so that weighted sums of the dataset's columns match a set of targets. For example, you might want to weight a survey so that it matches known numbers of benefit recipients, or of households in each region of a country, or both.

The new weights are as close as possible to a set of initial weights, by one of several measures of distance. This is the *calibration* approach of Deville and Särndal (1992). Creedy (2003) gives an accessible account aimed at tax-benefit microsimulation.

INSEE's Calmar SAS macro and R's `survey::calibrate` and `sampling::calib` do similar jobs. Having a version you can embed in a simulation program has many advantages. It is useful for producing forecasts, for example; see Reed and Stark (2018) and Creedy (2003).

## Example

```julia
using SurveyDataWeighting

# one row per observation, one column per target
data = [ 1.0 1.0 0.0 0.0 ;
         0.0 1.0 0.0 0.0 ;
         1.0 0.0 2.0 0.0 ;
         ... ]
initial_weights = [ 3.0, 3.0, 5.0, ... ]
target_populations = [ 50.0, 20.0, 230.0, 35.0 ]

weights = do_reweighting(
    data               = data,
    initial_weights    = initial_weights,
    target_populations = target_populations,
    functiontype       = bounded_chi_square,
    lower_multiple     = 0.25,
    upper_multiple     = 4.0 )

data' * weights ≈ target_populations # true
```

`data` can be a matrix or any table that supports the [Tables.jl](https://github.com/JuliaData/Tables.jl) interface, such as a DataFrame.

The tests contain two worked examples:
- the full version of the one above, from Creedy (2003);
- a larger one with 11,048 Scottish households and 51 targets.

Merz (1994) has a good discussion of how to lay out the dataset.

## Choosing a distance function

The measure of closeness is set by `functiontype`, one of the values of [`DistanceFunctionType`](@ref):

| `functiontype` | Distance | Weights | Final / initial weight |
|---|---|---|---|
| `chi_square` | chi-square | can be negative | unlimited |
| `bounded_chi_square` | chi-square | positive if `lower_multiple > 0` | between `lower_multiple` and `upper_multiple` |
| `raking` | Kullback–Leibler ("minimum information loss") | positive | unlimited |
| `bounded_raking` | Deville and Särndal's "logit" | positive | strictly between `lower_multiple` and `upper_multiple` |
| `hellinger` | Hellinger (Creedy's Case A) | positive | unlimited |
| `empirical_likelihood` | reverse Kullback–Leibler (Creedy's Case B) | positive | unlimited |

On real data, the unbounded methods can give very large or negative weights. With the Scottish test data, the ratio of final to initial weight ranges as follows:

| `functiontype` | Ratio of final to initial weight |
|---|---|
| `chi_square` | −2.4 to 7.3 |
| `raking` | 0.08 to 24 |
| `hellinger` | 0.32 to 55 |
| `empirical_likelihood` | 0.44 to 83 |

For real surveys, use `bounded_chi_square` or `bounded_raking`.

Narrow limits can make the targets impossible to reach. Creedy (2003, section 4.4) shows how the feasible range depends on the data.

## When it fails

Any failure throws an exception, so a problem can't go unnoticed:

* `ArgumentError` or `DimensionMismatch` if the inputs are wrong. Examples are missing values, negative initial weights, or limits that don't satisfy `0 ≤ lower_multiple < 1 < upper_multiple`.
* [`WeightingError`](@ref) if no weights can be found within `max_iterations`. This usually means the targets can't be reached with that distance function and those limits. Widen the limits, or check the targets for consistency.

## How it works

The weights are `wᵢ = sᵢ F(xᵢ'λ)`, where:
- `sᵢ` is the initial weight;
- `xᵢ` is row `i` of the data;
- `F` depends on the distance function.

The Lagrange multipliers `λ` are found by Newton's method. Each step is halved until it stays inside the domain of `F` and reduces the difference from the targets. Without that, the first step can overshoot the poles of the Hellinger and empirical likelihood functions on real data.

## Changes in version 2

* The distance functions have been renamed, and `raking` is new:

  | Version 1 | Version 2 |
  |---|---|
  | `constrained_chi_square` | `bounded_chi_square` |
  | `d_and_s_constrained` | `bounded_raking` |
  | `d_and_s_type_a` | `hellinger` |
  | `d_and_s_type_b` | `empirical_likelihood` |

* Failures throw `ArgumentError`, `DimensionMismatch` or `WeightingError` instead of `AssertionError`.
* `do_reweighting` stops when the weighted totals are within `tol * max(1, norm(target_populations))` of the targets. As a final check, it then recomputes the weighted totals from the weights it is about to return, and throws a `WeightingError` if any is further than that from its target. The old check used a fixed tolerance of 1e-4, which could contradict `tol`.
* Integer weights, views and any Tables.jl table are accepted as inputs.
* The dependencies are now just LinearAlgebra and Tables. The package loads in a fraction of the time and runs roughly 15 times faster on large datasets.

## Functions and data structures

```@index
```

```@autodocs
Modules = [SurveyDataWeighting]
Order = [:module, :constant, :type, :function]
```

## Bibliography

Creedy, John. “Survey Reweighting for Tax Microsimulation Modelling.” Treasury Working Paper Series. New Zealand Treasury, September 2003. [http://ideas.repec.org/p/nzt/nztwps/03-17.html](http://ideas.repec.org/p/nzt/nztwps/03-17.html).

Creedy, John, and Ivan Tuckwell. “Reweighting the New Zealand Household Economic Survey for Tax Microsimulation Modelling.” Treasury Working Paper Series. New Zealand Treasury, December 2003. [https://ideas.repec.org/p/nzt/nztwps/03-33.html](https://ideas.repec.org/p/nzt/nztwps/03-33.html).

Deville, Jean-Claude, and Carl-Erik Särndal. “Calibration Estimators in Survey Sampling.” Journal of the American Statistical Association 87, no. 418 (1992): 376–82. [https://doi.org/10.1080/01621459.1992.10475217](https://doi.org/10.1080/01621459.1992.10475217).

D’Souza, John. ‘A Stata Program for Calibration Weighting’. United Kingdom Stata Users’ Group Meetings 2010. Stata Users Group, 17 September 2010. [https://ideas.repec.org/p/boc/usug10/02.html](https://ideas.repec.org/p/boc/usug10/02.html).

Merz, Joachim. ‘Microdata Adjustment by the Minimum Information Loss Principle’. SSRN Scholarly Paper. Rochester, NY: Social Science Research Network, 1 July 1994. [https://papers.ssrn.com/abstract=1417310](https://papers.ssrn.com/abstract=1417310).

Reed, Howard, and Graham Stark. ‘Tackling Child Poverty Delivery Plan - Forecasting Child Poverty in Scotland’. Scottish Government, 9 March 2018. [http://www.gov.scot/Publications/2018/03/2911/0](http://www.gov.scot/Publications/2018/03/2911/0).
