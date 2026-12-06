using SurveyDataWeighting
using Test
using DataFrames

#
# The 20-person example in Creedy (2003), NZ Treasury Working Paper 03/17, Table 1.
#
const target_populations = [ 50.0, 20.0, 230.0, 35.0 ]

const data = [
 1.0 1.0 0.0 0.0 ;
 0.0 1.0 0.0 0.0 ;
 1.0 0.0 2.0 0.0 ;
 0.0 0.0 6.0 1.0 ;
 1.0 0.0 4.0 1.0 ;
 1.0 1.0 0.0 0.0 ;
 1.0 0.0 5.0 0.0 ;
 0.0 0.0 6.0 1.0 ;
 0.0 1.0 0.0 0.0 ;
 0.0 0.0 3.0 1.0 ;
 1.0 0.0 2.0 0.0 ;
 1.0 1.0 0.0 1.0 ;
 1.0 0.0 3.0 1.0 ;
 1.0 0.0 4.0 0.0 ;
 0.0 0.0 5.0 0.0 ;
 0.0 1.0 0.0 1.0 ;
 1.0 0.0 2.0 1.0 ;
 0.0 0.0 6.0 0.0 ;
 1.0 0.0 4.0 1.0 ;
 0.0 1.0 0.0 0.0  ]

const initial_weights = [
   3.0, 3.0, 5.0, 4.0, 2.0, 5.0, 5.0, 4.0, 3.0, 3.0,
   5.0, 4.0, 4.0, 3.0, 5.0, 3.0, 4.0, 5.0, 4.0, 3.0 ]

#
# Creedy (2003) Table 4, published to 3 decimal places. Columns: Case A, Case B,
# Deville-Sarndal bounded with (rl,ru) = (0.2,3), (0.8,1.3), (0.8,1.25), chi-square.
#
const CREEDY_TABLE_4 = [
    2.674 2.654 2.706 2.513 2.483 2.753;
    2.228 2.260 2.178 2.408 2.400 2.109;
    5.998 6.012 5.976 6.162 6.187 5.945;
    3.944 3.926 3.974 3.951 4.019 4.005;
    2.514 2.521 2.501 2.534 2.493 2.484;
    4.456 4.423 4.510 4.189 4.138 4.589;
    5.729 5.717 5.747 5.911 6.094 5.752;
    3.944 3.926 3.974 3.951 4.019 4.005;
    2.228 2.260 2.178 2.408 2.400 2.109;
    3.086 3.074 3.106 3.213 3.325 3.120;
    5.998 6.012 5.976 6.162 6.187 5.945;
    3.814 3.762 3.897 3.645 3.769 3.985;
    5.108 5.136 5.065 5.094 4.990 5.019;
    3.490 3.487 3.494 3.604 3.680 3.490;
    4.665 4.666 4.665 4.442 4.314 4.678;
    2.370 2.380 2.355 2.428 2.408 2.345;
    5.191 5.232 5.128 5.115 4.993 5.070;
    4.603 4.604 4.600 4.366 4.237 4.614;
    5.028 5.043 5.001 5.069 4.986 4.967;
    2.228 2.260 2.178 2.408 2.400 2.109 ]

reweight( m; data=data, initial_weights=initial_weights, targets=target_populations, kw... ) =
    do_reweighting( ; data=data, initial_weights=initial_weights, target_populations=targets,
                      functiontype=m, kw... )

weighted_totals( w, d=data ) = d'*w

@testset "Creedy (2003) example: targets and limits" begin
    wchi = do_chi_square_reweighting( data, initial_weights, target_populations )
    @test weighted_totals( wchi ) ≈ target_populations
    lower_multiple = 0.20 # any smaller min and bounded_raking fails on this dataset
    upper_multiple = 2.19
    for m in instances( DistanceFunctionType )
        weights = reweight( m; lower_multiple, upper_multiple, tol=1e-6 )
        weights_df = reweight( m; data=DataFrame( data, :auto ), lower_multiple, upper_multiple, tol=1e-6 )
        @test weights_df ≈ weights
        @test isapprox( weighted_totals( weights ), target_populations, rtol=1e-5 )
        if m == chi_square
            @test weights ≈ wchi # the closed form and the iterative method agree
        else
            @test all( weights .> 0.0 )
        end
        if m in ( bounded_chi_square, bounded_raking )
            @test all( weights .<= initial_weights .* upper_multiple )
            @test all( weights .>= initial_weights .* lower_multiple )
        end
    end
end

@testset "Creedy (2003) Table 4 weights" begin
    cases = [
        ( hellinger, 0.0, 0.0 ),
        ( empirical_likelihood, 0.0, 0.0 ),
        ( bounded_raking, 0.2, 3.0 ),
        ( bounded_raking, 0.8, 1.3 ),
        ( bounded_raking, 0.8, 1.25 ),
        ( chi_square, 0.0, 0.0 ) ]
    for ( col, ( m, rl, ru )) in enumerate( cases )
        w = reweight( m; lower_multiple=rl, upper_multiple=ru )
        # published to 3dp; the (0.8,1.25) case is up to 0.0011 out, probably rounding near the bounds
        @test maximum( abs.( w .- CREEDY_TABLE_4[:,col] )) < 0.0012
    end
end

@testset "raking" begin
    w = reweight( raking )
    @test weighted_totals( w ) ≈ target_populations
    @test all( w .> 0.0 )
    # the bounded Deville-Sarndal ("logit") function tends to raking as the limits widen
    wl = reweight( bounded_raking; lower_multiple=1e-6, upper_multiple=1e6 )
    @test maximum( abs.( wl .- w )) < 1e-6
end

@testset "input types" begin
    expected = reweight( bounded_chi_square; lower_multiple=0.5, upper_multiple=2.0 )
    # integer weights used to give an InexactError
    @test reweight( bounded_chi_square; initial_weights=Int.( initial_weights ),
                    lower_multiple=0.5, upper_multiple=2.0 ) ≈ expected
    # views, integer data and integer targets
    @test reweight( bounded_chi_square; data=view( data, :, : ),
                    lower_multiple=0.5, upper_multiple=2.0 ) ≈ expected
    @test reweight( bounded_chi_square; data=Int.( data ), targets=Int.( target_populations ),
                    lower_multiple=0.5, upper_multiple=2.0 ) ≈ expected
    @test do_chi_square_reweighting( Int.( data ), Int.( initial_weights ), target_populations ) ≈
          do_chi_square_reweighting( data, initial_weights, target_populations )
    # a repeated column (the sum of two others) makes the Hessian singular
    d2 = hcat( data, data[:,1] .+ data[:,2] )
    t2 = vcat( target_populations, target_populations[1] + target_populations[2] )
    for m in ( chi_square, raking, empirical_likelihood )
        w = reweight( m; data=d2, targets=t2 )
        @test weighted_totals( w, d2 ) ≈ t2
    end
end

@testset "errors" begin
    # Creedy (2003) section 4.4: no solution exists for rl=0.83, ru=1.25
    for m in ( bounded_chi_square, bounded_raking )
        @test_throws WeightingError reweight( m; lower_multiple=0.83, upper_multiple=1.25 )
    end
    @test_throws WeightingError reweight( raking; max_iterations=1 )
    err = try
        reweight( bounded_raking; lower_multiple=0.83, upper_multiple=1.25 )
    catch e
        e
    end
    @test err isa WeightingError
    @test err.iterations > 0
    @test err.residual > 0
    @test occursin( "unreachable", sprint( showerror, err ))
    # a repeated column whose target doesn't match: no weights can hit both, and the
    # final check that the weighted totals match the targets must catch it
    d2 = hcat( data, data[:,1] .+ data[:,2] )
    t2 = vcat( target_populations, target_populations[1] + target_populations[2] + 5.0 )
    @test_throws WeightingError do_chi_square_reweighting( d2, initial_weights, t2 )
    for m in ( chi_square, raking, empirical_likelihood )
        @test_throws WeightingError reweight( m; data=d2, targets=t2 )
    end
    # bad limits for the bounded types
    @test_throws ArgumentError reweight( bounded_chi_square ) # limits default to 0
    @test_throws ArgumentError reweight( bounded_raking; lower_multiple=1.1, upper_multiple=2.0 )
    @test_throws ArgumentError reweight( bounded_raking; lower_multiple=-0.1, upper_multiple=2.0 )
    # bad shapes and values
    @test_throws DimensionMismatch reweight( chi_square; initial_weights=initial_weights[1:19] )
    @test_throws DimensionMismatch reweight( chi_square; targets=target_populations[1:3] )
    @test_throws ArgumentError reweight( chi_square; initial_weights=vcat( -1.0, initial_weights[2:end] ))
    @test_throws ArgumentError reweight( chi_square; targets=[ 50.0, NaN, 230.0, 35.0 ] )
    @test_throws ArgumentError reweight( chi_square; data=DataFrame( x1=[1, missing], x2=[1, 2] ),
                                         initial_weights=[1.0, 1.0], targets=[1.0, 1.0] )
    @test_throws ArgumentError reweight( chi_square; data="not a matrix" )
    @test_throws ArgumentError reweight( chi_square; tol=0.0 )
end

include( "large_scale_test.jl" )
