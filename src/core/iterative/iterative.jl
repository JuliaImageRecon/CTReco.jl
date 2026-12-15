"""
    CTReco.Iterative

The least-squares problem of CT for Tomograph.jl: [`CTProblem`](@ref) states it for an operator of
CTOperators.jl and line integrals, [`OrderedSubsets`](@ref) splits the operator into subsets of the
views, and Tomograph's `solve` solves the problem. It does not use AbstractImageReconstruction; the
reconstruction step `IterativeParameters` wraps it. CTReco exports its names.
"""
module Iterative

using Compat: @compat
using KernelAbstractions: KernelAbstractions as KA
using Tomograms
using CTOperators
using Tomograph
using LinearOperatorCollection: RowBlockOp, normalOperator

export CTProblem, OrderedSubsets
@compat public viewsubsets

include("subsets.jl")
include("problem.jl")

end
