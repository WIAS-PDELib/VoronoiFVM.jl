##############################################################
# Nonzero Taylor coefficients of B(x) = x/(exp(x)-1), stored in reverse
# Horner order from the x^10 coefficient down to the coefficient of x.
const c1 = 1 / 47_900_160
const c2 = -1 / 1_209_600
const c3 = 1 / 30_240
const c4 = -1 / 720
const c5 = 1 / 12
const c6 = -1 / 2

"""
$(SIGNATURES)

Evaluate the Bernoulli function near zero by Horner's scheme using its Taylor
coefficients.

This internal polynomial representation avoids the loss of derivative
accuracy observed when the exponential formula is differentiated with
automatic differentiation at small `x`.
"""
function bernoulli_horner(x)
    y = x * c1
    y = x * y
    y = x * (c2 + y)
    y = x * y
    y = x * (c3 + y)
    y = x * y
    y = x * (c4 + y)
    y = x * y
    y = x * (c5 + y)
    y = x * (c6 + y)
    return y = 1 + y
end

# Below the small-argument threshold, use the Taylor polynomial to keep both
# values and automatic derivatives accurate. Above the large-argument
# threshold, asymptotic branches avoid overflow in exp. Both are tuned for
# Float64.
const bernoulli_small_threshold = 0.25
const bernoulli_large_threshold = 50.0
##############################################################
"""
$(SIGNATURES)

Bernoulli function ``B(x)=\\frac{x}{e^x-1}`` for exponentially fitted
upwinding, with the continuous extension ``B(0)=1``.

For `|x|` below `bernoulli_small_threshold`, a Taylor polynomial is used.
Although `x / expm1(x)` is accurate for the function value itself, its
automatic derivative suffers from cancellation in this interval. Outside the
small-argument interval, `x / expm1(x)` is evaluated directly. Beyond
`bernoulli_large_threshold` in magnitude, the asymptotic branches `B(x) ≈ -x`
for negative `x` and `B(x) ≈ 0` for positive `x` avoid overflow in `exp`.

The name `fbernoulli` avoids a clash with `Bernoulli` from
JuliaStats/Distributions.jl. See also the discussion in
[#117](https://github.com/WIAS-PDELib/VoronoiFVM.jl/issues/117).
"""
function fbernoulli(x)
    return if x < -bernoulli_large_threshold
        -x
    elseif x > bernoulli_large_threshold
        zero(x)
    elseif abs(x) < bernoulli_small_threshold
        @inline bernoulli_horner(x)
    else
        x / expm1(x)
    end
end

##############################################################

""" 
$(SIGNATURES)

Bernoulli function ``B(x)=\\frac{x}{e^x-1}`` and ``B(-x)``, evaluated
together for exponentially fitted upwinding.

In drift-diffusion fluxes one usually needs ``B(x)`` and ``B(-x)`` together,
and they can share the evaluation of the exponential. The second value is
computed using the identity ``B(-x) = B(x) + x``.

Return a tuple `(B(x), B(-x))`.

For the general approach to the implementation, see [`fbernoulli`](@ref).
"""
function fbernoulli_pm(x)
    return if x < -bernoulli_large_threshold
        -x, zero(x)
    elseif x > bernoulli_large_threshold
        zero(x), x
    elseif abs(x) < bernoulli_small_threshold
        @inline y = bernoulli_horner(x)
        y, x + y
    else
        y = x / expm1(x)
        y, x + y
    end
end

"""
    $(SIGNATURES)
    
Overwrite the dense square matrix `LU` with its non-pivoting LU factorization.

The unit lower triangular factor and the upper triangular factor share the
storage of `LU`. This is the Doolittle variant of Gaussian elimination and is
intended for the small local systems arising during assembly. No row
interchanges are performed, so a zero pivot is not handled.

Adapted from
<https://en.wikipedia.org/wiki/LU_decomposition#MATLAB_code_example>.
"""
@inline function doolittle_ludecomp!(LU)
    n = size(LU, 1)
    @inbounds for i in 1:n
        for j in 1:(i - 1)
            for k in 1:(j - 1)
                LU[i, j] -= LU[i, k] * LU[k, j]
            end
            LU[i, j] /= LU[j, j]
        end
        for j in i:n
            for k in 1:(i - 1)
                LU[i, j] -= LU[i, k] * LU[k, j]
            end
        end
    end
    return LU
end

"""
$(SIGNATURES)

Solve a linear system from a factorization created by
[`doolittle_ludecomp!`](@ref), overwriting the right-hand side `b` with the
solution.

Forward substitution uses the implicitly unit diagonal of the lower
triangular factor, followed by back substitution with the stored upper
triangular factor. Adapted from
<https://en.wikipedia.org/wiki/LU_decomposition#MATLAB_code_example>.
"""
@inline function doolittle_lusolve!(LU, b)
    n = length(b)
    # LU= L+U-I
    # find solution of Ly = b and store it in b
    @inbounds for i in 1:n
        for k in 1:(i - 1)
            b[i] -= LU[i, k] * b[k]
        end
    end
    # find solution of Ux = b and store it in b
    @inbounds for i in n:-1:1
        for k in (i + 1):n
            b[i] -= LU[i, k] * b[k]
        end
        b[i] /= LU[i, i]
    end
    return b
end

"""
$(SIGNATURES)

Solve a small dense square system `A*x=b` without allocating and without
pivoting, using
[Doolittle's method](https://en.wikipedia.org/wiki/LU_decomposition#Doolittle_algorithm).

On return, `A` contains its LU factorization and `b` contains `x`.
Because no pivoting is performed, this method should only be used for systems
for which the elimination is known to be stable. The three-argument method
uses a pivoted factorization instead.
"""
@inline function inplace_linsolve!(A, b)
    doolittle_ludecomp!(A)
    return doolittle_lusolve!(A, b)
end

"""
$(SIGNATURES)

Solve a dense square system `A*x=b` in place using the pivoted LU
factorization from RecursiveFactorization.jl.

On return, `A` contains its LU factorization and `b` contains `x`. `ipiv` is
caller-provided integer pivot storage with the same length as `b`; supplying
it keeps the factorization allocation-free.
"""
@inline function inplace_linsolve!(A, b, ipiv)
    return LinearAlgebra.ldiv!(RecursiveFactorization.lu!(A, ipiv, Val(true), Val(false)), b)
end
