module SumOfTwoSquares

import Primes

export is_sum_two_squares, SumOfSquares, r2,
    tonelli_shanks, cornacchia_prime, sum_two_squares_one, sum_two_squares_one_checked

# Code in timeoutcall.jl is ok-ish. But we don't have a good way to apply it yet.
# Using a timeout for all calls to `factor` adds a minimum overhead of > 1 microsecond
# This overhead can be 20x the time needed to factor, say, an `Int64`.
# include("timeoutcall.jl")

"""
    is_sum_of_two_squares(n::Integer)::Bool

Return `true` if and only if `n` can be be written as the sum
of the squares of two non-negative integers.

That is, `n == x^2 + y^2`, where `x ≥ 0, y ≥ 0`.
"""
function is_sum_two_squares(n::Integer)
    for (fac, mult) in Primes.eachfactor(n)
        mod(fac, 4) == 3 && isodd(mult) && return false
    end
    return true
end

# This could really use a better name
"""
    SumOfSquares{T<:Integer}

Struct for iterating over all integers between `n0` and `n`, inclusive,
that can be written as the sum of two squares.

# Fields
```
n0::T = 0
n::T
```
"""
struct SumOfSquares{T}
    n0::T
    n::T

    function SumOfSquares(n0::T, n::T) where T <: Integer
        n0 >= 0 || throw(DomainError(n0))
        n >= 0 || throw(DomainError(n))
        n >= n0 || throw(ErrorException("n must be >= n0"))
        new{T}(n0, n)
    end
end

SumOfSquares(n::Integer) = SumOfSquares(0, n)

function Base.iterate(p::SumOfSquares)
    return (p.n0, p.n0)
end

function Base.iterate(p::SumOfSquares, state)
    i = state
    while true
        i += 1
        if is_sum_two_squares(i)
            return (i, i)
        end
        if i > p.n
            return nothing
        end
    end
end

Base.eltype(::Type{SumOfSquares{T}}) where T = T
Base.IteratorSize(::SumOfSquares) = Base.SizeUnknown()

# https://en.wikipedia.org/wiki/Sum_of_squares_function
"""
    r2(K::Integer)

Return the number of pairs `(x, y)` of integers such that `x^2 + y^2 == K`.

Different order is counted. Negative values are counted.
"""
function r2(K::Integer)
    prod = 1
    for (p,e) in Primes.eachfactor(K)
        pmod4 = p % 4
        if pmod4 == 3 && isodd(e)
            return 0
        end
        if pmod4 == 1
            prod *= (e + 1)
        end
    end
    return 4 * prod
end

mulmod(a, b, p) = mod(widemul(a, b), p)
pmod2(a, p) = mulmod(a, a, p)

# Tonelli–Shanks algorithm
# Solve for r: r^2 ≡ a (mod p), where p is an odd prime
# Return `nothing` if no root exists.

"""
    tonelli_shanks(a::Integer, p::Integer)

Solve `r^2 ≡ a (mod p)`, where `p` is an odd prime, for `r`.

If no solution exists, return `nothing`. The output type may be
a widened input type.
"""
function tonelli_shanks(a::Integer, p::Integer)
    a = mod(a, p)
    a == 0 && return 0
    p == 2 && return a
    if powermod(a, (p-1) ÷ 2, p) != 1
        return nothing
    end
#    _tonelli_shanks(a, p)
    q = p - 1
    s = 0
    while iseven(q); q ÷= 2; s += 1; end
    z = 2
    pm1 = p - 1
    pm1d2 = pm1 ÷ 2
    while powermod(z, pm1d2, p) != pm1
        z += 1
    end
    c = powermod(z, q, p)
    x = powermod(a, (q + 1) ÷ 2, p)
    t = powermod(a, q, p)
    m = s
    while t != 1
        i = 1
        t2i = pmod2(t, p)
        while t2i != 1
            i += 1
            t2i = pmod2(t2i, p)
            i == m && return nothing
        end
        b = powermod(c, 1 << (m - i - 1), p)
        x = mulmod(x, b, p)
        t = mod(widemul(t, b) % p * b, p)
        c = pmod2(b, p)
        m = i
    end
    return x
end

# @code_warntype shows this is worse than inlining the same code
# function _tonelli_shanks(a, p)
#     q = p - 1
#     s = 0
#     while iseven(q); q ÷= 2; s += 1; end
#     z = 2
#     pm1 = p - 1
#     pm1d2 = pm1 ÷ 2
#     while powermod(z, pm1d2, p) != pm1
#         z += 1
#     end
#     c = powermod(z, q, p)
#     x = powermod(a, (q + 1) ÷ 2, p)
#     t = powermod(a, q, p)
#     m = s
#     while t != 1
#         i = 1
#         t2i = pmod2(t, p)
#         while t2i != 1
#             i += 1
#             t2i = pmod2(t2i, p)
#             i == m && return nothing
#         end
#         b = powermod(c, 1 << (m - i - 1), p)
#         x = mulmod(x, b, p)
#         t = mod(widemul(t, b) % p * b, p)
#         c = pmod2(b, p)
#         m = i
#     end
#     return x
# end

# Cornacchia’s algorithm
# for prime p ≡ 1 (mod 4): find p = a^2 + b^2
"""
    cornacchia_prime(p::Integer)

Solve `p == a^2 + b^2` for `a` and `b` given prime `p` satisfying  `p ≡ 1 (mod 4)`.

If no solution exists, return `nothing`. This uses Cornacchia’s algorithm.
"""
function cornacchia_prime(p::Integer)
    @assert p % 4 == 1
    t = tonelli_shanks(p - 1, p)  # sqrt(-1) mod p
    t === nothing && return nothing
    _cornacchia_prime(p, t)
end

# Function barrier
function _cornacchia_prime(p, t)
    r0, r1 = p, t
    while r1 * r1 > p
        r0, r1 = r1, mod(r0, r1)
    end
    a = r1
    b2 = p - a * a
    b2 < 0 && return nothing
    b = isqrt(b2)
    return b*b == b2 ? (abs(a), b) : nothing
end

"""
    sum_two_squares_one(K::Integer)

Return `(x, y)` such that `x^2 + y^2 == K`, where `x ≥ 0, y ≥ 0`.

If no solution exists, return `nothing`.
"""
function sum_two_squares_one(K::T) where  T <: Integer
    K ≤ 0 && return nothing
    # Gaussian accumulator
    X, Y = one(T), zero(T)
    # Handle each prime
    g = one(T)
    for (p, e) in Primes.eachfactor(K)
        # Existence check
        if p % 4 == 3 && isodd(e)
            return nothing
        end
        if p == 2
            u, v = one(T), one(T)  # 2 = (1+i)(1−i), take 1+i
            gx, gy = gpow(u, v, e)
            X, Y = gmul(X, Y, gx, gy)
        elseif p % 4 == 1
            ab = cornacchia_prime(p)
            ab === nothing && return nothing  # should not happen
            a, b = T(ab[1]), T(ab[2])
            gx, gy = gpow(a, b, e)
            X, Y = gmul(X, Y, gx, gy)
        else
            # p ≡ 3 mod 4, exponent e is even.
            # Multiply by g = ∏ p^(e/2) for p ≡ 3 mod 4
            g *= p^(e ÷ 2)
        end
    end
    return (abs(X)*g, abs(Y)*g)
end

"""
    sum_two_squares_one_checked(K::Integer)

Call `sum_two_squares_one` and verify the solution before returning it.
"""
function sum_two_squares_one_checked(K::Integer)
    res = sum_two_squares_one(K)
    res === nothing && return nothing
    (x, y) = res
    @assert x^2 + y^2 == K
    (x, y)
end

# Multiplication and power for gaussian integers, decomposed
gmul(a, b, c, d) = (a*c - b*d, a*d + b*c)

# Raise gaussian integer (a, b) to power e
function gpow(a::T, b::T, e::Integer) where T <: Integer
    x, y = one(T), zero(T)
    u, v = a, b
    k = e
    while k > 0
        if k & 1 == 1
            x, y = gmul(x, y, u, v)
        end
        u, v = gmul(u, v, u, v)
        k >>= 1
    end
    return (x, y)
end

# This seems to be slower than `gpow` above.
# function gpow_new(a::T, b::T, e::Integer) where T <: Integer
#     res = Complex(a, b)^e
#     (real(res), imag(res))
# end

# This incurs a large overhead for many numbers.
# More careful logic would make this better.
# But some of this would involve modifying Primes.factor
function factor_with_timeout(n::Integer; timeout::Real=0.5)
    ch = Channel{Any}(1)
    task = @async try
        put!(ch, Primes.factor(n))
    catch e
        put!(ch, e)
    end
    deadline = time() + timeout
    while time() < deadline
        if isready(ch)
            r = take!(ch)
            if r isa Exception; rethrow(r); end
            return r
        end
        yield()
    end
    # Try to stop the task; safe to ignore if it already finished
    schedule(task, InterruptException(), error = true)
    return nothing
end


end # module SumOfTwoSquares
