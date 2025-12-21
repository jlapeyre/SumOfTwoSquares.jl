using SumOfTwoSquares
using Test

@testset "SumOfTwoSquares.jl" begin
    n = 10^4
    for i in 0:n
        res = sum_two_squares_one(i)
        res === nothing && continue
        (x, y) = res
        @test x^2 + y^2 == i
    end
end

# All i are s.t. i^2 > typemax(Int64)
@testset "promote Int64" begin
    n = 10^4
    n0 = 10^12
    for i in n0:n0+n
        res = sum_two_squares_one(i)
        res === nothing && continue
        (x, y) = res
        @test x^2 + y^2 == i
    end
end

@testset "promote Int128" begin
    n = 10^2
    n0 = Int128(10)^22
    for i in n0:n0+n
        res = sum_two_squares_one(i)
        res === nothing && continue
        (x, y) = res
        @test x^2 + y^2 == i
    end
end
