using Test
include("DCOffset.jl")
@testset "DCOffset API" begin
    for T in (Float32,Float64)
        x=Complex{T}[1+2im,-3+4im,0]; d=Complex{T}(0.125,-0.25); m=initDCOffset(real(d),imag(d)); old=copy(x)
        @test addDCOffset(x,m) == x .+ d
        @test eltype(addDCOffset(x,d)) == Complex{T}
        @test x==old
        y=similar(x); @test addDCOffset!(y,x,m) === y; @test y==x .+ d
        @test addDCOffset!(x,d) === x; @test x==old .+ d
        @test addDCOffset(T[1,2],m)==Complex{T}[1+d,2+d]
        @test isempty(addDCOffset(Complex{T}[],m))
        @test_throws DimensionMismatch addDCOffset!(y[1:2],x,m)
    end
    @test_throws ArgumentError initDCOffset(Inf)
    @test_throws ArgumentError initDCOffset(NaN)
    @test_throws ArgumentError addDCOffset(ComplexF32[1],initDCOffset(1e100))
    x=ComplexF64[1,2,3]; @test_throws ArgumentError addDCOffset!(view(x,1:2),view(x,2:3),0.1)
end
