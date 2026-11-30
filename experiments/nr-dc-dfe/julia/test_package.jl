using Test, RFImpairmentsModels, Statistics
@testset "DC integration / deterministic cross-language reference" begin
    for T in (Float32,Float64)
        x=Complex{T}[1+2im,-3+4im,0]; old=copy(x); d=Complex{T}(0.125,-0.25); m=initDCOffset(real(d),imag(d)); y=similar(x)
        @test addDCOffset(x,m) == x .+ d
        @test eltype(addDCOffset(x,d)) == Complex{T}
        @test x==old
        @test addDCOffset!(y,x,m) === y
        @test y==x .+ d
        @test addDCOffset!(x,d) === x
        @test x==old .+ d
        @test addDCOffset(T[1,2],m)==Complex{T}[1+d,2+d]
        @test isempty(addDCOffset(Complex{T}[],m))
        @test_throws DimensionMismatch addDCOffset!(y[1:2],x,m)
    end
    @test_throws ArgumentError initDCOffset(Inf)
    @test_throws ArgumentError initDCOffset(NaN)
    @test_throws ArgumentError addDCOffset(ComplexF32[1],initDCOffset(1e100))
    x=ComplexF64[1,2,3]; @test_throws ArgumentError addDCOffset!(view(x,1:2),view(x,2:3),0.1)
    vectors=map(l->parse.(Float64,split(l,',')),readlines(joinpath(@__DIR__,"vectors.csv"))[2:end])
    c(j)=[complex(row[j],row[j+1]) for row in vectors]
    x=c(1); f=168000.; fs=122880000.; offset=7.
    @test addCFO(x,f,fs,offset) ≈ c(3) rtol=1e-12 atol=1e-12
    @test addIQMismatch(x,-25.,3*pi/180) ≈ c(5) rtol=1e-12 atol=1e-12
    @test addNonLinearPA(x,initNonLinearPA(:Rapp;power=-1,backOff=12,smoothness=3)) ≈ c(7) rtol=1e-12 atol=1e-12
    @test addDCOffset(x,initDCOffset(.125,-.25)) ≈ c(9) rtol=1e-12 atol=1e-12
    @test addPhaseNoise(x,initPhaseNoise(:Wiener;σ2=0.,seed=17)) ≈ x
    # Preserve audited CFO/IQ conventions; these are not silently reinterpreted.
    @test addCFO(x,0.,fs,offset)==x
    @test addIQMismatch(x,-Inf,0.) ≈ x
    @test addIQMismatch(x,-Inf,.2) ≈ x .* exp(-.1im)
    @test addIQMismatch(ComplexF64[1,im],0.,0.) ≈ ComplexF64[.5,1.5im]
end
@testset "Rapp and Linear PA regression" begin
    x=ComplexF64[.1+.2im,-.3+.4im,.5-.1im]
    v=sqrt(mean(abs2,x))*10^(12/20)
    ref=x./(1 .+ (abs.(x)./v).^6).^(1/6)
    @test addNonLinearPA(x,initNonLinearPA(:Rapp;power=mean(abs2,x),backOff=12,smoothness=3)) ≈ ref
    @test addNonLinearPA(x,initNonLinearPA(:Rapp;power=-1,backOff=12,smoothness=3)) ≈ ref
    @test addNonLinearPA(zeros(ComplexF64,3),initNonLinearPA(:Rapp;power=-1,backOff=12,smoothness=3)) == zeros(ComplexF64,3)
    @test addNonLinearPA(x,initNonLinearPA(:Linear;linearGain=2)) ≈ 2 .* x
    @test addNonLinearPA(x,initNonLinearPA(:Linear;linearGain=1)) == x
end
