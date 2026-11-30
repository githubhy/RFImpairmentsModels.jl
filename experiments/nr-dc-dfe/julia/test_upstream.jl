# Run from a Julia project with the audited RFImpairmentsModels.jl installed.
using Test, RFImpairmentsModels, Statistics
@testset "upstream convention probes" begin
    x=ComplexF64[1,im,-1,-im]; f=100.;fs=1000.;p=2.
    @test addCFO(x,f,fs,p) ≈ x .* exp.(2im*pi*f/fs .* (collect(0:3).+p))
    @test addCFO(x,0.,fs,p) == x # p is not initial phase in radians
    @test addIQMismatch(x,-Inf,0.) ≈ x
    @test addIQMismatch(x,0.,0.) ≈ ComplexF64[.5,1.5im,-.5,-1.5im]
    @test addIQMismatch(x,-Inf,.2) ≈ x .* exp(-.1im)
    @test addPhaseNoise(x,initPhaseNoise(:Wiener;σ2=0.,seed=17)) ≈ x
    v=sqrt(mean(abs2,x))*10^(12/20); @test addNonLinearPA(x,initNonLinearPA(:Rapp;power=-1,backOff=12,smoothness=3)) ≈ x ./ (1 .+ (abs.(x)./v).^6).^(1/6)
    @test addNonLinearPA(x,initNonLinearPA(:Linear;linearGain=2)) == x # known defect
    @test_throws UndefVarError addNonLinearPA(x,initNonLinearPA(:Rapp;power=1.,backOff=12,smoothness=3))
end
