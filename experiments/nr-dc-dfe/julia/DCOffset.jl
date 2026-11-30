# Include inside RFImpairmentsModels. No dependencies.
struct DCOffset{T<:AbstractFloat}
    d::Complex{T}
end
"""Constant additive complex DC in the same units as the input samples."""
function initDCOffset(d::Number)
    z = complex(float(d))
    isfinite(z) || throw(ArgumentError("DC must be finite"))
    return DCOffset(z)
end
initDCOffset(i::Real,q::Real) = initDCOffset(complex(promote(float(i),float(q))...))
function addDCOffset!(y::AbstractVector{Complex{T}}, x::AbstractVector, model::DCOffset) where {T<:AbstractFloat}
    axes(y) == axes(x) || throw(DimensionMismatch("input/output axes differ"))
    d = Complex{T}(model.d)
    isfinite(d) || throw(ArgumentError("DC not representable as finite output sample"))
    # Exact alias y===x supported. Overlapping distinct views are intentionally rejected.
    y !== x && Base.mightalias(y,x) && throw(ArgumentError("overlapping input/output views"))
    @inbounds for n in eachindex(y,x)
        y[n] = Complex{T}(x[n]) + d
    end
    return y
end
function addDCOffset(x::AbstractVector{Complex{T}},model::DCOffset) where {T<:AbstractFloat}
    addDCOffset!(similar(x),x,model)
end
function addDCOffset(x::AbstractVector{T},model::DCOffset) where {T<:AbstractFloat}
    addDCOffset!(similar(x,Complex{T}),x,model)
end
addDCOffset(x::AbstractVector,d::Number) = addDCOffset(x,initDCOffset(d))
addDCOffset!(y::AbstractVector,x::AbstractVector,d::Number) = addDCOffset!(y,x,initDCOffset(d))
addDCOffset!(x::AbstractVector{<:Complex},model::DCOffset) = addDCOffset!(x,x,model)
addDCOffset!(x::AbstractVector{<:Complex},d::Number) = addDCOffset!(x,x,initDCOffset(d))
