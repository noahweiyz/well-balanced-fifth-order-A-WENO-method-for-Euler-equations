abstract type AbstractGrid end
struct Grid1D{T<:AbstractFloat} <: AbstractGrid
    xmin::T
    xmax::T
    NumofE::Int64
    Coordinates::Vector{T}
    EtoEmap::Matrix{Int64}
    Tlength::Vector{T}
end
function Grid1D(xmin::T,xmax::T,NumofE::Int64;Periodic::Bool=false) where {T<:AbstractFloat}
    #= Version: Julia v1.5.3-01
    Author: Ziyao Xu
    date: 2021-2-20, 2023-1-20
    Generate uniform 1D grid
    =#
    Coordinates = collect(T,range(xmin, xmax, length=NumofE+1))
    EtoEmap = [2*i+j for i=0:1,j=0:NumofE-1]
    if Periodic
        EtoEmap[1,1] = NumofE
        EtoEmap[2,end] = 1
    else
        EtoEmap[1,1] = -1
        EtoEmap[2,end] = -1
    end
    Tlength = diff(Coordinates)
    return Grid1D(xmin,xmax,NumofE,Coordinates,EtoEmap,Tlength)
end
