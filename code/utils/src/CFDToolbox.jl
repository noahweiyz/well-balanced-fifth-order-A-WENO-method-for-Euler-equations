function WENO5Interpolation(v1::T,v2::T,v3::T,v4::T,v5::T) where {T<:Real}
    #= Version: Julia v1.6
       Author: Ziyao Xu
       date: 2022-3-9
       5th order WENO interpolation of the point value u_{j+1/2}^{-} from the point values
       u_{j-2}, u_{j-1}, u_{j}, u_{j+1}, u_{j+2} at the points
       x_{j-2}, x_{j-1}, x_{j}, x_{j+1}, x_{j+2}
       The formula for the other side follows from mirror symmetry
    =#
    u₁=one(T)*3/8*v1-one(T)*5/4*v2+one(T)*15/8*v3
    u₂=-one(T)*1/8*v2+one(T)*3/4*v3+one(T)*3/8*v4
    u₃=one(T)*3/8*v3+one(T)*3/4*v4-one(T)*1/8*v5
    γ₁=one(T)*1/16
    γ₂=one(T)*5/8
    γ₃=one(T)*5/16
    ϵ=one(T)*1e-10
    β₁=one(T)*13/12*(v1-2*v2+v3)^2+one(T)*1/4*(v1-4*v2+3*v3)^2
    β₂=one(T)*13/12*(v2-2*v3+v4)^2+one(T)*1/4*(v2-v4)^2
    β₃=one(T)*13/12*(v3-2*v4+v5)^2+one(T)*1/4*(3*v3-4*v4+v5)^2
    w₁=γ₁/(ϵ+β₁)^2
    w₂=γ₂/(ϵ+β₂)^2
    w₃=γ₃/(ϵ+β₃)^2
    w=w₁+w₂+w₃
    w₁=w₁/w
    w₂=w₂/w
    w₃=w₃/w
    return w₁*u₁+w₂*u₂+w₃*u₃
end
function CentralDifferences(v1::T,v2::T,v3::T,v4::T,v5::T,v6::T,Δx::S) where {T,S} # Used in (2r-1)-th order alternative FD-WENO, r=3
    v2x=one(T)*1/48*(-5*v1 + 39*v2 - 34*v3 - 34*v4 + 39*v5 - 5*v6)/Δx^2
    v4x=one(T)*1/2*(v1 - 3*v2 + 2*v3 + 2*v4 - 3*v5 + v6)/Δx^4
    return v2x,v4x
end
