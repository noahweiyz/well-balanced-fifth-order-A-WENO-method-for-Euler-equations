function eigvalsmax(Val_U::AbstractArray{T},γ::T)::Tuple{T,T} where {T}
    # compute the max norm of the x and y direction eigenvalues of the 2D Euler.
    λₘₐₓ=zero(T)
    μₘₐₓ=zero(T)
    for i=1:size(Val_U,1), j=1:size(Val_U,2)
        ρ=Val_U[i,j,1]
        m=Val_U[i,j,2]
        n=Val_U[i,j,3]
        E=Val_U[i,j,4]
        c=sqrt(abs(γ*(γ-1)*(E-(m^2+n^2)/ρ/2)/ρ))
        if isnan(c)
            error("c is NaN")
        end
        u=m/ρ
        v=n/ρ
        λₘₐₓ=max(λₘₐₓ,abs(u)+c)
        μₘₐₓ=max(μₘₐₓ,abs(v)+c)
    end
    return λₘₐₓ,μₘₐₓ
end

function Utof(Val_U::AbstractArray{T},γ::T)::AbstractArray{T} where {T}
    Val_f=similar(Val_U)
    for i=1:size(Val_U,1), j=1:size(Val_U,2)
        ρ=Val_U[i,j,1]
        m=Val_U[i,j,2]
        n=Val_U[i,j,3]
        E=Val_U[i,j,4]
        p=(γ-1)*(E-(m^2+n^2)/ρ/2)
        Val_f[i,j,1]=m
        Val_f[i,j,2]=m^2/ρ+p
        Val_f[i,j,3]=m*n/ρ
        Val_f[i,j,4]=(E+p)*m/ρ
    end
    return Val_f
end
function Utof_modified(ρ::T,m::T,n::T,E::T,γ::T)::Tuple{T,T,T,T} where {T}
    p=(γ-1)*(E-(m^2+n^2)/ρ/2)
    f1=m
    f2=m^2/ρ+p
    f3=m*n/ρ
    f4=(E+p)/ρ
    return f1,f2,f3,f4
end

function Utog(Val_U::AbstractArray{T},γ::T)::AbstractArray{T} where {T}
    Val_g=similar(Val_U)
    for i=1:size(Val_U,1), j=1:size(Val_U,2)
        ρ=Val_U[i,j,1]
        m=Val_U[i,j,2]
        n=Val_U[i,j,3]
        E=Val_U[i,j,4]
        p=(γ-1)*(E-(m^2+n^2)/ρ/2)
        Val_g[i,j,1]=n
        Val_g[i,j,2]=m*n/ρ
        Val_g[i,j,3]=n^2/ρ+p
        Val_g[i,j,4]=(E+p)*n/ρ
    end
    return Val_g
end
function Euler2DCharDecomp1(ρ::T,m::T,n::T,E::T,γ::T)::Tuple{Matrix{T},Matrix{T}}  where {T}
    #= Version: Julia v1.9
       Author: Yuanzhe Wei
       date: 2025-6-7
       Purpose: The characteristic decompisition of 2D Euler equations in x-direction
    =#
    u=m/ρ
    v=n/ρ
    p=(γ-1)*(E-(m^2+n^2)/ρ/2)
    c=sqrt(abs(γ*p/ρ))
    H=(E+p)/ρ
    # eigen-decomposition R⁻¹*F′*R=Λ
    R=Array{T,2}(undef,4,4)
    R⁻¹=Array{T,2}(undef,4,4)
    R[1,1] = one(T)
    R[1,2] = one(T)
    R[1,3] = zero(T)
    R[1,4] = one(T)
    R[2,1] = u-c
    R[2,2] = u
    R[2,3] = zero(T)
    R[2,4] = u+c
    R[3,1] = v
    R[3,2] = v
    R[3,3] = one(T)
    R[3,4] = v
    R[4,1] = H-u*c
    R[4,2] = (u^2+v^2)/2
    R[4,3] = v
    R[4,4] = H+u*c
    q=u^2+v^2
    β=(γ-1)/c^2

    R⁻¹[1,1] = β*q/4+u/2/c
    R⁻¹[1,2] = -(β*u+1/c)/2
    R⁻¹[1,3] = -β*v/2
    R⁻¹[1,4] = β/2
    R⁻¹[2,1] = one(T)-β*q/2
    R⁻¹[2,2] = β*u
    R⁻¹[2,3] = β*v
    R⁻¹[2,4] = -β
    R⁻¹[3,1] = -v
    R⁻¹[3,2] = zero(T)
    R⁻¹[3,3] = one(T)
    R⁻¹[3,4] = zero(T)
    R⁻¹[4,1] = β*q/4-u/2/c
    R⁻¹[4,2] = -(β*u-1/c)/2
    R⁻¹[4,3] = -β*v/2
    R⁻¹[4,4] = β/2
    return R,R⁻¹
end
function Euler2DCharDecomp2(ρ::T,m::T,n::T,E::T,γ::T)::Tuple{Matrix{T},Matrix{T}}  where {T}
    #= Version: Julia v1.9
       Author: Yuanzhe Wei
       date: 2025-6-7
       Purpose: The characteristic decompisition of 2D Euler equations in y-direction
    =#
    u=m/ρ
    v=n/ρ
    p=(γ-1)*(E-(m^2+n^2)/ρ/2)
    c=sqrt(abs(γ*p/ρ))
    H=(E+p)/ρ
    # eigen-decomposition Q⁻¹*G′*Q=Λ
    Q=Array{T,2}(undef,4,4)
    Q⁻¹=Array{T,2}(undef,4,4)
    Q[1,1] = one(T)
    Q[1,2] = one(T)
    Q[1,3] = zero(T)
    Q[1,4] = one(T)
    Q[2,1] = u
    Q[2,2] = u
    Q[2,3] = one(T)
    Q[2,4] = u
    Q[3,1] = v-c
    Q[3,2] = v
    Q[3,3] = zero(T)
    Q[3,4] = v+c
    Q[4,1] = H-v*c
    Q[4,2] = (u^2+v^2)/2
    Q[4,3] = u
    Q[4,4] = H+v*c
    q=u^2+v^2
    β=(γ-1)/c^2

    Q⁻¹[1,1] = β*q/4+v/2/c
    Q⁻¹[1,2] = -β*u/2
    Q⁻¹[1,3] = -(β*v+1/c)/2
    Q⁻¹[1,4] = β/2
    Q⁻¹[2,1] = one(T)-β*q/2
    Q⁻¹[2,2] = β*u
    Q⁻¹[2,3] = β*v
    Q⁻¹[2,4] = -β
    Q⁻¹[3,1] = -u
    Q⁻¹[3,2] = one(T)
    Q⁻¹[3,3] = zero(T)
    Q⁻¹[3,4] = zero(T)
    Q⁻¹[4,1] = β*q/4-v/2/c
    Q⁻¹[4,2] = -β*u/2
    Q⁻¹[4,3] = -(β*v-1/c)/2
    Q⁻¹[4,4] = β/2
    return Q,Q⁻¹
end

function UtoV(U::AbstractArray{T},γ::T,Φ::AbstractMatrix{T})::AbstractArray{T} where {T}
    # Transform the conservative variables U=(ρ,m,n,E) to equilibrium variables V=(s,m,n,Q), where
    # Q=(m^2+n^2)/ρ^2/2+(γ/(γ-1))*s*ρ^(γ-1)+ϕ, γ is the ratio of specific heat, Φ is the gravitational filed matrix.
    # At isentropic equilibria, s=constant, m=constant, Q=constant.
    V=similar(U)
    for i=1:size(U,1), j=1:size(U,2)
        ρ=U[i,j,1]
        m=U[i,j,2]
        n=U[i,j,3]
        E=U[i,j,4]
        ϕ=Φ[i,j]
        p=(γ-1)*(E-(m^2+n^2)/ρ/2)
        s=p/ρ^γ
        Q=(m^2+n^2)/ρ^2/2+γ/(γ-1)*s*ρ^(γ-1)+ϕ
        V[i,j,1]=s
        V[i,j,2]=m
        V[i,j,3]=n
        V[i,j,4]=Q
    end
    return V
end

function UtoMach(Val_U::AbstractArray{T},γ::T)::AbstractMatrix{T} where {T}
    Mach=zeros(T,size(Val_U,1),size(Val_U,2))
    for i=1:size(Val_U,1), j=1:size(Val_U,2)
        ρ=Val_U[i,j,1]
        m=Val_U[i,j,2]
        n=Val_U[i,j,3]
        E=Val_U[i,j,4]
        p=(γ-1)*(E-(m^2+n^2)/ρ/2)
        c=sqrt(abs(γ*p/ρ))
        u=m/ρ
        v=n/ρ
        Mach[i,j]=sqrt(u^2+v^2)/c
    end
    return Mach
end

function VtoU(s::T,m::T,n::T,Q::T,γ::T,ϕ::T,σ)::Tuple{T,T,T,T} where {T}
    # Transform the equilibrium variables (s,m,n,Q) to the conservative variables (ρ,m,n,E), where
    # Q=1/2*(u^2+v^2)+s*γ/(γ-1)*ρ^(γ-1)+ϕ, γ is the ratio of specific heat.
    # ϕ is the gravitational filed.
    # σ=1: supersonic regime, σ=-1: subsonic regime, σ=0: transonic point, resp. ,
    # where σ=sign(Mach-1), Mach=|u|/c is the Mach number.
    # At equilibria, s=constant, m=constant, Q=constant.
    f_min=(1/2+1/(γ-1))*(γ*s)^(2/(γ+1))*(m^2+n^2)^((γ-1)/(γ+1))
    if sqrt(abs(Q-ϕ-f_min))<=eps(one(T))*100
        ρ=((m^2+n^2)/(γ*s))^(1/(γ+1))
        E=(m^2+n^2)/2/ρ+s*ρ^γ/(γ-1)
    elseif abs((m^2+n^2)/s) ≤ eps(one(T))
        ρ=((Q-ϕ)*(γ-1)/γ/s)^(1/(γ-1))
        E=(m^2+n^2)/2/ρ+s*ρ^γ/(γ-1)
    elseif abs(s/(m^2+n^2)) ≤ eps(one(T))
        ρ=sqrt((m^2+n^2)/2/(Q-ϕ))
        E=(m^2+n^2)/2/ρ+s*ρ^γ/(γ-1)
    elseif σ>0 # supercritical
            ρ₂=((m^2+n^2)/(γ*s))^(1/(γ+1)) # critical value
            ρ₁=ρ₂/2
        while ((m^2+n^2)/2/ρ₁^2+s*γ/(γ-1)*ρ₁^(γ-1)+ϕ-Q<0)
            ρ₂=ρ₁
            ρ₁=ρ₁/2
        end
        IterMax=100
        IterCount=0
        while abs(ρ₁-ρ₂)>eps(one(T))*10
            if abs((m^2+n^2)/2/((ρ₁+ρ₂)/2)^2+s*γ/(γ-1)*((ρ₁+ρ₂)/2)^(γ-1)+ϕ-Q) ≤ eps(one(T))*1e3
                ρ₂=(ρ₁+ρ₂)/2
                ρ₁=ρ₂
            elseif (m^2+n^2)/2/((ρ₁+ρ₂)/2)^2+s*γ/(γ-1)*((ρ₁+ρ₂)/2)^(γ-1)+ϕ-Q<0
                ρ₂=(ρ₁+ρ₂)/2
            else
                ρ₁=(ρ₁+ρ₂)/2
            end
            IterCount+=1
            if IterCount>IterMax
                error("Bisection in supercritical region Iter exceeds IterMax")
            end
        end
        ρ=ρ₂
        E=(m^2+n^2)/2/ρ+s*ρ^γ/(γ-1)

    else # subcritical
        ρ₂=((Q-ϕ)/(γ*s)*(γ-1))^(1/(γ-1))
        ρ₁=((m^2+n^2)/(γ*s))^(1/(γ+1))
        IterMax=100
        IterCount=0
        while abs(ρ₁-ρ₂)>eps(one(T))*10
            if abs((m^2+n^2)/2/((ρ₁+ρ₂)/2)^2+s*γ/(γ-1)*((ρ₁+ρ₂)/2)^(γ-1)+ϕ-Q) ≤ eps(one(T))*10
                ρ₂=(ρ₁+ρ₂)/2
                ρ₁=ρ₂
            elseif (m^2+n^2)/2/((ρ₁+ρ₂)/2)^2+s*γ/(γ-1)*((ρ₁+ρ₂)/2)^(γ-1)+ϕ-Q<0
                ρ₁=(ρ₁+ρ₂)/2
            else
                ρ₂=(ρ₁+ρ₂)/2
            end
            IterCount+=1
            if IterCount>IterMax
                error("Bisection in subcritical region Iter exceeds IterMax")
            end
        end
        ρ=ρ₂
        E=(m^2+n^2)/2/ρ+s*ρ^γ/(γ-1)
    end
    return ρ,m,n,E
end

function Euler2DEquilJacobian(ρ::T,m::T,n::T,E::T,γ::T)::Tuple{Matrix{T},Matrix{T}}  where {T}
    #= Version: Julia v1.9
       Author: Yuanzhe Wei
       date: 2025-6-7
       Purpose: The Jacobian matrix of equilibrium mapping ∂V∂u and ∂V∂u⁻¹
    =#
    ∂V∂u = zeros(T,4,4)
    ∂V∂u⁻¹ = zeros(T,4,4)
    ∂V∂u[1,1] = one(T)/2*(-1+γ)*ρ^(-2-γ)*((m^2+n^2)*(1+γ)-2*E*γ*ρ)
    ∂V∂u[1,2] = -m*(-1+γ)*ρ^(-1-γ)
    ∂V∂u[1,3] = -n*(-1+γ)*ρ^(-1-γ)
    ∂V∂u[1,4] = (-1+γ)*ρ^(-γ)
    ∂V∂u[2,1] = zero(T)
    ∂V∂u[2,2] = one(T)
    ∂V∂u[2,3] = zero(T)
    ∂V∂u[2,4] = zero(T)
    ∂V∂u[3,1] = zero(T)
    ∂V∂u[3,2] = zero(T)
    ∂V∂u[3,3] = one(T)
    ∂V∂u[3,4] = zero(T)
    ∂V∂u[4,1] = ((m^2+n^2)*(-1+γ)-E*γ*ρ)/ρ^3
    ∂V∂u[4,2] = (m-m*γ)/ρ^2
    ∂V∂u[4,3] = (n-n*γ)/ρ^2
    ∂V∂u[4,4] = γ/ρ
    D = (m^2+n^2)*(-2+γ-γ^2)+2*E*(-1+γ)*γ*ρ
    ∂V∂u⁻¹[1,1] = -(2*γ*ρ^(2+γ))/((-1+γ)*D)
    ∂V∂u⁻¹[1,2] = -2*m*ρ/D
    ∂V∂u⁻¹[1,3] = -2*n*ρ/D
    ∂V∂u⁻¹[1,4] = 2*ρ^3/D
    ∂V∂u⁻¹[2,1] = zero(T)
    ∂V∂u⁻¹[2,2] = one(T)
    ∂V∂u⁻¹[2,3] = zero(T)
    ∂V∂u⁻¹[2,4] = zero(T)
    ∂V∂u⁻¹[3,1] = zero(T)
    ∂V∂u⁻¹[3,2] = zero(T)
    ∂V∂u⁻¹[3,3] = one(T)
    ∂V∂u⁻¹[3,4] = zero(T)
    ∂V∂u⁻¹[4,1] = (2*ρ^γ*((m^2+n^2)*(-1+γ)-E*γ*ρ))/((-1+γ)*D)
    ∂V∂u⁻¹[4,2] = (-m*((m^2+n^2)*(-1+γ)^2-2*E*(-2+γ)*γ*ρ))/(ρ*D)
    ∂V∂u⁻¹[4,3] = (-n*((m^2+n^2)*(-1+γ)^2-2*E*(-2+γ)*γ*ρ))/(ρ*D)
    ∂V∂u⁻¹[4,4] = (ρ*(-(m^2+n^2)*(1+γ)+2*E*γ*ρ))/D
    return ∂V∂u,∂V∂u⁻¹
end

function FluxLxF1(ρ⁻::T,m⁻::T,n⁻::T,E⁻::T,ρ⁺::T,m⁺::T,n⁺::T,E⁺::T,γ::T,λₘₐₓ::T)::Tuple{T,T,T,T} where {T}
    # Global Lax-Friedrichs flux, x-direction
    u⁻=m⁻/ρ⁻
    u⁺=m⁺/ρ⁺
    v⁻=n⁻/ρ⁻
    v⁺=n⁺/ρ⁺
    p⁻=(E⁻-one(T)/2*(m⁻^2+n⁻^2)/ρ⁻)*(γ-1)
    p⁺=(E⁺-one(T)/2*(m⁺^2+n⁺^2)/ρ⁺)*(γ-1)
    f̂₁=(m⁻+m⁺-λₘₐₓ*(ρ⁺-ρ⁻))/2
    f̂₂=((ρ⁻*u⁻^2+p⁻)+(ρ⁺*u⁺^2+p⁺)-λₘₐₓ*(m⁺-m⁻))/2
    f̂₃=((ρ⁻*u⁻*v⁻)+(ρ⁺*u⁺*v⁺)-λₘₐₓ*(n⁺-n⁻))/2
    f̂₄=((E⁻+p⁻)*u⁻+(E⁺+p⁺)*u⁺-λₘₐₓ*(E⁺-E⁻))/2
    return f̂₁,f̂₂,f̂₃,f̂₄
end

function FluxLxF2(ρ⁻::T,m⁻::T,n⁻::T,E⁻::T,ρ⁺::T,m⁺::T,n⁺::T,E⁺::T,γ::T,μₘₐₓ::T)::Tuple{T,T,T,T} where {T}
    # Global Lax-Friedrichs flux, y-direction
    u⁻=m⁻/ρ⁻
    u⁺=m⁺/ρ⁺
    v⁻=n⁻/ρ⁻
    v⁺=n⁺/ρ⁺
    p⁻=(E⁻-one(T)/2*(m⁻^2+n⁻^2)/ρ⁻)*(γ-1)
    p⁺=(E⁺-one(T)/2*(m⁺^2+n⁺^2)/ρ⁺)*(γ-1)
    f̂₁=(n⁻+n⁺-μₘₐₓ*(ρ⁺-ρ⁻))/2
    f̂₂=((ρ⁻*u⁻*v⁻)+(ρ⁺*u⁺*v⁺)-μₘₐₓ*(m⁺-m⁻))/2
    f̂₃=((ρ⁻*v⁻^2+p⁻)+(ρ⁺*v⁺^2+p⁺)-μₘₐₓ*(n⁺-n⁻))/2
    f̂₄=((E⁻+p⁻)*v⁻+(E⁺+p⁺)*v⁺-μₘₐₓ*(E⁺-E⁻))/2
    return f̂₁,f̂₂,f̂₃,f̂₄
end

function main(Val_U::AbstractArray{T},meshx::Grid1D{T},meshy::Grid1D{T},TerminalTime::T,γ::T,CFL::T) where {T}
    r = 3 # order of the scheme is (2r-1)=5th order
    xmin = meshx.Coordinates[1]
    xmax = meshx.Coordinates[end]
    Δx=meshx.Tlength[1]
    Δy=meshy.Tlength[1]
    Cell_N = meshx.NumofE
    Val_B_padding = zeros(T,size(Val_U,1)+2*r,size(Val_U,2)+2*r)
    for i=1:size(Val_U,1)+2*r, j=1:size(Val_U,2)+2*r
        Val_B_padding[i,j] = b(xmin-r*Δx+Δx/2+(i-1)*Δx)
    end
    Inter_B_padding=b.(range(xmin-Δx*r, xmax+Δx*r, Cell_N+2*r+1)) # It is 1D array, all interfaces
    # Time marching:
    time_init  = zero(T)
    time_final = TerminalTime
    time_now = time_init
    num_iter=0
    # run time step:
    while time_now < time_final
        λₘₐₓ,μₘₐₓ=eigvalsmax(Val_U,γ)
        Δt=CFL/(λₘₐₓ/Δx+μₘₐₓ/Δy)
        Δt = min(Δt, time_final - time_now)
        # The most well-known RK(4,4), good for well-balanced scheme
        RHS1 = RHS_Euler(Val_U,Inter_B_padding,Val_B_padding,meshx,meshy,γ,time_now); Val_U1 = Val_U + one(T)*1/2*Δt*RHS1;
        RHS2 = RHS_Euler(Val_U1,Inter_B_padding,Val_B_padding,meshx,meshy,γ,time_now+Δt/2); Val_U2 = Val_U + one(T)*1/2*Δt*RHS2;
        RHS3 = RHS_Euler(Val_U2,Inter_B_padding,Val_B_padding,meshx,meshy,γ,time_now+Δt/2); Val_U3 = Val_U + Δt*RHS3;
        RHS4 = RHS_Euler(Val_U3,Inter_B_padding,Val_B_padding,meshx,meshy,γ,time_now+Δt);
        Val_U += Δt/6*( RHS1 + 2*RHS2 + 2*RHS3 + RHS4)
        time_now += Δt
        num_iter += 1
    end

    return Val_U,meshx,meshy,time_now,num_iter
end

function RHS_Euler(Val_U::AbstractArray{T},Inter_B_padding::AbstractVector{T},Val_B_padding::AbstractMatrix{T},meshx,meshy,γ::T,time::T) where {T}
    rhs = zeros(T,size(Val_U,1),size(Val_U,2),size(Val_U,3)) # the rhs vector
    n=4 # number of equations
    r=3 # (2r-1)-th order WENO interpolation
    Δx=meshx.Tlength[1]
    Δy=meshy.Tlength[1]
    λₘₐₓ,μₘₐₓ=eigvalsmax(Val_U,γ) # to be used in the global LxF fluxes
    Fluxes_x = zeros(T,size(Val_U,1)+1,n) # 1D x-direction flux
    Fluxes_y = zeros(T,size(Val_U,2)+1,n) # 1D y-direction flux
    Val_U_padding=ones(T,meshx.NumofE+2*r,meshy.NumofE+2*r,n)
    if meshx.EtoEmap[1,1] == meshx.NumofE # Periodic in x direction
        for j=1:meshy.NumofE
            for i=1:r
                Val_U_padding[i,j+r,1]=Val_U[end-r+i,j,1]
                Val_U_padding[i,j+r,2]=Val_U[end-r+i,j,2]
                Val_U_padding[i,j+r,3]=Val_U[end-r+i,j,3]
                Val_U_padding[i,j+r,4]=Val_U[end-r+i,j,4]
                Val_U_padding[meshx.NumofE+r+i,j+r,1]=Val_U[i,j,1]
                Val_U_padding[meshx.NumofE+r+i,j+r,2]=Val_U[i,j,2]
                Val_U_padding[meshx.NumofE+r+i,j+r,3]=Val_U[i,j,3]
                Val_U_padding[meshx.NumofE+r+i,j+r,4]=Val_U[i,j,4]
            end
        end
    else # Nonperiodic in x direction
        Lbdr_U=bdr(Val_U,γ,-1,0,r,meshx,meshy,time)
        Rbdr_U=bdr(Val_U,γ,1,0,r,meshx,meshy,time)
        for j=1:meshy.NumofE
            for i=1:r
                Val_U_padding[i,j+r,1]=Lbdr_U[i,j,1]
                Val_U_padding[i,j+r,2]=Lbdr_U[i,j,2]
                Val_U_padding[i,j+r,3]=Lbdr_U[i,j,3]
                Val_U_padding[i,j+r,4]=Lbdr_U[i,j,4]
                Val_U_padding[meshx.NumofE+r+i,j+r,1]=Rbdr_U[i,j,1]
                Val_U_padding[meshx.NumofE+r+i,j+r,2]=Rbdr_U[i,j,2]
                Val_U_padding[meshx.NumofE+r+i,j+r,3]=Rbdr_U[i,j,3]
                Val_U_padding[meshx.NumofE+r+i,j+r,4]=Rbdr_U[i,j,4]
            end
        end
    end
    if meshy.EtoEmap[1,1] == meshy.NumofE # Periodic in y direction
        for i=1:meshx.NumofE
            for j=1:r
                Val_U_padding[i+r,j,1]=Val_U[i,end-r+j,1]
                Val_U_padding[i+r,j,2]=Val_U[i,end-r+j,2]
                Val_U_padding[i+r,j,3]=Val_U[i,end-r+j,3]
                Val_U_padding[i+r,j,4]=Val_U[i,end-r+j,4]
                Val_U_padding[i+r,meshy.NumofE+r+j,1]=Val_U[i,j,1]
                Val_U_padding[i+r,meshy.NumofE+r+j,2]=Val_U[i,j,2]
                Val_U_padding[i+r,meshy.NumofE+r+j,3]=Val_U[i,j,3]
                Val_U_padding[i+r,meshy.NumofE+r+j,4]=Val_U[i,j,4]
            end
        end
    else # Nonperiodic in y direction
        Bbdr_U=bdr(Val_U,γ,0,-1,r,meshx,meshy,time)
        Ubdr_U=bdr(Val_U,γ,0,1,r,meshx,meshy,time)
        for i=1:meshx.NumofE
            for j=1:r
                Val_U_padding[i+r,j,1]=Bbdr_U[i,j,1]
                Val_U_padding[i+r,j,2]=Bbdr_U[i,j,2]
                Val_U_padding[i+r,j,3]=Bbdr_U[i,j,3]
                Val_U_padding[i+r,j,4]=Bbdr_U[i,j,4]
                Val_U_padding[i+r,meshy.NumofE+r+j,1]=Ubdr_U[i,j,1]
                Val_U_padding[i+r,meshy.NumofE+r+j,2]=Ubdr_U[i,j,2]
                Val_U_padding[i+r,meshy.NumofE+r+j,3]=Ubdr_U[i,j,3]
                Val_U_padding[i+r,meshy.NumofE+r+j,4]=Ubdr_U[i,j,4]
            end
        end
    end
    for i=1:meshx.NumofE,j=1:meshy.NumofE,m=1:n
        Val_U_padding[r+i,r+j,m]=Val_U[i,j,m]
    end
    Val_V_padding=UtoV(Val_U_padding,γ,Val_B_padding) # same size with Val_U_padding
    Val_f_padding=Utof(Val_U_padding,γ) # same size with Val_U_padding
    Val_g_padding=Utog(Val_U_padding,γ) # same size with Val_U_padding
    Val_Mach_padding=UtoMach(Val_U_padding,γ)
    Sign_Mach_padding=sign.(Val_Mach_padding.-one(T))
    for i=1:r, j=1:r
        Sign_Mach_padding[i,j]=Sign_Mach_padding[r+1,r+1]
        Sign_Mach_padding[i,j+meshy.NumofE+r]=Sign_Mach_padding[r+1,r+meshy.NumofE]
        Sign_Mach_padding[i+meshx.NumofE+r,j]=Sign_Mach_padding[r+meshx.NumofE,r+1]
        Sign_Mach_padding[i+meshx.NumofE+r,j+meshy.NumofE+r]=Sign_Mach_padding[r+meshx.NumofE,r+meshy.NumofE]
    end

    Inter_W⁻ = zeros(T,n); Inter_W⁺ = zeros(T,n)
    # x-direction finite difference discretization for the flux
    for j = 1 : meshy.NumofE
        for i = 1 : meshx.NumofE+1 # loop over all effective interfaces (meshx.NumofE+1) to calculate fluxes
            U_local = @view Val_U_padding[i:i+2*r-1,j+r,:] # stencils to be used
            V_local = @view Val_V_padding[i:i+2*r-1,j+r,:] # stencils to be used
            f_local = @view Val_f_padding[i:i+2*r-1,j+r,:] # stencils to be used
            Sign_Mach_local = @view Sign_Mach_padding[i:i+2*r-1,j+1:j+2*r-1]

            rho_ave = (U_local[r,1]+U_local[r+1,1])/2
            m_ave = (U_local[r,2]+U_local[r+1,2])/2
            n_ave = (U_local[r,3]+U_local[r+1,3])/2
            E_ave = (U_local[r,4]+U_local[r+1,4])/2

            R,R⁻¹ = Euler2DCharDecomp1(rho_ave,m_ave,n_ave,E_ave,γ)
            Mach = sqrt(m_ave^2+n_ave^2)/rho_ave/sqrt(abs(γ*(γ-1)*(E_ave-(m_ave^2+n_ave^2)/rho_ave/2)/rho_ave))

            if  maximum(Sign_Mach_local) != minimum(Sign_Mach_local)
                W_local = (R⁻¹*U_local')'
                for m=1:n
                    Inter_W⁻[m] = WENO5Interpolation(W_local[1,m],W_local[2,m],W_local[3,m],W_local[4,m],W_local[5,m])
                    Inter_W⁺[m] = WENO5Interpolation(W_local[6,m],W_local[5,m],W_local[4,m],W_local[3,m],W_local[2,m])
                end
                Inter_U⁻ = R*Inter_W⁻;ρ⁻=Inter_U⁻[1];m⁻=Inter_U⁻[2];n⁻=Inter_U⁻[3];E⁻=Inter_U⁻[4]
                Inter_U⁺ = R*Inter_W⁺;ρ⁺=Inter_U⁺[1];m⁺=Inter_U⁺[2];n⁺=Inter_U⁺[3];E⁺=Inter_U⁺[4]
            else # away from critical state
                if abs(Mach-1)>1e-2 # far from critical state
                    ∂V∂u,∂V∂u⁻¹ = Euler2DEquilJacobian(rho_ave,m_ave,n_ave,E_ave,γ)
                else
                    ∂V∂u = R⁻¹
                    ∂V∂u⁻¹ = R
                end
                # Compuate weno interpolation
                W_local = (R⁻¹*(∂V∂u⁻¹*V_local'))'
                for m=1:n
                    Inter_W⁻[m] = WENO5Interpolation(W_local[1,m],W_local[2,m],W_local[3,m],W_local[4,m],W_local[5,m])
                    Inter_W⁺[m] = WENO5Interpolation(W_local[6,m],W_local[5,m],W_local[4,m],W_local[3,m],W_local[2,m])
                end
                Inter_V⁻ = ∂V∂u*R*Inter_W⁻
                Inter_V⁺ = ∂V∂u*R*Inter_W⁺
                b_face = Inter_B_padding[i+r]
                if Inter_V⁻[1]<0 || Inter_V⁺[1]<0
                    Inter_V⁻[1]=V_local[r,1]
                    Inter_V⁺[1]=V_local[r+1,1]
                end
                Inter_V⁻[4]+=max(zero(T),(one(T)/2+one(T)/(γ-1))*abs(γ*Inter_V⁻[1])^(2/(γ+1))*(Inter_V⁻[2]^2+Inter_V⁻[3]^2)^((γ-1)/(γ+1))-(Inter_V⁻[4]-b_face))
                Inter_V⁺[4]+=max(zero(T),(one(T)/2+one(T)/(γ-1))*abs(γ*Inter_V⁺[1])^(2/(γ+1))*(Inter_V⁺[2]^2+Inter_V⁺[3]^2)^((γ-1)/(γ+1))-(Inter_V⁺[4]-b_face))
                ρ⁻,m⁻,n⁻,E⁻ = VtoU(Inter_V⁻[1],Inter_V⁻[2],Inter_V⁻[3],Inter_V⁻[4],γ,b_face,sign(Val_Mach_padding[i+r-1,j+r]-1))
                ρ⁺,m⁺,n⁺,E⁺ = VtoU(Inter_V⁺[1],Inter_V⁺[2],Inter_V⁺[3],Inter_V⁺[4],γ,b_face,sign(Val_Mach_padding[i+r,j+r]-1))
            end

            f̂₁,f̂₂,f̂₃,f̂₄=FluxLxF1(ρ⁻,m⁻,n⁻,E⁻,ρ⁺,m⁺,n⁺,E⁺,γ,λₘₐₓ)
            Fluxes_x[i,1] = f̂₁
            Fluxes_x[i,2] = f̂₂
            Fluxes_x[i,3] = f̂₃
            Fluxes_x[i,4] = f̂₄
            # high-order components of the flux
            for m = 1 : n
                f2x,f4x = CentralDifferences(f_local[1,m],f_local[2,m],f_local[3,m],f_local[4,m],f_local[5,m],f_local[6,m],Δx)
                Fluxes_x[i,m] += - Δx^2/24*f2x + Δx^4*7/5760*f4x
            end
        end
        for i=1:size(Val_U,1)
            rhs[i,j,1] += -(Fluxes_x[i+1,1] - Fluxes_x[i,1])/Δx
            rhs[i,j,2] += -(Fluxes_x[i+1,2] - Fluxes_x[i,2])/Δx
            rhs[i,j,3] += -(Fluxes_x[i+1,3] - Fluxes_x[i,3])/Δx
            rhs[i,j,4] += -(Fluxes_x[i+1,4] - Fluxes_x[i,4])/Δx
        end
    end
    # y-direction finite difference discretization
    for i = 1 : meshx.NumofE
        for j = 1 : meshy.NumofE+1 # loop over all effective interfaces
            U_local = @view Val_U_padding[i+r,j:j+2*r-1,:] # stencils to be used
            g_local = @view Val_g_padding[i+r,j:j+2*r-1,:] # stencils to be used
            rho_ave = (U_local[r,1]+U_local[r+1,1])/2
            m_ave = (U_local[r,2]+U_local[r+1,2])/2
            n_ave = (U_local[r,3]+U_local[r+1,3])/2
            E_ave = (U_local[r,4]+U_local[r+1,4])/2
            Q,Q⁻¹=Euler2DCharDecomp2(rho_ave,m_ave,n_ave,E_ave,γ)
            # Compuate weno interpolation
            W_local = (Q⁻¹*U_local')'
            for m=1:n
                Inter_W⁻[m] = WENO5Interpolation(W_local[1,m],W_local[2,m],W_local[3,m],W_local[4,m],W_local[5,m])
                Inter_W⁺[m] = WENO5Interpolation(W_local[6,m],W_local[5,m],W_local[4,m],W_local[3,m],W_local[2,m])
            end
            Inter_U⁻ = Q*Inter_W⁻;ρ⁻=Inter_U⁻[1];m⁻=Inter_U⁻[2];n⁻=Inter_U⁻[3];E⁻=Inter_U⁻[4]
            Inter_U⁺ = Q*Inter_W⁺;ρ⁺=Inter_U⁺[1];m⁺=Inter_U⁺[2];n⁺=Inter_U⁺[3];E⁺=Inter_U⁺[4]

            ĝ₁,ĝ₂,ĝ₃,ĝ₄=FluxLxF2(ρ⁻,m⁻,n⁻,E⁻,ρ⁺,m⁺,n⁺,E⁺,γ,μₘₐₓ)
            Fluxes_y[j,1] = ĝ₁
            Fluxes_y[j,2] = ĝ₂
            Fluxes_y[j,3] = ĝ₃
            Fluxes_y[j,4] = ĝ₄
            # high-order components of the flux:
            for m = 1 : n
                g2y,g4y = CentralDifferences(g_local[1,m],g_local[2,m],g_local[3,m],g_local[4,m],g_local[5,m],g_local[6,m],Δy)
                Fluxes_y[j,m] += - Δy^2/24*g2y + Δy^4*7/5760*g4y
            end
        end
        for j=1:size(Val_U,2)
            rhs[i,j,1] += -(Fluxes_y[j+1,1] - Fluxes_y[j,1])/Δy
            rhs[i,j,2] += -(Fluxes_y[j+1,2] - Fluxes_y[j,2])/Δy
            rhs[i,j,3] += -(Fluxes_y[j+1,3] - Fluxes_y[j,3])/Δy
            rhs[i,j,4] += -(Fluxes_y[j+1,4] - Fluxes_y[j,4])/Δy
        end
    end

    # well-balanced source term approximation
    for j=1:meshy.NumofE, i=1:meshx.NumofE
        b_face_l = Inter_B_padding[i+r]
        b_face_r = Inter_B_padding[i+r+1]
        b_centers = @view Val_B_padding[i:i+2*r,j+r]
        ρⱼ=Val_U_padding[i+r,j+r,1]
        mⱼ=Val_U_padding[i+r,j+r,2]
        # calculate mₑ and Eₑ at the local max of b
        _,ind = findmax(b_centers)
        sₑ = Val_V_padding[i+ind-1,j+r,1]
        mₑ = Val_V_padding[i+ind-1,j+r,2]
        nₑ = zero(T)
        Qₑ = Val_V_padding[i+ind-1,j+r,4]

        ρₑ,_,_,_=VtoU(sₑ,mₑ,nₑ,Qₑ,γ,Val_B_padding[i+r,j+r],sign(Val_Mach_padding[i+ind-1,j+r]-1)) # calculate ρₑ at the j-th grid point
        rho_eq_l,_,_,E_eq_l = VtoU(sₑ,mₑ,nₑ,Qₑ,γ,b_face_l,sign(Val_Mach_padding[i+ind-1,j+r]-1))
        rho_eq_r,_,_,E_eq_r = VtoU(sₑ,mₑ,nₑ,Qₑ,γ,b_face_r,sign(Val_Mach_padding[i+ind-1,j+r]-1))
        _,f₂_eq_l,_,f₄_eq_l=Utof_modified(rho_eq_l,mₑ,nₑ,E_eq_l,γ)
        _,f₂_eq_r,_,f₄_eq_r=Utof_modified(rho_eq_r,mₑ,nₑ,E_eq_r,γ)
        rhs[i,j,2] += ρⱼ/ρₑ*( f₂_eq_r - f₂_eq_l )/Δx
        rhs[i,j,4] += mⱼ*( f₄_eq_r - f₄_eq_l )/Δx

        # high-order components
        f₂_eq_vector=zeros(T,2*r+1)
        f₄_eq_vector=zeros(T,2*r+1)
        for k=1:2*r+1
            rho_eq,_,_,E_eq=VtoU(sₑ,mₑ,nₑ,Qₑ,γ,b_centers[k],sign(Val_Mach_padding[i+ind-1,j+r]-1))
            _,f₂_eq_vector[k],_,f₄_eq_vector[k]=Utof_modified(rho_eq,mₑ,nₑ,E_eq,γ)
        end
        f₂_eq2x_l,f₂_eq4x_l=CentralDifferences(f₂_eq_vector[1],f₂_eq_vector[2],f₂_eq_vector[3],f₂_eq_vector[4],f₂_eq_vector[5],f₂_eq_vector[6],Δx)
        f₂_eq2x_r,f₂_eq4x_r=CentralDifferences(f₂_eq_vector[2],f₂_eq_vector[3],f₂_eq_vector[4],f₂_eq_vector[5],f₂_eq_vector[6],f₂_eq_vector[7],Δx)
        rhs[i,j,2] += ρⱼ/ρₑ*( (-Δx^2/24*f₂_eq2x_r+Δx^4*7/5760*f₂_eq4x_r) - (-Δx^2/24*f₂_eq2x_l+Δx^4*7/5760*f₂_eq4x_l) )/Δx

        f₄_eq2x_l,f₄_eq4x_l=CentralDifferences(f₄_eq_vector[1],f₄_eq_vector[2],f₄_eq_vector[3],f₄_eq_vector[4],f₄_eq_vector[5],f₄_eq_vector[6],Δx)
        f₄_eq2x_r,f₄_eq4x_r=CentralDifferences(f₄_eq_vector[2],f₄_eq_vector[3],f₄_eq_vector[4],f₄_eq_vector[5],f₄_eq_vector[6],f₄_eq_vector[7],Δx)
        rhs[i,j,4] += mⱼ*( (-Δx^2/24*f₄_eq2x_r+Δx^4*7/5760*f₄_eq4x_r) - (-Δx^2/24*f₄_eq2x_l+Δx^4*7/5760*f₄_eq4x_l) )/Δx
    end

    return rhs
end
