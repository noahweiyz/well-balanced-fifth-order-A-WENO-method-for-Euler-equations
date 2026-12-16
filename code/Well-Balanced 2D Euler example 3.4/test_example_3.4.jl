include("../load_dependencies.jl")
include("Split_WBWENO_Euler.jl")

# Example 3.4
T=Float64
b(x::T) where {T} = x
γ=5*one(T)/3
#M=zero(T) # Mach Number
M=2.5
#M=0.01
#A=zero(T)
#A=0.000001
if M<1e-8
    x̄=1.0
elseif M<0.01+1e-8
    x̄=1.1
else
    x̄=1.5
end
ȳ=x̄
sigma=0.1
function ρ_true(x,y,t)
    σ= M<1 ? -1 : 1
    s=one(T)
    m=-M*sqrt(γ)
    n=zero(T)
    Q=one(T)/2*M^2*γ+γ/(γ-1)
    val_ρ,_,_,_=VtoU(s,m,n,Q,γ,b(x),σ)
    return val_ρ
end
m_true(x,y,t)=-M*sqrt(γ)
n_true(x,y,t)=zero(T)
function E_true(x,y,t)
    σ= M<1 ? -1 : 1
    s=one(T)
    m=-M*sqrt(γ)
    n=zero(T)
    Q=one(T)/2*M^2*γ+γ/(γ-1)
    _,_,_,val_E=VtoU(s,m,n,Q,γ,b(x),σ)
    #val_E+=A*exp(-((x-x̄)^2+(y-ȳ)^2)/sigma^2)/(γ-1)
    return val_E
end

function bdr(Val_U::AbstractArray{T},g::T,xflag,yflag,r,meshx::Grid1D{T},meshy::Grid1D{T},time::T) where {T}
    xmin=meshx.Coordinates[1]; xmax=meshx.Coordinates[end];
    ymin=meshy.Coordinates[1]; ymax=meshy.Coordinates[end];
    Δx = meshx.Tlength[1]; Δy = meshy.Tlength[1]
    if xflag == -1 # left boundary
        bdr_U = zeros(T,r,size(Val_U,2),4)
        for i=1:r, j=1:size(Val_U,2)
            bdr_U[i,j,1] = ρ_true(xmin-r*Δx+Δx/2+(i-1)*Δx,ymin+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,2] = m_true(xmin-r*Δx+Δx/2+(i-1)*Δx,ymin+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,3] = n_true(xmin-r*Δx+Δx/2+(i-1)*Δx,ymin+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,4] = E_true(xmin-r*Δx+Δx/2+(i-1)*Δx,ymin+Δy/2+(j-1)*Δy,time)
        end
    elseif xflag == 1 # right boundary
        bdr_U = zeros(T,r,size(Val_U,2),4)
        for i=1:r, j=1:size(Val_U,2)
            bdr_U[i,j,1] = ρ_true(xmax-Δx/2+i*Δx,ymin+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,2] = m_true(xmax-Δx/2+i*Δx,ymin+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,3] = n_true(xmax-Δx/2+i*Δx,ymin+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,4] = E_true(xmax-Δx/2+i*Δx,ymin+Δy/2+(j-1)*Δy,time)
        end
    elseif yflag == -1 # bottom boundary
        bdr_U = zeros(T,size(Val_U,1),r,4)
        for i=1:size(Val_U,1), j=1:r
            bdr_U[i,j,1] = ρ_true(xmin+Δx/2+(i-1)*Δx,ymin-r*Δy+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,2] = m_true(xmin+Δx/2+(i-1)*Δx,ymin-r*Δy+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,3] = n_true(xmin+Δx/2+(i-1)*Δx,ymin-r*Δy+Δy/2+(j-1)*Δy,time)
            bdr_U[i,j,4] = E_true(xmin+Δx/2+(i-1)*Δx,ymin-r*Δy+Δy/2+(j-1)*Δy,time)
        end
    else # top boundary
        bdr_U = zeros(T,size(Val_U,1),r,4)
        for i=1:size(Val_U,1), j=1:r
            bdr_U[i,j,1] = ρ_true(xmin+Δx/2+(i-1)*Δx,ymax-Δy/2+j*Δy,time)
            bdr_U[i,j,2] = m_true(xmin+Δx/2+(i-1)*Δx,ymax-Δy/2+j*Δy,time)
            bdr_U[i,j,3] = n_true(xmin+Δx/2+(i-1)*Δx,ymax-Δy/2+j*Δy,time)
            bdr_U[i,j,4] = E_true(xmin+Δx/2+(i-1)*Δx,ymax-Δy/2+j*Δy,time)
        end
    end
    return bdr_U
end
xmin=zero(typeof(γ)); xmax=2*one(typeof(γ));
ymin=zero(typeof(γ)); ymax=2*one(typeof(γ));
Cell_N = 32
Cell_M = 32
meshx = Grid1D(xmin,xmax,Cell_N,Periodic=false)
meshy = Grid1D(ymin,ymax,Cell_M,Periodic=true)
Δx=meshx.Tlength[1]; Δy=meshy.Tlength[1]
x_coor = range(xmin,xmax,length=Cell_N+1)[1:end-1].+Δx/2
y_coor = range(ymin,ymax,length=Cell_M+1)[1:end-1].+Δy/2
CFL=one(typeof(γ))*4/10
# well-balanced test
Val_U0=zeros(typeof(γ),Cell_N,Cell_M,4)
for i=1:Cell_N,j=1:Cell_M
    Val_U0[i,j,1] = ρ_true(x_coor[i],y_coor[j],zero(T))
    Val_U0[i,j,2] = m_true(x_coor[i],y_coor[j],zero(T))
    Val_U0[i,j,3] = n_true(x_coor[i],y_coor[j],zero(T))
    Val_U0[i,j,4] = E_true(x_coor[i],y_coor[j],zero(T))
end

#=
if M<1
    TerminalTime=0.45
else
    TerminalTime=0.25
end
=#

TerminalTime=one(T)

Val_U,meshx,meshy,time_now,num_iter = main(Val_U0,meshx,meshy,TerminalTime,γ,CFL)
U_Final=zeros(T,Cell_N,Cell_M,4)
rho_Final=zeros(T,Cell_N,Cell_M)
m_Final=zeros(T,Cell_N,Cell_M)
n_Final=zeros(T,Cell_N,Cell_M)
xvel_Final=zeros(T,Cell_N,Cell_M)
yvel_Final=zeros(T,Cell_N,Cell_M)
E_Final=zeros(T,Cell_N,Cell_M)
p_Final=zeros(T,Cell_N,Cell_M)

Diff_rho=zeros(T,Cell_N,Cell_M)
Diff_u=zeros(T,Cell_N,Cell_M)
Diff_v=zeros(T,Cell_N,Cell_M)
Diff_p=zeros(T,Cell_N,Cell_M)

Diff_m=zeros(T,Cell_N,Cell_M)
Diff_n=zeros(T,Cell_N,Cell_M)
Diff_E=zeros(T,Cell_N,Cell_M)

U_Final[:,:,:]=Val_U[:,:,:]
rho_Final[:,:]=U_Final[:,:,1]
m_Final[:,:]=U_Final[:,:,2]
n_Final[:,:]=U_Final[:,:,3]
E_Final[:,:]=U_Final[:,:,4]
xvel_Final[:,:]=U_Final[:,:,2]./U_Final[:,:,1]
yvel_Final[:,:]=U_Final[:,:,3]./U_Final[:,:,1]
p_Final[:,:]=(E_Final[:,:]-(m_Final[:,:].^2+n_Final[:,:].^2)./rho_Final[:,:]./2).*(γ-1)

function ρ_ref(x,y,t)
    σ= M<1 ? -1 : 1
    s=one(T)
    m=-M*sqrt(γ)
    n=zero(T)
    Q=one(T)/2*M^2*γ+γ/(γ-1)
    val_ρ,_,_,_=VtoU(s,m,n,Q,γ,b(x),σ)
    return val_ρ
end
u_ref(x,y,t)=-M*sqrt(γ)/ρ_ref(x,y,t)
v_ref(x,y,t)=zero(T)
m_ref(x,y,t)=-M*sqrt(γ)
n_ref(x,y,t)=zero(T)
function p_ref(x,y,t)
    σ= M<1 ? -1 : 1
    s=one(T)
    m=-M*sqrt(γ)
    n=zero(T)
    Q=one(T)/2*M^2*γ+γ/(γ-1)
    val_ρ,_,_,val_E=VtoU(s,m,n,Q,γ,b(x),σ)
    val_p=(val_E-m^2/2/val_ρ)*(γ-1)
    return val_p
end

function E_ref(x,y,t)
    σ= M<1 ? -1 : 1
    s=one(T)
    m=-M*sqrt(γ)
    n=zero(T)
    Q=one(T)/2*M^2*γ+γ/(γ-1)
    _,_,_,val_E=VtoU(s,m,n,Q,γ,b(x),σ)
    return val_E
end

for i=1:Cell_N,j=1:Cell_M
    Diff_rho[i,j] = rho_Final[i,j]-ρ_ref(x_coor[i],y_coor[j],TerminalTime)
end

for i=1:Cell_N,j=1:Cell_M
    Diff_u[i,j] = xvel_Final[i,j]-u_ref(x_coor[i],y_coor[j],TerminalTime)
end

for i=1:Cell_N,j=1:Cell_M
    Diff_v[i,j] = yvel_Final[i,j]-v_ref(x_coor[i],y_coor[j],TerminalTime)
end

for i=1:Cell_N,j=1:Cell_M
    Diff_p[i,j] = p_Final[i,j]-p_ref(x_coor[i],y_coor[j],TerminalTime)
end

for i=1:Cell_N,j=1:Cell_M
    Diff_m[i,j] = m_Final[i,j]-m_ref(x_coor[i],y_coor[j],TerminalTime)
end

for i=1:Cell_N,j=1:Cell_M
    Diff_n[i,j] = n_Final[i,j]-n_ref(x_coor[i],y_coor[j],TerminalTime)
end

for i=1:Cell_N,j=1:Cell_M
    Diff_E[i,j] = E_Final[i,j]-E_ref(x_coor[i],y_coor[j],TerminalTime)
end

println(maximum(abs.(Diff_rho)))
println(maximum(abs.(Diff_m)))
println(maximum(abs.(Diff_n)))
println(maximum(abs.(Diff_E)))

println(maximum(abs.(Diff_u)))
println(maximum(abs.(Diff_v)))
println(maximum(abs.(Diff_p)))

scale=1e-6
#density
plot_rho=heatmap(
    x_coor,
    y_coor,
    Diff_rho'./ scale,
    aspect_ratio = :equal,
    xlabel = "x",
    ylabel = "y",
    colorbar = true,
    linewidth = 0.5,
    widen=false,
    xlims = (0, 2),
    ylims = (0, 2),
    framestyle = :box,
    grid = false,
    top_margin    = 5Plots.mm
)

annotate!(
    plot_rho,
    2.15, 2.05,
    text("×10⁻⁶", 10)
)

#u
plot_u=heatmap(
    x_coor,
    y_coor,
    Diff_u'./ scale,
    aspect_ratio = :equal,
    xlabel = "x",
    ylabel = "y",
    colorbar = true,
    linewidth = 0.5,
    widen=false,
    xlims = (0, 2),
    ylims = (0, 2),
    framestyle = :box,
    grid = false,
    top_margin    = 5Plots.mm
)

annotate!(
    plot_u,
    2.15, 2.05,
    text("×10⁻⁶", 10)
)

#p
plot_p=heatmap(
    x_coor,
    y_coor,
    Diff_p'./ scale,
    aspect_ratio = :equal,
    xlabel = "x",
    ylabel = "y",
    colorbar = true,
    linewidth = 0.5,
    widen=false,
    xlims = (0, 2),
    ylims = (0, 2),
    framestyle = :box,
    grid = false,
    top_margin    = 5Plots.mm
)

annotate!(
    plot_p,
    2.15, 2.05,
    text("×10⁻⁶", 10)
)
