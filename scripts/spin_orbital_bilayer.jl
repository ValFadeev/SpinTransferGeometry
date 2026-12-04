# julia --project=. scripts/spin_orbital_bilayer.jl [output_directory]
using LinearAlgebra
using SpinTransferGeometry

const eye2 = Matrix{ComplexF64}(I,2,2)
const eye3 = Matrix{Float64}(I,3,3)
const eye6 = kron(eye3,eye2)
const zz = zero(eye6)
const eta = [eye6 zz; zz -eye6]
const sw = [eye6 eye6; im*eye6 -im*eye6]/sqrt(2)
const form = sw*eta*sw'
const spin = [kron(eye3,s) for s in ([0 1;1 0],[0 -im;im 0],[1 0;0 -1])]
const orb = [kron(im*hcat((cross(a,b) for b in eachcol(eye3))...),eye2) for a in eachcol(eye3)]
const qzz = orb[3]^2 - (2/3)*eye6
const soc = sum(orb .* spin)
const mirror = kron(Diagonal([-1,1,1]),[0 1;1 0])
const exchange = 0.40
# Atomic strengths after Eq. (12) of Devda et al., PRB 112, 144438 (2025).
const pt_soc_mry, co_soc_mry = 44.20, 6.67
const figure_xi_pt = 0.18
const figure_xi_co = figure_xi_pt * co_soc_mry / pt_soc_mry
const tol = 1e-10
unitmat(n) = Matrix{ComplexF64}(I,n,n)
barrier(u) = [eye6+im*u im*u; -im*u eye6-im*u]

function interface(kx,ky,alpha_l)
    u = 0.30eye6 + 0.12qzz + alpha_l*(ky*orb[1]-kx*orb[2])
    return barrier(u)
end

# Right-to-left slab transfer in a common amplitude basis at both end planes.
# Units are hbar^2/(2m)=k_z=1. The spectral formula also covers thresholds.
function propagator(V)
    @assert ishermitian(V)
    eig = eigen(Hermitian(V))
    k = sqrt.(complex.(1 .- eig.values))
    spectral(v) = eig.vectors*Diagonal(v)*eig.vectors'
    function slab(d)
        c = spectral(cos.(k*d))
        sin_over_k = d .* sinc.(k*d/pi)
        return sw' * [c -spectral(sin_over_k); spectral(k.^2 .* sin_over_k) c] * sw
    end
    return slab
end

function stages(T)
    G = sw*T*sw'
    fac = qr(G[:,1:6])
    R = Matrix(fac.R)
    Q = Matrix(fac.Q)[:,1:6] * Diagonal(sign.(diag(R)))
    D = Diagonal(abs.(diag(R)))
    K = hcat(Q,-im*form*Q)
    A = [D zz; zz inv(D)]
    N = A \ (K'*G)
    @assert norm(K'*K-I)<tol && norm(K*A*N-G)<tol
    q = N[1:6,1:6]
    h = q \ N[1:6,7:12]
    @assert norm(tril(q)-I)<tol && norm(N[7:12,1:6])<tol
    @assert norm(q'*N[7:12,7:12]-I)<tol && norm(h-h')<tol
    @assert all(norm(H'*form*H-form)<tol for H in (K,A,N))
    return (unitmat(12),sw'*N*sw,sw'*(A*N)*sw,T)
end

function scattering(T)
    @assert norm(T'*eta*T-eta)<tol
    (; tp, rp, t, r) = scattering_blocks(T)
    S = [r t;tp rp]
    @assert norm(S'*S-I)<tol
    radii = atanh.(svdvals(r))
    @assert norm(sech.(radii).^2 - reverse(svdvals(tp)).^2)<tol
    left = hcat(eye6+r,t)
    rho = left*left'/12
    @assert norm(rho-(2eye6+r+r')/12)<tol
    return (;radii,rho,right=[tp rp; zz eye6],left=[eye6 zz; r t])
end

moments(rho) = [real(tr(O*rho)) for O in (orb[2],spin[2])]
function observables(T)
    obs = scattering.(stages(T))
    l = hcat((o.radii for o in obs)...)
    @assert norm(l[:,3]-l[:,4])<tol
    return l,hcat((moments(o.rho) for o in obs)...),last(obs)
end

function local_density(suffix,right)
    waves = suffix*right
    psi = waves[1:6,:]+waves[7:12,:]
    return psi*psi'/12
end

# For a fixed ring |k_parallel|=1, extract its cosine harmonic. Average the
# two magnetisation directions only after solving each scattering problem.
function bilayer(alpha_l,xi_pt,xi_co; pt_width=0.75, co_width=1.0,
                 nangle=32, intervals=20)
    @assert iseven(intervals) && nangle>=4 && nangle%4==0
    z = vcat(range(-pt_width,0,length=intervals+1),
             range(0,co_width,length=intervals+1)[2:end])
    profiles = zeros(2,length(z),2)
    stage_response = zeros(2,4)
    radii = zeros(6,4)
    pt = propagator(0.18eye6+xi_pt*soc)
    for (mp,m) in enumerate((-1,1))
        co = propagator(0.20eye6+exchange*m*spin[1]+xi_co*soc+0.13qzz)
        pt_to_interface = [pt(-s) for s in z[1:intervals]]
        co_to_right = [co(co_width-s) for s in z[intervals+1:end]]
        for j in 0:nangle-1
            theta = 2pi*j/nangle
            kx,ky = cos(theta),sin(theta)
            barrier_to_right = interface(kx,ky,alpha_l)*co_to_right[1]
            T = pt_to_interface[1]*barrier_to_right
            l,v,s = observables(T)
            if j==0 && m==1
                radii .= l
            end
            weight = 2kx/nangle
            stage_response .+= weight*v/2
            rho_interface = local_density(co_to_right[1],s.right)
            @assert norm(rho_interface-local_density(barrier_to_right,s.right))<tol
            @assert norm(rho_interface-local_density(inv(pt_to_interface[1]),s.left))<tol
            @assert norm(s.rho-local_density(T,s.right))<tol
            partner = pt_to_interface[1]*interface(-kx,ky,alpha_l)*co_to_right[1]
            p = scattering(partner)
            @assert norm(l[:,4]-p.radii)<tol && norm(s.rho-mirror*p.rho*mirror')<tol
            for (i,leftpart) in enumerate(pt_to_interface)
                profiles[:,i,mp] .+= weight*moments(local_density(leftpart*barrier_to_right,s.right))
            end
            for (i,suffix) in enumerate(co_to_right)
                profiles[:,intervals+i,mp] .+= weight*moments(local_density(suffix,s.right))
            end
        end
    end
    @assert norm(profiles[:,:,1]-profiles[:,:,2])<tol
    prof = (profiles[:,:,1]+profiles[:,:,2])/2
    @assert norm(prof[:,1]-stage_response[:,4])<tol
    w = [i==0 || i==intervals ? 1 : isodd(i) ? 4 : 2 for i in 0:intervals]
    tau_z = -exchange*co_width/(3intervals)*dot(w,prof[2,intervals+1:end])
    return (;radii,stage_response,z,prof,tau_z)
end

function write_profiles(output,on,off)
    open(joinpath(output,"bilayer_factors.csv"),"w") do io
        println(io,"stage,lambda1,lambda2,lambda3,lambda4,lambda5,lambda6,left_Ly,left_sigma_y")
        for i in 1:4
            println(io,join((i-1,on.radii[:,i]...,on.stage_response[:,i]...),','))
        end
    end
    open(joinpath(output,"bilayer_profile.csv"),"w") do io
        println(io,"z,Ly_SOC,sigma_y_SOC,Ly_no_SOC,sigma_y_no_SOC")
        for i in eachindex(on.z)
            println(io,join((on.z[i],on.prof[:,i]...,off.prof[:,i]...),','))
        end
    end
end

function manuscript_tables(output)
    mkpath(output)
    off = bilayer(.32,0.,0.)
    pt = bilayer(.32,figure_xi_pt,0.)
    co = bilayer(.32,0.,figure_xi_co)
    on = bilayer(.32,figure_xi_pt,figure_xi_co)
    i = findfirst(iszero,on.z)
    @assert maximum(abs.(off.prof[2,:])) < tol && abs(off.tau_z) < tol
    @assert all(abs(r.tau_z)>1e-5 for r in (pt,co,on))
    @assert abs(pt.tau_z) > abs(co.tau_z)
    fine = bilayer(.32,figure_xi_pt,figure_xi_co;nangle=64,intervals=40)
    @assert maximum(abs.(on.prof-fine.prof[:,1:2:end])) < 1e-8
    @assert abs(on.tau_z-fine.tau_z) < 1e-7
    open(joinpath(output,"bilayer_soc.csv"),"w") do io
        println(io,"xi_Pt,xi_Co,interface_Ly,interface_sigma_y,Co_torque_z")
        for (xi_pt,xi_co,r) in ((0.,0.,off),(figure_xi_pt,0.,pt),(0.,figure_xi_co,co),
                                (figure_xi_pt,figure_xi_co,on))
            println(io,join((xi_pt,xi_co,r.prof[:,i]...,r.tau_z),','))
        end
    end
    write_profiles(output,on,off)
end

if abspath(PROGRAM_FILE) == @__FILE__
    manuscript_tables(isempty(ARGS) ? joinpath(dirname(@__DIR__),"figures","data") : only(ARGS))
end
