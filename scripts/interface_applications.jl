# julia --project=. scripts/interface_applications.jl [output_directory]
# Units: hbar^2/(2m)=1. Incoming spin density has trace one.
using LinearAlgebra
using SpinTransferGeometry

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUTPUT = isempty(ARGS) ? joinpath(ROOT, "figures", "data") : abspath(only(ARGS))
const I2 = Matrix{ComplexF64}(I, 2, 2)
const I4 = Matrix{ComplexF64}(I, 4, 4)
const SW = [I2 I2; im*I2 -im*I2]/sqrt(2)
const ETA = PSEUDOUNITARY_METRIC
const SIGMA = PAULI[2:4]
const BASIS = [kron(PAULI[mu], PAULI[nu]) for mu in 1:4 for nu in 1:4]
const PURE_X = ComplexF64[1 1; 1 1]/2
const UNPOLARISED = I2/2
const U = 2.0
const J = 0.8
const E = 1.0

sheet(Z) = [I2+im*Z im*Z; -im*Z I2-im*Z]
spin(rho) = [real(tr(rho*s)) for s in SIGMA]
observables(rho) = [real(tr(rho*G)) for G in BASIS]
barrier(L; energy=E, potential=U, exchange=J) = transfer_matrix(
    lead_fm_lead(fm_potential=potential, fm_exchange_splitting=2exchange,
        fm_length=L), energy)

function csv(filename, headers, rows)
    open(joinpath(OUTPUT, filename), "w") do io
        println(io, join(headers, ','))
        for row in rows
            println(io, join(row, ','))
        end
    end
end

function scattering(T, incoming)
    S = scattering_blocks(T)
    @assert norm(S.tp'*S.tp+S.r'*S.r-I2) < 2e-10
    rt = S.tp*incoming*S.tp'
    rr = S.r*incoming*S.r'
    transmission = real(tr(rt))
    torque = spin(incoming)-spin(rr)-spin(rt)
    W = vcat(I2, S.r)
    rhoL = W*incoming*W'
    Wt = vcat(S.tp, zeros(ComplexF64, 2, 2))
    rhoR = Wt*incoming*Wt'
    C0 = I2+S.r
    density = spin(C0*incoming*C0')
    JL, JR = observables(rhoL), observables(rhoR)
    @assert norm(density-(JL[2:4]+JL[6:8])) < 1e-11
    @assert norm(JL[14:16]-JR[14:16]-torque) < 1e-11
    @assert norm(T*rhoR*T'-rhoL) < 2e-9
    return (; S, transmission, torque, polarization=spin(rt)/transmission,
        density, flow=JL[14:16], JL, JR)
end

function factors(T, incoming)
    G = SW*T*SW'
    @assert norm(imag.(G))/max(1,norm(G)) < 1e-12
    f = iwasawa(real.(G))
    K, A, N = [SW'*F*SW for F in (f.K,f.A,f.N)]
    reconstruction = norm(K*A*N-T)/max(1,norm(T))
    @assert reconstruction < 1e-10
    for F in (K,A,N)
        @assert norm(F'*ETA*F-ETA)/max(1,norm(F)^2) < 1e-10
    end
    @assert norm(K'*K-I4) < 1e-10
    M = spin_mueller_jones(T)
    composed = spin_mueller_jones(K)*spin_mueller_jones(A)*spin_mueller_jones(N)
    mueller_error = norm(M-composed)/max(1,norm(M))
    @assert mueller_error < 1e-9
    o = scattering(T,incoming)
    @assert norm(composed*o.JR-o.JL)/max(1,norm(o.JL)) < 2e-8
    println("KAN relative error=",reconstruction,"; Mueller relative error=",mueller_error)
    return K, A, N
end

function factor_stages(T, incoming)
    K, A, N = factors(T,incoming)
    AN = A * N
    rows = []
    for (index, prefix) in enumerate((I4, N, AN, K * AN))
        @assert norm(prefix'*ETA*prefix-ETA)/max(1,norm(prefix)^2) < 1e-10
        o = scattering(prefix,incoming)
        push!(rows,(index-1,weyl_coordinates(prefix)...,o.polarization...,
            o.density...,o.flow...))
    end
    # Left multiplication by the compact factor preserves both Cartan radii.
    @assert all(isapprox.(rows[3][2:3], rows[4][2:3]; atol=1e-8))
    return rows
end

# Reflection at the incident face, including propagation to the far interface.
function barrier_reflections(width, decay, front)
    round_trip = exp.(-2 .* decay .* width)
    return front .* (1 .- round_trip) ./ (1 .- front.^2 .* round_trip)
end

function main()
    mkpath(OUTPUT)
    k = sqrt(E)
    decay = sqrt.([U+J-E,U-J-E])
    front = (k .- im*decay) ./ (k .+ im*decay)
    rows = []
    for L in range(0.05,4; length=160)
        T = barrier(L)
        o = scattering(T,PURE_X)
        rexact = barrier_reflections(L,decay,front)
        @assert norm(diag(o.S.r)-rexact) < 1e-11
        gr = 1 - rexact[1]*conj(rexact[2])
        gt = o.S.tp[1,1]*conj(o.S.tp[2,2])
        @assert abs(gr-gt - (o.torque[1]-im*o.torque[2])) < 1e-11
        @assert abs(o.torque[3]) < 1e-11
        push!(rows,(L,weyl_coordinates(T)...,o.transmission,o.torque...))
    end
    csv("magnetic_barrier.csv",["width","lambda_1","lambda_2","transmission",
        "torque_x","torque_y","torque_z"],rows)
    headers = ["stage","lambda_1","lambda_2","px","py","pz",
        "density_x","density_y","density_z","flow_x","flow_y","flow_z"]
    csv("magnetic_barrier_factors.csv",headers,factor_stages(barrier(2.0),PURE_X))
    for L in (0.5,1.0,2.0,4.0)
        o = scattering(barrier(L),PURE_X)
        println("Barrier L=",L,": lambda=",weyl_coordinates(barrier(L)),
            "; transmission=",o.transmission,"; torque=",o.torque)
    end
    disc_rows = map([0:0.05:12; Inf]) do width
        up, down = barrier_reflections(width,decay,front)
        gr = 1 - up*conj(down)
        (width,real(up),imag(up),real(down),imag(down),real(gr),imag(gr))
    end
    csv("magnetic_barrier_discs.csv",["width","up_re","up_im","down_re","down_im",
        "mix_re","mix_im"],disc_rows)
    rinf = Diagonal(front)
    opaque_torque = spin(PURE_X)-spin(rinf*PURE_X*rinf')
    println("Opaque exchange-only torque=",opaque_torque)

    # Exact matrix Mobius map vs concatenated transfer matrix, including a
    # noncollinear backing and a layer whose strength matrix does not commute with the reflection matrix.
    backing = barrier(1.1)*sheet(0.2PAULI[2]+0.1I2)*barrier(0.7)
    r0 = scattering_blocks(backing).r
    C0 = I2+r0
    B = 0.7PAULI[2]-0.2PAULI[4]
    tangent = -im*C0*B*C0
    tangent_rows = []
    for epsilon in (1e-2,1e-3,1e-4,1e-5)
        Z = epsilon*B
        rexact = (r0-im*Z*C0)/(I2+im*Z*C0)
        rtransfer = scattering_blocks(sheet(Z)*backing).r
        @assert norm(rexact-rtransfer) < 1e-11
        rminus = scattering_blocks(sheet(-Z)*backing).r
        error = norm((rtransfer-rminus)/(2epsilon)-tangent)
        push!(tangent_rows,(epsilon,error,norm(rtransfer-r0-epsilon*tangent)))
    end
    @assert last(tangent_rows)[2] < 1e-8
    @assert last(tangent_rows)[2] < first(tangent_rows)[2]/1e5
    csv("rashba_tangent_errors.csv",["epsilon","derivative_error","linear_error"],tangent_rows)
    println("Noncommuting Mobius tangent errors: ",tangent_rows)

    # The Rashba layer is a derivative jump at the incident face of the barrier.
    jump = 0.4PAULI[2]
    rashba = sheet(jump/(2k))*barrier(4.0)
    csv("rashba_interface_factors.csv",headers,factor_stages(rashba,UNPOLARISED))

    # In the opaque limit the corrected reflection matrix is unitary.
    Q = Diagonal(decay)
    r_limit = (im*k*I2-Q-jump) \ (im*k*I2+Q+jump)
    @assert norm(r_limit'*r_limit-I2) < 1e-11
    @assert norm(spin(UNPOLARISED)-spin(r_limit*UNPOLARISED*r_limit')) < 1e-11
    reflection_at(width) = scattering_blocks(sheet(jump/(2k))*barrier(width)).r
    @assert norm(reflection_at(8)-r_limit) < 0.01*norm(reflection_at(1)-r_limit)
end

main()
