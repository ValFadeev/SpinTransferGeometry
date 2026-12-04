# julia --project=. scripts/spin_mixing_example.jl [output_directory]
using LinearAlgebra
using SpinTransferGeometry

const ROOT = normpath(joinpath(@__DIR__, ".."))
const OUTPUT = isempty(ARGS) ? joinpath(ROOT, "figures", "data") : abspath(only(ARGS))
const I2 = Matrix{ComplexF64}(I, 2, 2)
const I4 = Matrix{ComplexF64}(I, 4, 4)
const Z2 = zeros(ComplexF64, 2, 2)
const ETA = PSEUDOUNITARY_METRIC
# Unit-normalised standing-wave coordinates (psi, psi'/k).
const C = [I2 I2; im*I2 -im*I2] / sqrt(2)
const CHI = ComplexF64[1, 1] / sqrt(2)
const BASIS = [kron(PAULI[mu], PAULI[nu]) for mu in 1:4 for nu in 1:4]

sheet(Z) = [I2+im*Z im*Z; -im*Z I2-im*Z]
propagation(length) = [exp(-im*length)*I2 Z2; Z2 exp(im*length)*I2]
observables(rho) = [real(tr(rho * G)) for G in BASIS]

function csv(path, headers, rows)
    open(path, "w") do io
        println(io, join(headers, ','))
        for row in rows
            println(io, join(row, ','))
        end
    end
end

function scattering_observables(T)
    S = scattering_blocks(T)
    transmitted = S.tp * CHI
    reflected = S.r * CHI
    probability = real(dot(transmitted, transmitted))
    reflection = real(dot(reflected, reflected))
    spin_t = [real(dot(transmitted, P * transmitted)) for P in PAULI[2:4]]
    spin_r = [real(dot(reflected, P * reflected)) for P in PAULI[2:4]]
    torque = [1.0, 0.0, 0.0] - spin_t - spin_r
    rho_R = vcat(transmitted, zeros(ComplexF64, 2))
    rho_R = rho_R * rho_R'
    rho_L = vcat(CHI, reflected)
    rho_L = rho_L * rho_L'
    JR, JL = observables(rho_R), observables(rho_L)
    # mu=z current components occupy rows 13:16, in 0,x,y,z order.
    @assert norm(T * rho_R * T' - rho_L) < 1e-11
    @assert abs(probability + reflection - 1) < 1e-11
    @assert abs(JL[13] - JR[13]) < 1e-11
    @assert norm(JL[14:16] - JR[14:16] - torque) < 1e-11
    return (; S, probability, polarization=spin_t/probability, torque, JR, JL)
end

function checked_iwasawa(T)
    # Tam’s Cholesky construction uses real standing-wave coordinates.
    G = C * T * C'
    @assert norm(imag.(G)) < 1e-11
    omega = SYMPLECTIC_FORM
    @assert norm(transpose(G) * omega * G - omega) < 1e-11
    result = iwasawa(real.(G))
    Kg, Ag, Ng = result.K, result.A, result.N
    @assert norm(Kg' * Kg - I4) < 1e-11
    for factor in (Kg, Ag, Ng)
        @assert norm(transpose(factor) * omega * factor - omega) < 1e-11
    end
    K, A, N = [C' * factor * C for factor in (Kg, Ag, Ng)]
    @assert norm(K*A*N-T) < 1e-11
    for factor in (K, A, N)
        @assert norm(factor' * ETA * factor - ETA) < 1e-11
    end
    @assert norm(K' * K-I4) < 1e-11
    @assert norm((Ng-I4)^4) < 1e-11
    M = spin_mueller_jones(T)
    product_M = spin_mueller_jones(K)*spin_mueller_jones(A)*spin_mueller_jones(N)
    @assert norm(M-product_M) < 1e-10
    o = scattering_observables(T)
    @assert norm(M * o.JR - o.JL) < 1e-11
    return (; K, A, N, Kg, Ag, Ng,
        reconstruction=norm(K*A*N-T), mueller_error=norm(M-product_M))
end

function factor_stages(T)
    f = checked_iwasawa(T)
    AN = f.A * f.N
    rows = []
    for (index, prefix) in enumerate((I4, f.N, AN, f.K * AN))
        @assert norm(prefix'*ETA*prefix-ETA) < 1e-10
        lambda = weyl_coordinates(prefix)
        o = scattering_observables(prefix)
        push!(rows, (index-1, lambda..., o.polarization...,
            o.probability, o.torque...))
    end
    @assert all(isapprox.(rows[3][2:3], rows[4][2:3]; atol=1e-10))
    py_an, pz_an = rows[3][5:6]
    py_kan, pz_kan = rows[4][5:6]
    @assert py_an < 0 < pz_an && pz_kan < 0 < py_kan
    return rows, f
end

function main()
    mkpath(OUTPUT)
    rows = []
    for zeta in range(-1.5, 1.5; length=301)
        T = sheet(zeta*PAULI[4])
        @assert norm(T'*ETA*T-ETA) < 1e-12
        lambda = weyl_coordinates(T)
        o = scattering_observables(T)
        phi = 2atan(zeta)
        expected_p = [cos(phi), sin(phi), 0]
        expected_torque = [sin(phi)^2, -sin(phi)*cos(phi), 0]
        @assert norm(lambda .- asinh(abs(zeta))) < 1e-11
        @assert norm(o.polarization-expected_p) < 1e-11
        @assert norm(o.torque-expected_torque) < 1e-11
        @assert abs(o.probability-1/(1+zeta^2)) < 1e-12
        push!(rows, (zeta, lambda..., o.probability,
            o.polarization..., o.torque...))
    end
    csv(joinpath(OUTPUT, "spin_mixing_sheet.csv"),
        ["zeta","lambda_1","lambda_2","transmission","px","py","pz",
         "torque_x","torque_y","torque_z"], rows)

    zeta = 0.5
    d = sqrt(1+4zeta^2)
    Z = zeta*PAULI[4]
    Kg = [I2/d 2Z/d; -2Z/d I2/d]
    Ag = [d*I2 Z2; Z2 I2/d]
    Ng = [I2 -2Z/d^2; Z2 I2]
    @assert norm(Kg*Ag*Ng-C*sheet(Z)*C') < 1e-12
    f = checked_iwasawa(sheet(Z))
    @assert norm(f.Kg-Kg)+norm(f.Ag-Ag)+norm(f.Ng-Ng) < 1e-11
    println("Single layer: lambda = ", weyl_coordinates(sheet(Z)))
    println("Single layer: Iwasawa log D = ", log(d))
    for sign in (1, -1)
        o = scattering_observables(sheet(sign*Z))
        println("Exchange sign ", sign, ": transmission=", o.probability,
            ", transmitted polarization=", o.polarization, ", torque=", o.torque)
    end

    # Two noncollinear magnetic layers, in the manuscript's angle convention.
    theta = pi/2
    m2 = -sin(theta)*PAULI[2]+cos(theta)*PAULI[4]
    Z1 = 0.35I2+0.55PAULI[4]
    Zsecond = 0.20I2+0.45m2
    L = 0.8
    pair = sheet(Z1)*propagation(L)*sheet(Zsecond)
    reversed_pair = sheet(Zsecond)*propagation(L)*sheet(Z1)
    commutator = Z1*Zsecond - Zsecond*Z1
    @assert norm(pair[1:2,1:2] - reversed_pair[1:2,1:2] - 2im*sin(L)*commutator) < 1e-12
    @assert norm(sheet(Z1)*sheet(Zsecond) - sheet(Z1+Zsecond)) < 1e-12
    stages, pf = factor_stages(pair)
    csv(joinpath(OUTPUT, "spin_mixing_factor_path.csv"),
        ["stage","lambda_1","lambda_2","px","py","pz","transmission",
         "torque_x","torque_y","torque_z"], stages)
    println("Noncollinear pair: lambda=", weyl_coordinates(pair))
    println("Noncollinear pair: reconstruction=", pf.reconstruction,
        ", Mueller composition error=", pf.mueller_error)
    println("Noncollinear pair: factor distances from identity=",
        [norm(F-I4) for F in (pf.K,pf.A,pf.N)])
    o = scattering_observables(pair)
    println("Noncollinear pair: polarization=", o.polarization, ", torque=", o.torque)
    # Resolve the total torque into the contributions from the two magnetic layers.
    right_state = vcat(o.S.tp*CHI,zeros(ComplexF64,2))
    spacer_state = sheet(Zsecond)*right_state
    Jmid = observables(spacer_state*spacer_state')
    torque_first = o.JL[14:16]-Jmid[14:16]
    torque_second = Jmid[14:16]-o.JR[14:16]
    @assert norm(torque_first+torque_second-o.torque) < 1e-11
    @assert abs(torque_first[3]) < 1e-11 # m1 = +z
    @assert abs(torque_second[1]) < 1e-11 # m2 = -x
    println("First layer torque=",torque_first,", second layer torque=",torque_second)

    # Check the delta-function limit of the rectangular layer.
    k = 1.0
    convergence = []
    exact = sheet(Z)
    for thickness in (0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001)
        device = lead_fm_lead(
            fm_potential=0.0, fm_exchange_splitting=4k*zeta/thickness,
            fm_length=thickness)
        T = transfer_matrix(device, k^2)
        o = scattering_observables(T)
        error = norm(T-exact)
        push!(convergence, (thickness,error,weyl_coordinates(T)...,
            o.polarization...,o.torque...))
        println("Finite-layer width=", thickness, ", transfer error=", error)
    end
    @assert last(convergence)[2] < 2e-4
    @assert last(convergence)[2] < first(convergence)[2]/100
    csv(joinpath(OUTPUT, "spin_mixing_thin_layer.csv"),
        ["width","transfer_error","lambda_1","lambda_2","px","py","pz",
         "torque_x","torque_y","torque_z"], convergence)

    pair_convergence = []
    # Global plane-wave amplitudes differ from boundary-local amplitudes by
    # a compact phase on the right. Match this convention before comparison.
    pair_global = pair * propagation(-L)
    for width in (0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001)
        device = lead_fm_nm_fm_lead(
            polarizer_potential=2*0.35/width,
            polarizer_exchange_splitting=4*0.55/width,
            polarizer_length=width,
            spacer_length=L,
            analyzer_potential=2*0.20/width,
            analyzer_exchange_splitting=4*0.45/width,
            analyzer_length=width,
            analyzer_angle=theta)
        T = transfer_matrix(device, 1.0)
        error = norm(T-pair_global)
        push!(pair_convergence, (width,error,weyl_coordinates(T)...))
        println("Noncollinear finite-layer width=",width,", transfer error=",error)
    end
    @assert last(pair_convergence)[2] < 1e-3
    @assert last(pair_convergence)[2] < first(pair_convergence)[2]/100
    csv(joinpath(OUTPUT, "spin_mixing_pair_thin_layer.csv"),
        ["width","transfer_error","lambda_1","lambda_2"],pair_convergence)
    println("All conservation, scattering, Iwasawa and Mueller checks passed.")
end

main()
