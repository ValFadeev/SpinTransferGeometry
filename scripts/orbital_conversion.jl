# julia --project=. scripts/orbital_conversion.jl [output_directory]
# Reproduce the two-layer orbital factor stages using Julia's standard library.
using LinearAlgebra
using SpinTransferGeometry

const I3 = Matrix{Float64}(I, 3, 3)
const I6 = Matrix{Float64}(I, 6, 6)
const O3 = zeros(3, 3)
const SW = [I3 I3; im*I3 -im*I3] / sqrt(2)
const OMEGA = [O3 I3; -I3 O3]
const ETA = Diagonal([1, 1, 1, -1, -1, -1])
const EX, EY, EZ = eachcol(I3)
const ELL = [im * hcat((cross(axis, v) for v in eachcol(I3))...) for axis in eachcol(I3)]
const TWICE_QYZ = ELL[2]*ELL[3] + ELL[3]*ELL[2]
const XI = (EY + im*EZ) / sqrt(2)
const TOL = 1e-11

projector(axis) = I3 - axis*axis'
sheet(Z) = [I3 O3; -2Z I3]
spacer(phase) = [cos(phase)*I3 -sin(phase)*I3; sin(phase)*I3 cos(phase)*I3]

function scatter(G)
    transfer = SW' * G * SW
    @assert norm(transfer' * ETA * transfer - ETA) < TOL
    blocks = scattering_blocks(transfer)
    t, r = blocks.tp, blocks.r
    @assert norm(t'*t + r'*r - I3) < TOL
    radii = atanh.(svdvals(r))
    @assert norm(reverse(svdvals(t)) - sech.(radii)) < TOL
    state = t * XI
    probability = real(dot(state, state))
    mean_t(op) = real(dot(state, op*state)) / probability
    return (; t, r, radii, probability, dipole=mean_t(ELL[1]), twice_qyz=mean_t(TWICE_QYZ))
end

function check_single_sheet()
    P = projector(EZ)
    moment = ELL[1] + im*TWICE_QYZ
    @assert norm(ELL[1]*XI - XI) < TOL
    for zeta in range(-2, 2; length=81), singlet in (0.0, -zeta)
        Z = zeta*P + singlet*(I3-P)
        o = scatter(sheet(Z))
        @assert norm(o.t - inv(I3 + im*Z)) < TOL
        @assert norm(o.r - (o.t - I3)) < TOL
        multiplier = inv((1+im*singlet)*(1-im*zeta))
        @assert norm(o.t' * moment * o.t - multiplier*moment) < TOL
        if singlet == -zeta
            @assert abs(o.probability - 1/(1+zeta^2)) < TOL
            @assert norm(o.radii .- asinh(abs(zeta))) < TOL
            @assert abs(o.dipole + im*o.twice_qyz - cis(2atan(zeta))) < TOL
            if abs(zeta) == 1
                state = o.t*XI / sqrt(o.probability)
                target = (EY - sign(zeta)*EZ) / sqrt(2)
                @assert norm(state*state' - target*target') < TOL
            end
        else
            @assert abs(o.probability - (2+zeta^2)/(2*(1+zeta^2))) < TOL
            @assert abs(o.dipole - 2/(2+zeta^2)) < TOL
            @assert abs(o.twice_qyz - 2zeta/(2+zeta^2)) < TOL
        end
    end
end

function reciprocal_factors(G)
    (; K, A, N) = iwasawa(G)
    for factor in (G, K, A, N)
        @assert norm(factor' * OMEGA * factor - OMEGA) < TOL
    end
    @assert norm(K'*K - I6) < TOL
    @assert norm(K*A*N - G) < TOL
    return K, A, N
end

function main()
    check_single_sheet()
    axis = (EX + EZ) / sqrt(2)
    P1, P2 = projector(EZ), projector(axis)
    normal = cross(EZ, axis)
    ell_normal = sum(normal[j]*ELL[j] for j in 1:3)
    @assert norm(P1*P2 - P2*P1 - im*dot(EZ, axis)*ell_normal) < TOL
    Z1, Z2 = 0.60 * P1, -0.80 * P2
    G = sheet(Z1) * spacer(0.8) * sheet(Z2)
    reversed_pair = sheet(Z2) * spacer(0.8) * sheet(Z1)
    order_difference = SW' * (G - reversed_pair) * SW
    @assert norm(order_difference[1:3,1:3] - 0.48*sin(0.8)*ELL[2]) < TOL
    # The perpendicular p_y orbital scatters independently in both directions.
    py = EY*EY'
    spectator = [py O3; O3 py]
    @assert norm(G*spectator - spectator*G) < TOL
    K, A, N = reciprocal_factors(G)
    @assert norm((N - I6)^6) < TOL
    analyser(axis) = axis*axis'
    contrast = analyser((EY+EZ)/sqrt(2)) - analyser((EY-EZ)/sqrt(2))
    @assert norm(contrast + TWICE_QYZ) < TOL

    rows = NTuple{7, Float64}[]
    AN = A * N
    for (index, prefix) in enumerate((I6, N, AN, K * AN))
        o = scatter(prefix)
        push!(rows, (index-1, o.radii..., o.dipole, o.twice_qyz, o.probability))
    end
    @assert all(isapprox.(rows[3][2:4], rows[4][2:4]; atol=TOL))
    # The yz quadrupole has opposite signs at AN and KAN.
    @assert rows[3][6] > 0 > rows[4][6]
    output = isempty(ARGS) ? joinpath(@__DIR__, "..", "figures", "data") : abspath(only(ARGS))
    mkpath(output)
    open(joinpath(output, "orbital_factor_path.csv"), "w") do io
        println(io, "stage,lambda_1,lambda_2,lambda_3,dipole_x,twice_qyz,transmission")
        for row in rows
            println(io, join(row, ','))
        end
    end
    for row in rows
        println(row)
    end
end

main()
