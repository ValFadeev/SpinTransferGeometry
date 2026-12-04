using LinearAlgebra
using Test
using SpinTransferGeometry

const I2 = Matrix{Float64}(I, 2, 2)
const C = [I2 I2; im*I2 -im*I2] / sqrt(2)

@testset "Rectangular spin stacks" begin
    single = lead_fm_lead(fm_angle=0.0, fm_length=2.5)
    @test SpinTransferGeometry.coordinates(single) == [0.0, 2.5]
    device = lead_fm_nm_fm_lead()
    @test SpinTransferGeometry.coordinates(device) == [0.0, 3.0, 15.0, 19.0]
    @test transfer_matrix(device, 0.35; m=2, n=2) ≈ I
    T = transfer_matrix(device, 0.35)
    @test T' * PSEUDOUNITARY_METRIC * T ≈ PSEUDOUNITARY_METRIC
    @test transpose(T) * SYMPLECTIC_FORM * T ≈ SYMPLECTIC_FORM
    @test T ≈ transfer_matrix(device, 0.35; m=1, n=3) * transfer_matrix(device, 0.35; m=3, n=5)
    blocks = scattering_blocks(T)
    S = [blocks.r blocks.t; blocks.tp blocks.rp]
    @test S' * S ≈ I
    @test T * [blocks.tp blocks.rp; zero(I2) I2] ≈ [I2 zero(I2); blocks.r blocks.t]
    @test weyl_coordinates(T) ≈ log.(svdvals(T)[1:2])
    @test sech.(weyl_coordinates(T)) ≈ reverse(svdvals(blocks.tp))

    single_radii(θ) = weyl_coordinates(transfer_matrix(lead_fm_lead(fm_angle=θ), 0.30))
    @test all(θ -> single_radii(θ) ≈ single_radii(0), range(0, pi; length=8))
    first_angle = transfer_matrix(lead_fm_nm_fm_lead(analyzer_angle=0), 0.35 + 1e-8im)
    @test weyl_coordinates(first_angle) ≈ [0.5257168155, 0.4746195797] atol=1e-9
    @test_throws DimensionMismatch scattering_blocks(ones(3, 3))
    @test_throws DomainError weyl_coordinates_from_reflection(2I2)
    @test weyl_coordinates_from_reflection(I2) == [Inf, Inf]
end

@testset "Iwasawa factors and Spin–Mueller–Jones action" begin
    T = transfer_matrix(lead_fm_nm_fm_lead(), 0.41)
    G = C*T*C'
    @test norm(imag.(G)) < 1e-12
    (; K, A, N) = iwasawa(real.(G))
    @test K*A*N ≈ G
    @test K'*K ≈ I
    @test all(F -> transpose(F)*SYMPLECTIC_FORM*F ≈ SYMPLECTIC_FORM, (K, A, N))
    @test isdiag(A) && all(>(0), diag(A))
    @test diag(A)[1:2] .* diag(A)[3:4] ≈ ones(2)
    @test norm((N-I)^4) < 1e-12
    @test weyl_coordinates(C'*(A*N)*C) ≈ weyl_coordinates(T)
    k, a, n = (C'*F*C for F in (K, A, N))
    @test spin_mueller_jones(k)*spin_mueller_jones(a)*spin_mueller_jones(n) ≈ spin_mueller_jones(T)
    @test_throws DimensionMismatch iwasawa(ones(3, 3))

    # A z-axis spin rotation sends the x component into the xy plane.
    θ = 0.7
    u = cos(θ/2)*I2 - im*sin(θ/2)*PAULI[4]
    incident = zeros(16)
    incident[13:16] = [1, 1, 0, 0]
    rotated = spin_mueller_jones(kron(I2, u)) * incident
    @test rotated[13:16] ≈ [1, cos(θ), sin(θ), 0]
end
