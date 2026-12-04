# julia --project=. scripts/spin_valve_angle.jl [output_directory]
using LinearAlgebra
using SpinTransferGeometry

function angle_row(angle)
    energy = 0.35 + 1e-8im
    device = lead_fm_nm_fm_lead(analyzer_angle=angle)
    r = scattering_blocks(transfer_matrix(device, energy)).r
    spectrum = reverse(eigvals(Hermitian(r' * r)))
    lambda = weyl_coordinates_from_reflection(r)
    @assert -1e-8 <= last(spectrum) <= first(spectrum) <= 1 + 1e-8
    @assert lambda[1] >= lambda[2] >= 0

    return (angle, angle/pi, lambda..., lambda[1]-lambda[2])
end

function main()
    output = isempty(ARGS) ? joinpath(@__DIR__, "..", "figures", "data") : abspath(only(ARGS))
    mkpath(output)
    open(joinpath(output, "lead_fm_nm_fm_lead_angle.csv"), "w") do io
        println(io, "angle,angle_over_pi,lambda_1,lambda_2,delta_lambda")
        for angle in range(0.0, pi; length=96)
            println(io, join(angle_row(angle), ','))
        end
    end
end

main()
