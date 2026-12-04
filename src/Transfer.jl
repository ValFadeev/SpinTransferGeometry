"""Apply the same spin rotation in both directions of the four-component amplitude basis."""
function spin_block_rotation(phi::Real)::Matrix{ComplexF64}
    c = cos(phi / 2)
    s = sin(phi / 2)
    return ComplexF64[
        c -s 0 0
        s c 0 0
        0 0 c -s
        0 0 s c
    ]
end

"""Return the spin-resolved longitudinal wave vectors for a layer."""
function wave_vector(
    energy::Number,
    k_parallel::Real,
    potential::Real,
    exchange_splitting::Real,
)::Tuple{ComplexF64, ComplexF64}
    transverse = ComplexF64(energy) - Float64(potential) - Float64(k_parallel)^2
    up = sqrt(transverse - Float64(exchange_splitting) / 2)
    down = sqrt(transverse + Float64(exchange_splitting) / 2)
    return up, down
end

"""Return the spin-resolved longitudinal wave vectors for a layer."""
function wave_vector(energy::Number, k_parallel::Real, layer::Layer)::Tuple{ComplexF64, ComplexF64}
    return wave_vector(energy, k_parallel, layer.potential, layer.exchange_splitting)
end

"""Return the spin-resolved longitudinal wave vectors for all layers in a device."""
function wave_vectors(device::Device, energy; k_parallel::Real=0.0)
    return [wave_vector(ComplexF64(energy), k_parallel, layer) for layer in device.layers]
end

"""Build the local basis matrix at longitudinal coordinate `y`."""
function xmatrix(k::Tuple{ComplexF64, ComplexF64}, y::Real)::Matrix{ComplexF64}
    kup, kdown = k
    eup = exp(im * kup * y)
    edown = exp(im * kdown * y)
    eup_inv = exp(-im * kup * y)
    edown_inv = exp(-im * kdown * y)

    return ComplexF64[
        eup 0 eup_inv 0
        0 edown 0 edown_inv
        im * kup * eup 0 -im * kup * eup_inv 0
        0 im * kdown * edown 0 -im * kdown * edown_inv
    ]
end

"""Build the inverse local basis matrix at longitudinal coordinate `y`."""
function xmatrix_inv(k::Tuple{ComplexF64, ComplexF64}, y::Real)::Matrix{ComplexF64}
    kup, kdown = k
    eup = exp(im * kup * y)
    edown = exp(im * kdown * y)
    eup_inv = exp(-im * kup * y)
    edown_inv = exp(-im * kdown * y)

    return ComplexF64.(0.5 * [
        eup_inv 0 eup_inv / (im * kup) 0
        0 edown_inv 0 edown_inv / (im * kdown)
        eup 0 -eup / (im * kup) 0
        0 edown 0 -edown / (im * kdown)
    ])
end

"""Build the layer-to-layer transfer factor at interface position `y`."""
function interface_transfer(
    k_left::Tuple{ComplexF64, ComplexF64},
    k_right::Tuple{ComplexF64, ComplexF64},
    theta_left::Real,
    theta_right::Real,
    y::Real,
)::Matrix{ComplexF64}
    return xmatrix_inv(k_left, y) * spin_block_rotation(theta_left - theta_right) * xmatrix(k_right, y)
end

"""Multiply transfer factors between layer indices `m` and `n`, returning identity when `m == n`."""
function transfer_matrix(
    ks::AbstractVector{<:Tuple},
    ys::AbstractVector{<:Real},
    ps::AbstractVector{<:Real},
    m::Integer,
    n::Integer,
)::Matrix{ComplexF64}
    1 <= m <= n <= length(ks) || throw(ArgumentError("expected 1 <= m <= n <= $(length(ks))"))
    length(ys) == length(ks) - 1 || throw(ArgumentError("expected one interface coordinate per adjacent layer pair"))
    length(ps) == length(ks) || throw(ArgumentError("expected one polarization angle per layer"))
    m == n && return Matrix{ComplexF64}(I, 4, 4)

    total = Matrix{ComplexF64}(I, 4, 4)
    for index in m:(n - 1)
        total *= interface_transfer(ks[index], ks[index + 1], ps[index], ps[index + 1], ys[index])
    end
    return total
end

"""Compute the transfer matrix for a device at the requested energy."""
function transfer_matrix(device::Device, energy; k_parallel::Real=0.0, m::Integer=1, n::Integer=length(device.layers))
    ks = wave_vectors(device, energy; k_parallel=k_parallel)
    ys = coordinates(device)
    ps = [layer.polarization_angle for layer in device.layers]
    return transfer_matrix(ks, ys, ps, m, n)
end
