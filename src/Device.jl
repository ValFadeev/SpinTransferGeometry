struct Layer
    label::String
    potential::Float64
    polarization_angle::Float64
    exchange_splitting::Float64
    length::Float64
end

"""Construct a layer for the piecewise-constant exchange model."""
function Layer(;
    label::AbstractString="",
    potential::Real=0.0,
    polarization_angle::Real=0.0,
    exchange_splitting::Real=0.0,
    length::Real=0.0,
)
    return Layer(
        String(label),
        Float64(potential),
        Float64(polarization_angle),
        Float64(exchange_splitting),
        Float64(length),
    )
end

struct Device
    layers::Vector{Layer}
end

"""Construct a device from an ordered collection of layers."""
Device(layers::AbstractVector{Layer}) = Device(collect(layers))

"""Return the interface positions, measured from the first lead boundary."""
coordinates(device::Device) = cumsum([l.length for l in device.layers[1:end-1]])
