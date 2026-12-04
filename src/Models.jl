"""Construct a nonmagnetic lead layer for model stacks."""
function lead_layer(; label::AbstractString="Lead", potential::Real=0.0)
    return Layer(label=label, potential=potential)
end

"""Construct a ferromagnetic layer with nonzero exchange splitting and an in-plane polarization angle."""
function ferromagnet_layer(;
    label::AbstractString="FM",
    potential::Real=0.2,
    polarization_angle::Real=0.0,
    exchange_splitting::Real=0.05,
    length::Real=4.0,
)
    iszero(exchange_splitting) && throw(ArgumentError("FM layers require nonzero exchange_splitting"))
    return Layer(
        label=label,
        potential=potential,
        polarization_angle=polarization_angle,
        exchange_splitting=exchange_splitting,
        length=length,
    )
end

"""Construct a normal-metal layer for model stacks."""
function normal_layer(;
    label::AbstractString="NM",
    potential::Real=0.0,
    length::Real=12.0,
)
    return Layer(label=label, potential=potential, length=length)
end

"""Construct a Lead/FM/Lead model device."""
function lead_fm_lead(;
    lead_potential::Real=0.0,
    fm_potential::Real=0.2,
    fm_angle::Real=0.0,
    fm_exchange_splitting::Real=0.05,
    fm_length::Real=4.0,
)
    return Device([
        lead_layer(label="Lead L", potential=lead_potential),
        ferromagnet_layer(
            label="FM",
            potential=fm_potential,
            polarization_angle=fm_angle,
            exchange_splitting=fm_exchange_splitting,
            length=fm_length,
        ),
        lead_layer(label="Lead R", potential=lead_potential),
    ])
end

"""Construct a Lead/FM/NM/FM/Lead model device."""
function lead_fm_nm_fm_lead(;
    lead_potential::Real=0.0,
    polarizer_potential::Real=0.2,
    polarizer_angle::Real=0.0,
    polarizer_exchange_splitting::Real=0.03,
    polarizer_length::Real=3.0,
    spacer_potential::Real=0.0,
    spacer_length::Real=12.0,
    analyzer_potential::Real=0.2,
    analyzer_angle::Real=0.6,
    analyzer_exchange_splitting::Real=0.04,
    analyzer_length::Real=4.0,
)
    return Device([
        lead_layer(label="Lead L", potential=lead_potential),
        ferromagnet_layer(
            label="Polarizer",
            potential=polarizer_potential,
            polarization_angle=polarizer_angle,
            exchange_splitting=polarizer_exchange_splitting,
            length=polarizer_length,
        ),
        normal_layer(
            label="NM",
            potential=spacer_potential,
            length=spacer_length,
        ),
        ferromagnet_layer(
            label="Analyzer",
            potential=analyzer_potential,
            polarization_angle=analyzer_angle,
            exchange_splitting=analyzer_exchange_splitting,
            length=analyzer_length,
        ),
        lead_layer(label="Lead R", potential=lead_potential),
    ])
end
