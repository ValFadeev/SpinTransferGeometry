module SpinTransferGeometry

using LinearAlgebra

include("Algebra.jl")
include("Device.jl")
include("Models.jl")
include("Transfer.jl")
include("Scattering.jl")
include("Mueller.jl")
include("Iwasawa.jl")
include("Weyl.jl")

export Device, Layer, lead_fm_lead, lead_fm_nm_fm_lead, transfer_matrix,
       scattering_blocks, weyl_coordinates, weyl_coordinates_from_reflection,
       iwasawa, spin_mueller_jones, PAULI, SYMPLECTIC_FORM, PSEUDOUNITARY_METRIC

end
