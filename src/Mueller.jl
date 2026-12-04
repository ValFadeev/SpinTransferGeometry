const DIRECTION_SPIN_BASIS = [kron(PAULI[mu], PAULI[nu]) for mu in 1:4 for nu in 1:4]

"""Build the Spin-Mueller-Jones observable tensor for a direction-spin transfer matrix."""
function spin_mueller_jones(T::AbstractMatrix)
    M = Matrix{Float64}(undef, 16, 16)
    Tc = ComplexF64.(T)
    size(Tc) == (4, 4) || throw(ArgumentError("Spin-Mueller-Jones transfer matrix must be 4x4"))

    for row in eachindex(DIRECTION_SPIN_BASIS)
        left = DIRECTION_SPIN_BASIS[row]
        for col in eachindex(DIRECTION_SPIN_BASIS)
            right = DIRECTION_SPIN_BASIS[col]
            M[row, col] = real(tr(left * Tc * right * Tc') / 4)
        end
    end
    return M
end
