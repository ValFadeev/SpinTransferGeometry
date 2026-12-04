"""Ordered Cartan radii of a transfer matrix in flux-normalised travelling-wave coordinates."""
weyl_coordinates(T::AbstractMatrix) = weyl_coordinates_from_reflection(scattering_blocks(T).r)

"""Return atanh of the reflection singular values, largest first. Perfect reflection gives Inf."""
function weyl_coordinates_from_reflection(r::AbstractMatrix)
    values = svdvals(r)
    all(s -> s <= 1 + 1e-8, values) ||
        throw(DomainError(values, "reflection exceeds unity; check flux normalisation"))
    return atanh.(min.(values, 1))
end
