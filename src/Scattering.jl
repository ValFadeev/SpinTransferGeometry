"""
    scattering_blocks(T)

Extract the scattering amplitudes for a transfer matrix mapping right amplitudes
to left amplitudes, with forward channels first. Left incidence gives transmission
`tp` and reflection `r`; right incidence gives transmission `t` and reflection `rp`.
"""
function scattering_blocks(T::AbstractMatrix)
    n, remainder = divrem(size(T, 1), 2)
    size(T, 1) == size(T, 2) && n > 0 && iszero(remainder) ||
        throw(DimensionMismatch("expected a 2n × 2n transfer matrix"))
    left, right = 1:n, n+1:2n
    a = factorize(T[left, left])
    b, c, d = T[left, right], T[right, left], T[right, right]
    tp = a \ Matrix{eltype(T)}(I, n, n)
    rp = -(a \ b)
    return (; tp, rp, t=d+c*rp, r=c*tp)
end
