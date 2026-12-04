"""
    iwasawa(G)

Return the ordered factors `K, A, N` of a real symplectic transfer matrix in
standing-wave coordinates (all fields followed by all scaled derivatives).
Implements T.-Y. Tam's Cholesky construction, doi:10.1016/j.aml.2006.03.001.
"""
function iwasawa(G::AbstractMatrix{<:Real})
    n, remainder = divrem(size(G, 1), 2)
    size(G, 1) == size(G, 2) && n > 0 && iszero(remainder) ||
        throw(DimensionMismatch("expected a 2n × 2n standing-wave matrix"))
    gram = G' * G
    upper = cholesky(Symmetric(gram[1:n, 1:n])).U
    D = Diagonal(diag(upper))
    Q = D \ upper
    inverse_transpose = inv(Q')
    zeros_n = zeros(eltype(upper), n, n)
    A = [D zeros_n; zeros_n inv(D)]
    N = [Q D^(-2)*inverse_transpose*gram[1:n, n+1:2n]; zeros_n inverse_transpose]
    K = G / (A*N)
    return (; K, A, N)
end
