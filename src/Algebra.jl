const PAULI = (
    ComplexF64[1 0; 0 1],
    ComplexF64[0 1; 1 0],
    ComplexF64[0 -im; im 0],
    ComplexF64[1 0; 0 -1],
)

const SYMPLECTIC_FORM = ComplexF64[
    0 0 1 0
    0 0 0 1
    -1 0 0 0
    0 -1 0 0
]

const PSEUDOUNITARY_METRIC = ComplexF64[
    1 0 0 0
    0 1 0 0
    0 0 -1 0
    0 0 0 -1
]
