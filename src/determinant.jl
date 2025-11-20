using Symbolics
using LinearAlgebra
using Nemo

# Define symbolic variables
@variables E I L ω β λ

# Define the 4x4 matrix
matrix = [
    648*λ - (ω^2)/3    0             -324*λ      54*L*λ;
    0                 24*L^2*λ      -54*λ        6*L^2*λ;
    -324*λ            -54*λ          648*λ - (ω^2)/3  54*L*λ;
    54*L*λ            6*L^2*λ        0          24*L^2*λ
]

# Compute the determinant
det_matrix = det(Matrix(matrix))

# Solve for ω^2
equation = det_matrix ~ 0  # Set determinant to zero
sol = symbolic_solve(equation, ω)

println("\nNatural frequencies (ω^4):")
println(sol)


