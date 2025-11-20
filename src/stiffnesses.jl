using LinearSolve 
using LinearAlgebra
#2D after getting the elemental stiffness matrix
#*number of elements 
function PromptElement()
    println("Enter the number of elements in your structure: ")
    input = readline()
    number_elements= parse(Int, input)
    return number_elements
end

number_elements = PromptElement()
nodes = number_elements + 1
dof = 2*nodes

#* adding 6 by 6 to 8 by 8
mat = zeros(Float64,dof,dof)

mat[1:6, 1:6] .= K

#* take Boundary conditions and forces 
BC= get_user_input("Enter the indices of the nodes with Homogeneous Boundary Conditions for one dimension, separated by spaces: i.e, 1 2 3 4 -> correspond to d1x d2x d3x d4x: ")
BC = Int.(BC)
#^ Known displacements
δ = get_user_input("Enter the values for the known displacements as 'Index of δx δx Indexof δy δy',i.e: 1 δ₁x 2 δ₁y 3 δ₂x 4 δ₂y: ")
#^ Forces
Forces = get_user_input("Enter the values for the force as 'Index of Fx Fx Index of Fy Fy',i.e:\n3 F₃x 4 F₃y 5 F₅x 6 F₅y, otherwise it is considered 0: ")

#* Reduction functions
function BufferSquareMatrix(K::Matrix{Float64}, BC::Vector{Int64}) 
    Buffer = trues(size(K,1))
    Buffer[BC] .= false
    Kᵣ = K[Buffer, Buffer]
    return Kᵣ
end

function BufferColumnVector(F::Vector{Float64}, BC::Vector{Int64})
    Buffer = trues(size(K,1))
    Buffer[BC] .= false
    Fᵣ = F[Buffer]
    return Fᵣ
end

function is_zero_column(matrix, col_index)
    return all(matrix[:, col_index] .== 0.0)
end

#* Solving for the displacements 
function Solving4Displacement(K::Matrix{Float64}, BC::Vector{Int64}, δ::Vector{Float64}, Forces::Vector{Float64})
    # Parse known displacements
    index_knowns = []
    knowns = []
    for i in 1:2:length(δ)
        push!(index_knowns, Int(δ[i]))
        push!(knowns, δ[i+1])
    end

    # Parse Forces
    index_F = []
    F = []
    for i in 1:2:length(Forces)
        push!(index_F, Int(Forces[i]))
        push!(F, Forces[i+1])
    end

    # Construct the full force vector
    Force = zeros(Float64, size(K,1))
    for i in 1:length(index_F)
        Force[index_F[i]] = F[i]
    end

    Kᵣ = BufferSquareMatrix(float(K), BC)
    Fᵣ = BufferColumnVector(Force, BC)

    # Solve for the displacements using linear solve
    if isempty(δ) == true 

        prob = LinearProblem(Kᵣ, Fᵣ)
        linsolve = init(prob)
        dᵣ = solve(linsolve)

        #attach to the main d 
        d = zeros(Float64, size(K,1))
        d[setdiff(1:size(K,1), BC)] = dᵣ
    else   
        K_copy = copy(K)
        #* K with zeros
        for i in index_knowns
            K_copy[:, i] .= 0.0
        end
        #* reduced K with zeros
        Kᵣ_copy= BufferSquareMatrix(K_copy, BC)
        #*identifier for zeros
        zero_columns = [i for i in 1:size(Kᵣ_copy, 2) if is_zero_column(Kᵣ_copy, i)]
        #* K reduced without zeros
        k_new = Kᵣ[:, setdiff(1:size(Kᵣ, 2), zero_columns)]
        for i in 1:length(index_knowns)
            Force -= K[:, index_knowns[i]] .* knowns[i]
        end
        f_new = BufferColumnVector(Force, BC)
        prob = LinearProblem(k_new, f_new)
        linsolve = init(prob)
        dᵣ = solve(linsolve)
        d = zeros(Float64, size(K,1))
        d[setdiff(1:size(K,1),index_knowns,BC)] = dᵣ
        d[index_knowns] = knowns
    end
    return d
end

d = Solving4Displacement(K, BC, δ, Forces)
println("Displacements: ", d)

#* Getting the Forces
Forces = K*d

# #* B matrix- For transformation i need to use T also!
#*Then i defined transformation directly [-1 0 1 0] * T and not 1/L by [-1 0 1 0]  
# function StrainDisplacement(Length::Vector{Float64})
#     B = zeros(Float64,length(Length),2)

#     for i in 1:length(Length)

#         B[i,1] = -1/Length[i]
#         B[i,2] = 1/Length[i]
#     end
#     return B
# end

# B = StrainDisplacement(Length)
# println("Strain Displacement Matrix: ", B)
function TransformationT(l::Vector{Float64}, m::Vector{Float64}, number_elements::Int)
    miniblocks= []
    #*building blocks for all elements
    for i in 1:number_elements
        block = [-l[i], -m[i],l[i], m[i]]
        push!(miniblocks, block)
    end
    return miniblocks
end
T = TransformationT(l,m,number_elements)

#! Insert the nodes from the connectivity Table
Node1 = [1 1]
Node2 = [2 3]

L = [5 10]

#*Element strain in Global Coordinates for each element 
function ElementStrain_Polar(d::Vector{Float64}, L::Vector{Float64},T::Vector{Any},Node1::Matrix{Int64},Node2::Matrix{Int64})
    # B= StrainDisplacement(L)
    ϵ = zeros(length(L))
    for i in 1:length(L)
        one, two = Node1[i],Node2[i]
        ones1 = d[2*one-1]
        ones2 = d[2*one]
        twos1 = d[2*two-1]
        twos2 = d[2*two]
        meow =vcat(ones1, ones2, twos1,twos2)
        ϵ[i] = ((1/L[i]) .* T[i])' * meow
    end
    return ϵ 
end

strain = ElementStrain_Polar(d,Length,T,Node1,Node2)
println("Strain: ",  strain)

function Stress(E:: Vector{Float64}, strain::Vector{Float64})
    σ = zeros(Float64, length(strain))
    for i in 1:length(strain)
        σ[i] = E[i]*strain[i]
    end
    return σ
end

σ = Stress(E, strain)
println("Stress: ", σ)

function Tension(σ:: Vector{Float64}, A::Vector{Float64})
    T = zeros(Float64, length(σ))
    for i in 1:length(σ)
        T[i] = σ[i]*A[i]
    end
    return T
end

tension = Tension(σ, A)
println("Tension: ", tension)

end

function Internal_F(K::Matrix{Float64}, d::Vector{Float64}, number_elements::Int64, N1::Matrix{Int64}, N2::Matrix{Int64})

resultsInternal=[]
for i in 1:number_elements
    n1,n2 = N1[i], N2[i]

    meow1 = 2*n1-1
    meow2 = 2*n1
    meow3 = 2*n2-1
    meow4 = 2*n2

    d1 = d[meow1:meow2]
    d2 = d[meow3:meow4]

    #want to take the first 2 rows and columns of the global stiffness matrix
    # K_internal = K[[meow1, meow2, meow3, meow4], [meow1, meow2, meow3, meow4]]

    indices_to_keep = vcat(meow1:meow2, meow3:meow4)

    # Indices to remove (all other indices)
    BC = setdiff(1:size(K, 1), indices_to_keep)

    # Call the function to get the reduced matrix
    K_reduced = BufferSquareMatrix(K, BC)

    # Solve for the internal forces
    F_internal = K_reduced * [d1 ;d2]
    push!(resultsInternal, F_internal)

end
return resultsInternal
end

Internal = Internal_F(K, d, number_elements, Node1, Node2)
#for each element i want to print the internal forces:
for i in 1:number_elements
println("Internal Forces for Element $i: ", Internal[i])

end

println("Internal Forces: ", Internal)

