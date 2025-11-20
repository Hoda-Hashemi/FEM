using LinearAlgebra
using LinearSolve

#* Getting number of elements in the structure Int
function PromptElement()
    println("Enter the number of elements in your structure: ")
    input = readline()
    number_elements= parse(Int, input)
    return number_elements
end

function PromptPolar(number_elements::Int)
    all_coords = zeros(Float64, number_elements, 4)
    for i in 1:number_elements
        println("Enter the 'Node1 Node2 Length Angle' for Element $i: ")
        input = readline()  # Read user input
        coords = parse.(Float64, split(input)) 
        all_coords[i, :] = coords 
    end
    return all_coords
end

#* Getting user input for constants Float64
function get_user_input(prompt::String)
    println(prompt)
    input = readline()
    return parse.(Float64, split(input))
end

number_elements = PromptElement()
println("Number of elements: ", number_elements)

Mat = PromptPolar(number_elements)

Node1 = reshape(Mat[:,1],number_elements,1)
Node1 = Int.(Node1)
Node2 = reshape(Mat[:,2],number_elements,1)
Node2 = Int.(Node2)

Length = Mat[:,3]
Angle = Mat[:,4]

E = get_user_input("Enter the value for E for each element: ")
I = get_user_input("Enter the value I for each element: ")
A = get_user_input("Enter the value A for each element: ")

function StiffnessMatrices(N1:: Matrix{Int64},N2:: Matrix{Int64},I::Vector{Float64}, E::Vector{Float64}, number_elements::Int, Length::Vector{Float64}, Angle::Vector{Float64}, A::Vector{Float64})
    
    combinednodes = vcat(Node1,Node2)
    uniquenodes=[]
    for i in 1:length(combinednodes)
        if combinednodes[i] ∉ uniquenodes
            push!(uniquenodes,combinednodes[i])
        end
    end

    #* dof = d_1x, d_1y, θ_1, d_2x, d_2y, θ_2, ...
    dof = 3*length(uniquenodes)

    #* dof_local = d_1, θ_1, d_2, θ_2
    dof_local = 2*length(uniquenodes)

    K_local = zeros(Float64, dof_local, dof_local)
    ke_minis_local= []

    K = zeros(Float64, dof, dof)
    Ke_minis=[]
    
    for i in 1:number_elements
        #computing chuncks:
        c = cosd.(Angle[i])
        s = sind.(Angle[i])
        L_i = Length[i]
        A_i = A[i]
        I_i= I[i]
        E_i= E[i]

        #&Global 
        Ke = ((E_i*I_i)/L_i^3) .*[ 
            12*s^2 -12*s*c -6*L_i*s -12*s^2 12*s*c -6*L_i*s;
            -12*s*c 12*c^2 6*L_i*c 12*s*c -12*c^2 6*L_i*c;
            -6*L_i*s 6*L_i*c 4*L_i^2 6*L_i*s -6*L_i*c 2*L_i^2;
            -12*s^2 12*s*c 6*L_i*s 12*s^2 -12*s*c 6*L_i*s;
            12*s*c -12*c^2 -6*L_i*c -12*s*c 12*c^2 -6*L_i*c;
            -6*L_i*s 6*L_i*c 2*L_i^2 6*L_i*s -6*L_i*c 4*L_i^2
        ]
        push!( Ke_minis, Ke)
        n1,n2 = N1[i], N2[i]
        #* Assemble the global stiffness matrix
        K[3*n1-2:3*n1, 3*n1-2:3*n1] += Ke[1:3, 1:3]
        K[3*n1-2:3*n1, 3*n2-2:3*n2] += Ke[1:3, 4:6]
        K[3*n2-2:3*n2, 3*n1-2:3*n1] += Ke[4:6, 1:3]
        K[3*n2-2:3*n2, 3*n2-2:3*n2] += Ke[4:6, 4:6]
        
        #&local
        k = ((E_i* I_i )/L_i^3) .* [
            12 6*L_i -12 6*L_i;
            6*L_i 4*L_i^2 -6*L_i 2*L_i^2;
            -12 -6*L_i 12 -6*L_i;
            6*L_i 2*L_i^2 -6*L_i 4*L_i^2
        ]

        push!(ke_minis_local, k)
        K_local[2*n1-1:2*n1, 2*n1-1:2*n1] += k[1:2, 1:2]
        K_local[2*n1-1:2*n1, 2*n2-1:2*n2] += k[1:2, 3:4]
        K_local[2*n2-1:2*n2, 2*n1-1:2*n1] += k[3:4, 1:2]
        K_local[2*n2-1:2*n2, 2*n2-1:2*n2] += k[3:4, 3:4]

    end
    
    return K, Ke_minis, K_local, ke_minis_local
end

K,Ke_minis, K_local, Ke_minis_local = StiffnessMatrices(Node1,Node2,I, E, number_elements, Length, Angle, A)

println("K: ", K)

#* Getting displacements and Forces
#^ Boundary Conditions
BC= get_user_input("Enter the indices of the nodes with Homogeneous Boundary Conditions, d1x d1y ϕ1 d2x d2y ϕ2 ... : ")
BC = Int.(BC)

#^ Forces
F_M = get_user_input("Enter all the (Global) values for the Forces and Moments, f1x f1y m1 f2x f2y m2 ...: ")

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
function Solving4Displacement(K::Matrix{Float64}, BC::Vector{Int64}, FM::Vector{Float64})
    Kᵣ = BufferSquareMatrix(float(K), BC)
    Fᵣ = BufferColumnVector(FM, BC)

    # Solve for the displacements using linear solve

    prob = LinearProblem(Kᵣ, Fᵣ)
    linsolve = init(prob)
    dᵣ = solve(linsolve)

    #attach to the main d 
    d = zeros(Float64, size(K,1))
    d[setdiff(1:size(K,1), BC)] = dᵣ
    return d
end
d = Solving4Displacement(K, BC, F_M)
println("Global Deflections and Rotations: ", d)

#* Global to local 
function Trans(Angle::Vector{Float64}, number_elements::Int, Node1::Matrix{Int64}, Node2::Matrix{Int64}, d::Vector{Float64})
    Transformation = []
    d_trans =[]
    for i in 1:number_elements
        c = cosd(Angle[i])
        s = sind(Angle[i])
        T = [
            -s c 0 0 0 0;
            0 0 1 0 0 0;
            0 0 0 -s c 0;
            0 0 0 0 0 1
        ] 
        push!(Transformation, T)

        n1,n2 = Node1[i], Node2[i]
        d1 = d[3*n1-1:3*n1+1]
        d2 = d[3*n2-1:3*n2+1]

        d_local = T*[d1;d2]
        push!(d_trans, d_local)
    end
    return Transformation, d_trans
end
T_minis, d_local = Trans(Angle, number_elements, Node1, Node2, d)

#*Solving for F for each element in local system
function Local_F(Ke_minis_local::Array{Array{Float64,2},1}, d_local::Array{Array{Float64,1},1}, number_elements::Int)
    resultsLocal=[]
    for i in 1:number_elements
        Ke_local = Ke_minis_local[i]
        d_local_i = d_local[i]
        F_local = Ke_local*d_local_i
        push!(resultsLocal, F_local)
    end
    return resultsLocal
end
F_local = Local_F(Ke_minis_local, d_local, number_elements)

#* Getting the Effective Forces in Global System
function KD2F(d::Vector{Float64}, K::Matrix{Float64})
    Fₑ= K*d
    return Fₑ
end

Effective = KD2F(d, K)
println("Effective Reactions and Moments in Global System: ", Effective)

#! Check this while solving Do not do it for not discretized problems
#take from the user the values discretized 
did_you = get_user_input("Did you discretize the loads and moments? (1 for yes, 0 for no): ")
did_you = Int.(did_you)

if did_you == [1]
    #* take the values you want to subtract
    F_M = get_user_input("Enter all the -discretized- values for the Forces and Moments, f1x f1y m1 f2x f2y m2 ...: ")
    Global = Effective - F_M
    println("Global Forces and Moments: ", Global)
else 
    Global = Effective
    println("Global Forces and Moments: ", Global)

end
    
#* Internal Forces

function Internal_F(Ke_minis::Vector{Any}, d::Vector{Float64}, number_elements::Int64, N1::Matrix{Int64}, N2::Matrix{Int64})

    resultsInternal=[]
    for i in 1:number_elements
        n1,n2 = N1[i], N2[i]

        meow1 = 2*n1-1
        meow2 = 2*n1
        meow3 = 2*n2-1
        meow4 = 2*n2

        # d1 = d[meow1:meow2]
        # d2 = d[meow3:meow4]

        #want to take the first 2 rows and columns of the global stiffness matrix
        # K_internal = K[[meow1, meow2, meow3, meow4], [meow1, meow2, meow3, meow4]]
    
        indices_to_keep = vcat(meow1:meow2, meow3:meow4)

        # Indices to remove (all other indices)
        BC = setdiff(1:size(K, 1), indices_to_keep)

        d_reduced = BufferColumnVector(d, BC)
        # Solve for the internal forces
        F_internal = Ke_minis[i] * d_reduced
        push!(resultsInternal, F_internal)

    end
    return resultsInternal
end

Internal = Internal_F(Ke_minis, d, number_elements, Node1, Node2)
#for each element i want to print the internal forces:
for i in 1:number_elements
    println("Internal Forces for Element $i: ", Internal[i])
    
end

println("Internal Forces: ", Internal)

