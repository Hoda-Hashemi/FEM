using PrettyTables
using LinearSolve
using LinearAlgebra 

#* Taking the number of Elements
function PromptElement()
    println("Enter the number of elements in your structure: ")
    input = readline()
    number_elements= parse(Int, input)
    return number_elements
end

#* Getting user input for constants Float64
function get_user_input(prompt::String)
    println(prompt)
    input = readline()
    return parse.(Float64, split(input))
end

number_elements = PromptElement()
println("Number of elements: ", number_elements)

#*Ask whether k is known or not:
which = get_user_input("Enter 1 if you know the stiffness k or 2 if you want to insert thevalues of E,A,L: ")
which= Int.(which)

if which ==[1]

    #* Stiffness for each element, nodes for each element
    function PromptInfo(number_elements::Int)
        Matrix = zeros(Float64, number_elements, 3)
        
        for i in 1:number_elements
            println("Enter the nodes and stiffness k for element $i, i.e ( 1 2 500 ): ")
            input = readline()  # Read user input
            stuff = parse.(Float64,split(input))
            Matrix[i,:] = stuff
        end
        return Matrix
    end
    Connectivity = PromptInfo(number_elements)

    #* Elements for the table
    Node1 = Connectivity[:, 1]
    Node2 = Connectivity[:, 2]

    Node1 = Int.(Node1)
    Node2 = Int.(Node2)

    k     = Connectivity[:, 3]

else
    #* Stiffness for each element, nodes for each element
    function PromptInfoPrime(number_elements::Int)
        Matrix = zeros(Float64, number_elements, 2)

        for i in 1:number_elements
            println("Enter the Node₁ Node₂ for element $i, i.e ( 1 2 ): ")
            input = readline()  # Read user input
            stuff = parse.(Float64,split(input))
            Matrix[i,:] = stuff
        end
        return Matrix
    end
    Connectivity = PromptInfoPrime(number_elements)

    #* Elements for the table
    Node1 = Connectivity[:, 1]
    Node2 = Connectivity[:, 2]

    Node1 = Int.(Node1)
    Node2 = Int.(Node2)

    #* Taking the values of E, A, and Length
    E = get_user_input("Enter the values for E, separated by spaces, E₁ E₂ ... Eₙ: ")

    A = get_user_input("Enter the values for A, separated by spaces, A₁ A₂ ... Aₙ: ")

    L = get_user_input("Enter the values for L, separated by spaces, L₁ L₂ ... Lₙ: ")

    k = E.*A./L

end

Elements = collect(1:number_elements)
unit_str = "kN/m"

#* Setting the Table
header = (["Elements", "Node1" , "Node2", "Stiffness"],
         ["in a structure","from" , "to", "k in $unit_str"])

data = hcat(Elements, Node1, Node2, k)

pretty_table(data;
            header = header,
            header_crayon = crayon"yellow bold",
            tf=tf_unicode_rounded,
            alignment = [:c, :c, :c, :c])

#* Mini blocks for the stiffness matrix
function miniBlock(k::Vector{Float64})
    minis = Array{Matrix{Float64}}(undef, length(k), 1)
    for i in 1:length(k)
        minis[i, 1] = [ k[i] -k[i];
                       -k[i]  k[i]]
    end
    return minis
end
minis = miniBlock(k)

#*Constructing the Big Stiffness matrix
function GlobalStiffnessMatrix(minis::Matrix{Matrix{Float64}}, Node1::Vector{Int64} , Node2:: Vector{Int64}, number_elements::Int)

    dof = number_elements+1
    K = zeros(Float64, dof,dof)

    #* building mini blocks
    for i in 1:number_elements
        n1, n2 = Node1[i], Node2[i]

        K[n1, n1] += minis[i, 1][1, 1]
        K[n1, n2] += minis[i, 1][1, 2]
        K[n2, n1] += minis[i, 1][2, 1]
        K[n2, n2] += minis[i, 1][2, 2]
    end
    return K
    
end
K = GlobalStiffnessMatrix(minis, Node1, Node2, number_elements)
println("Global Stiffness Matrix: ", K)

#^ Forces
Forces = get_user_input("Enter the values for the force as 'Index1 of F F Index2 of F F',i.e: 3 F₃ 4 F₄ , otherwise it is considered 0: ")

#^ Boundary Conditions
BC= get_user_input("Enter the indices of the nodes with Homogeneous Boundary Conditions for one dimension, separated by spaces: i.e, 1 2-> corresponding to d₁ d₂ : ")
BC = Int.(BC)

#^ Known displacements
δ = get_user_input("Enter the values for the known displacements as 'Index1 δ₁ Index2 δ₂',i.e: 1 δ₁ 2 δ₂: ")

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

#* Solving for Displacements
function Solving4Displacement(K::Matrix{Float64}, BC::Vector{Int64}, δ::Vector{Float64}, Forces::Vector{Float64})

    # Parse Forces
    index_F = []
    F = []
    for i in 1:2:length(Forces)
        push!(index_F, Int(Forces[i]))
        push!(F, Forces[i+1])
    end

    # Parse known displacements
    index_knowns = []
    knowns = []
    for i in 1:2:length(δ)
        push!(index_knowns, Int(δ[i]))
        push!(knowns, δ[i+1])
    end

    # Construct the full force vector
    Force = zeros(Float64, size(K,1))
    for i in 1:length(index_F)
        Force[index_F[i]] = F[i]
    end

    Kᵣ = BufferSquareMatrix(float(K), BC)
    Fᵣ = BufferColumnVector(Force, BC)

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

#* Solving for Reactions
function Solving4Reactions(d::Vector{Float64}, K::Matrix{Float64})
    F = K*d
    return F

end

F = Solving4Reactions(d, K)

println("Displacements: ", d)
println("Forces: ", F)

#*Internal Forces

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

