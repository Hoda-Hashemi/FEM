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

function StiffnessMatrix(N1:: Matrix{Int64},N2:: Matrix{Int64},I::Vector{Float64}, E::Vector{Float64}, number_elements::Int, Length::Vector{Float64}, Angle::Vector{Float64}, A::Vector{Float64})
    
    combinednodes = vcat(Node1,Node2)
    uniquenodes=[]
    for i in 1:length(combinednodes)
        if combinednodes[i] ∉ uniquenodes
            push!(uniquenodes,combinednodes[i])
        end
    end

    #* dof = d_1x, d_1y, θ_1, d_2x, d_2y, θ_2, ...
    dof = 3*length(uniquenodes)
    K = zeros(Float64, dof, dof)

    Ke_minis_trans = []
    Transformation = []
    Ke_minis_untrans = []
    Ke_untrans_big = zeros(Float64, dof,dof)
    
    for i in 1:number_elements
        #computing chuncks:
        c = cosd.(Angle[i])
        s = sind.(Angle[i])
        L_i = Length[i]
        A_i = A[i]
        I_i= I[i]
        E_i= E[i]

        g = (12 * s^2* I_i) / (L_i^2)
        b = (6 * I_i) / L_i

        Ke = (E_i/L_i) .* [
            A_i*c^2+g*s^2 (A_i-g)*c*s -b*s -(A_i*c^2+g*s^2) -(A_i-g)*c*s -b*s;
            (A_i-g)*c*s A_i*s^2+g*c^2 b*c -(A_i-g)*c*s -(A_i*s^2+g*c^2) b*c;
            -b*s b*c 4*I_i  b*s -b*c 2*I_i;
            -(A_i*c^2+g*s^2) -(A_i-g)*c*s b*s A_i*c^2+g*s^2 (A_i-g)*c*s b*s;
            -(A_i-g)*c*s -(A_i*s^2+g*c^2) -b*c (A_i-g)*c*s A_i*s^2+g*c^2 -b*c;
            -b*s b*c 2*I_i b*s -b*c 4*I_i
        ]  
    
        push!(Ke_minis_trans, Ke)
    
        n1,n2 = N1[i], N2[i]
        
        #* Assemble the global stiffness matrix
        K[3*n1-2:3*n1, 3*n1-2:3*n1] += Ke[1:3, 1:3]
        K[3*n1-2:3*n1, 3*n2-2:3*n2] += Ke[1:3, 4:6]
        K[3*n2-2:3*n2, 3*n1-2:3*n1] += Ke[4:6, 1:3]
        K[3*n2-2:3*n2, 3*n2-2:3*n2] += Ke[4:6, 4:6]

        t=
         [
            c s 0 0 0 0;
            -s c 0 0 0 0;
            0 0 1 0 0 0;
            0 0 0 c s 0;
            0 0 0 -s c 0;
            0 0 0 0 0 1
        ]
        push!(Transformation, t)

        BigT[3*n1-2:3*n1, 3*n1-2:3*n1] += t[1:3, 1:3]
        BigT[3*n1-2:3*n1, 3*n2-2:3*n2] += t[1:3, 4:6]
        BigT[3*n2-2:3*n2, 3*n1-2:3*n1] += t[4:6, 1:3]
        BigT[3*n2-2:3*n2, 3*n2-2:3*n2] += t[4:6, 4:6]

        gr= (A_i*E_i)/L_i   
        bl =(E_i*I_i)/L_i^3
        Ke_untrans =[ 
            gr 0 0 -gr 0 0;
            0 12*bl 6*L_i*bl 0 -12*bl 6*L_i*bl;
            0 6*L_i*bl 4*L_i^2*bl 0 -6*L_i*bl 2*L_i^2*bl;
            -gr 0 0 gr 0 0;
            0 -12*bl -6*L_i*bl 0 12*bl -6*L_i*bl;
            0 6*L_i*bl 2*L_i^2*bl 0 -6*L_i*bl 4*L_i^2*bl
        ]
        push!( Ke_minis_untrans, Ke_untrans)

        Ke_untrans_big[3*n1-2:3*n1, 3*n1-2:3*n1] += Ke_untrans[1:3, 1:3]
        Ke_untrans_big[3*n1-2:3*n1, 3*n2-2:3*n2] += Ke_untrans[1:3, 4:6]
        Ke_untrans_big[3*n2-2:3*n2, 3*n1-2:3*n1] += Ke_untrans[4:6, 1:3]
        Ke_untrans_big[3*n2-2:3*n2, 3*n2-2:3*n2] += Ke_untrans[4:6, 4:6]

    end
    
    return K, Ke_minis_trans, Transformation, Ke_minis_untrans
end

K,Ke_minis_trans, Transformation, Ke_minis_untrans = StiffnessMatrix(Node1,Node2,I, E, number_elements, Length, Angle, A)

println("K: ", K)

#* Getting displacements and Forces
#^ Boundary Conditions
BC= get_user_input("Enter the indices of the nodes with Homogeneous Boundary Conditions for the deflections and rotations: ")
BC = Int.(BC)

#^ Forces
F_M = get_user_input("Enter all the values for the Forces and Moments at the nodes: ")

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
println("Deflections and Rotations: ", d)

#* Getting the Forces
function KD2F(d::Vector{Float64}, K::Matrix{Float64})
    Fₑ= K*d
    return Fₑ
end

Effective = KD2F(d, K)
println("Effective Reactions and Moments: ", Effective)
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
   
function Local_F(K_untrans::Vector{Any}, d::Vector{Float64}, number_elements::Int64, N1::Matrix{Int64}, N2::Matrix{Int64}, t:: Vector{Any} )

    resultsInternal=[]
    for i in 1:number_elements
        n1,n2 = N1[i], N2[i]

        meow1 = 3*n1-2
        meow2 = 3*n1
        meow3 = 3*n2-2
        meow4 = 3*n2

        d1 = d[meow1:meow2]
        d2 = d[meow3:meow4]

        # Call the function to get the reduced matrix
        K_reduced = K_untrans[i]
        BigT_reduced = t[i]

        # Solve for the internal forces
        F_internal = K_reduced * BigT_reduced* [d1 ;d2]
        push!(resultsInternal, F_internal)

    end
    return resultsInternal
end

Internal = Local_F(Ke_minis_untrans, d, number_elements, Node1, Node2,Transformation)

#for each element i want to print the internal forces:
for i in 1:number_elements
    println("Internal Forces for Element $i: ", Internal[i])
    
end

println("Internal Forces: ", Internal)

