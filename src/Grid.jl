using LinearAlgebra
using LinearSolve
using CairoMakie
using Colors
using PrettyTables

#* Getting number of elements in the structure Int
function PromptElement()
    println("Enter the number of elements in your structure: ")
    input = readline()
    number_elements= parse(Int, input)
    return number_elements
end

#* Getting coordinates of nodes Float for each element
function PromptCoordinates(number_elements::Int)
    all_coords = zeros(Float64, number_elements, 4)
    for i in 1:number_elements
        println("Enter the Coordinates of the nodes for Element $i (format: x₁ x₂ z₁ z₂): ")
        input = readline()  # Read user input
        coords = parse.(Float64, split(input))  # Parse the input into an array of Float64
        all_coords[i, :] = coords 
    end
    return all_coords
end

#* Dictionary: Node => Indices
function NodeIndex(x::Matrix{Float64}, y::Matrix{Float64})
    DictNodeIndex = Dict{Tuple{Float64, Float64}, Int}()
    index = 1
    for i in eachindex(x)
        coord = (x[i], y[i])
        if !haskey(DictNodeIndex, coord)
            DictNodeIndex[coord] = index
            index += 1
        end
    end
    return DictNodeIndex
end

#* Dictionary: Node => Indices
function NodeIndex(x::Matrix{Float64}, y::Matrix{Float64})
    DictNodeIndex = Dict{Tuple{Float64, Float64}, Int}()
    index = 1
    for i in eachindex(x)
        coord = (x[i], y[i])
        if !haskey(DictNodeIndex, coord)
            DictNodeIndex[coord] = index
            index += 1
        end
    end
    return DictNodeIndex
end

#* Getting user input for constants Float64
function get_user_input(prompt::String)
    println(prompt)
    input = readline()
    return parse.(Float64, split(input))
end

number_elements = PromptElement()
println("Number of elements: ", number_elements)

Matrix_Coord = PromptCoordinates(number_elements)
println("Matrix of Coordinates: ", Matrix_Coord)

x = reshape(Matrix_Coord[:,1:2],number_elements*2,1)
z = reshape(Matrix_Coord[:,3:4],number_elements*2,1)

#& Nodes 
function FancyNodes(x::Matrix{Float64}, z::Matrix{Float64})
tuples = [(x[i], z[i]) for i in eachindex(x)]
Node1 = tuples[1: size(tuples,1) ÷ 2]  
Node2 = tuples[size(tuples,1) ÷ 2 + 1: end]
return Node1, Node2
end
Node1, Node2 = FancyNodes(x, z)

#&Length
function EuclideanLength(nodes1::Vector{Tuple{Float64, Float64}}, nodes2::Vector{Tuple{Float64, Float64}}, precision::Int=3)
Length = zeros(Float64, length(nodes1))
for i in eachindex(nodes1)
    x1,z1 = nodes1[i]
    x2,z2 = nodes2[i]

    Length[i] = round(norm([x2 - x1, z2 - z1],2), digits=precision)
end
return Length
end

DictNodeIndex = NodeIndex(x, z)
println("Node indices: ", DictNodeIndex)

#& l, m from Coord
function coord2lm(nodes1::Vector{Tuple{Float64, Float64}}, nodes2::Vector{Tuple{Float64, Float64}}, Length::Vector{Float64}, precision::Int= 3)

    c = zeros(Float64, length(nodes1))

    s = zeros(Float64, length(nodes1))

    for i in eachindex(nodes1)
        x1,z1 = nodes1[i]
        x2,z2 = nodes2[i]

        c[i] = round((x2 - x1)/Length[i], digits=precision)
        s[i] = round((z2 - z1)/Length[i], digits=precision)
    end

    return c, s
end

Length = EuclideanLength(Node1, Node2)
println("Length: ", Length)

c, s = coord2lm(Node1, Node2,Length)
println("C: ", c)
println("S: ", s)

#*Ploting to see the nodes and elements
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "x", ylabel = "z",   title = "Static Frame Structure: Nodes and Elements")

#* Sorting the nodes based on their indices
# Extract the keys and values
keys_array = collect(keys(DictNodeIndex))
values_array = collect(values(DictNodeIndex))

# Sort the keys based on their corresponding values
sorted_keys = sort(keys_array, by = x -> DictNodeIndex[x])
sorted_values = sort(values_array)

# Separate the sorted keys into x and y arrays
xs = [key[1] for key in sorted_keys]
zs = [key[2] for key in sorted_keys]

# Plot the nodes
scatter!(ax, xs, zs, color = colorant"#A6E619", markersize = 20, label = "Nodes")

# Plot the elements as lines connecting the nodes
for i in 1:length(Node1)
    n1 = DictNodeIndex[Node1[i]]
    n2 = DictNodeIndex[Node2[i]]
    scatterlines!(ax, [xs[n1], xs[n2]], [zs[n1], zs[n2]], color = colorant"#5919E6", linewidth = 2)

    # lines!(ax, [n1[1], n2[1]], [n1[2], n2[2]], color = colorant"#5919E6", linewidth = 2)
end

for (i, key) in enumerate(sorted_keys)
    node_position = Point2f(key[1], key[2])
    text!(ax, "Node $(sorted_values[i])",
        position=node_position-Point2f(0,0.1),
        align = (:center, :top),
        fontsize = 12, color = colorant"#A6E619")
end
display(fig)

E = get_user_input("Enter the value E for each element: ")
G = get_user_input("Enter the value G for each element: ")
I = get_user_input("Enter the value I for each element: ")
J = get_user_input("Enter the value J for each element: ")

function StiffnessMatrix(nodes:: Vector{Int64}, G::Vector{Float64}, E::Vector{Float64}, number_elements::Int, Length::Vector{Float64}, J::Vector{Float64},I::Vector{Float64}, c:: Vector{Float64} , s:: Vector{Float64})

    #* dof = d_1x, d_1y, θ_1, d_2x, d_2y, θ_2, ...
    dof = 3*length(nodes)

    K = zeros(Float64, dof, dof)
    Ke_minis = []
    Transformation = []
    TransformedK = []

    KG = zeros(Float64, dof, dof)

    for i in 1:number_elements
        #computing chuncks:
        ci = c[i]
        si = s[i]
        L_i = Length[i]
       
        I_i= I[i]
        E_i= E[i]
        G_i= G[i]
        J_i= J[i]
        
        #*chunks 
        yellow = (E_i*I_i)/L_i^3 
        pink = (E_i*I_i)/L_i^2
        blue = (G_i*J_i)/L_i
        gray = (E_i*I_i)/L_i

        Ke = [
            12*yellow 0 6*pink -12*yellow 0 6*pink;
            0 blue 0 0 -blue 0;
            6*pink 0 4*gray -6*pink 0 2*gray;
            -12*yellow 0 -6*pink 12*yellow 0 -6*pink;
            0 -blue 0 0 blue 0;
            6*pink 0 2*gray -6*pink 0 4*gray
        ]
    
        push!(Ke_minis, Ke)
    
        n1, n2 = get(DictNodeIndex, Node1[i], (0.0, 0.0)), get(DictNodeIndex, Node2[i], (0.0, 0.0))
        
        #* Assemble the global stiffness matrix
        K[3*n1-2:3*n1, 3*n1-2:3*n1] += Ke[1:3, 1:3]
        K[3*n1-2:3*n1, 3*n2-2:3*n2] += Ke[1:3, 4:6]
        K[3*n2-2:3*n2, 3*n1-2:3*n1] += Ke[4:6, 1:3]
        K[3*n2-2:3*n2, 3*n2-2:3*n2] += Ke[4:6, 4:6]

        t=
         [
            1 0 0 0 0 0;
            0 ci si 0 0 0;
            0 -si ci 0 0 0;
            0 0 0 1 0 0;
            0 0 0 0 ci si;
            0 0 0 0 -si ci
        ]
        push!(Transformation, t)

        trans = Transformation[i]'*Ke_minis[i]*Transformation[i] 
        push!(TransformedK, trans)

        KG[3*n1-2:3*n1, 3*n1-2:3*n1] += TransformedK[i][1:3, 1:3]
        KG[3*n1-2:3*n1, 3*n2-2:3*n2] += TransformedK[i][1:3, 4:6]
        KG[3*n2-2:3*n2, 3*n1-2:3*n1] += TransformedK[i][4:6, 1:3]
        KG[3*n2-2:3*n2, 3*n2-2:3*n2] += TransformedK[i][4:6, 4:6]

    end
    
    return K, Ke_minis, Transformation, TransformedK, KG
end

K,Ke_minis, Transformation, TransK_mini, KG= StiffnessMatrix(sorted_values, G, E, number_elements, Length, J, I, c, s)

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

d = Solving4Displacement(KG, BC, F_M)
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
function Local_F(Ke_minis::Vector{Any}, d::Vector{Float64}, number_elements::Int64, t:: Vector{Any} )

    resultsInternal=[]
    for i in 1:number_elements
        n1, n2 = get(DictNodeIndex, Node1[i], (0.0, 0.0)), get(DictNodeIndex, Node2[i], (0.0, 0.0))
        
        meow1 = 3*n1-2
        meow2 = 3*n1
        meow3 = 3*n2-2
        meow4 = 3*n2

        d1 = d[meow1:meow2]
        d2 = d[meow3:meow4]

        # Call the function to get the reduced matrix
        K_reduced = Ke_minis[i]
        BigT_reduced = t[i]

        # Solve for the internal forces
        F_internal = K_reduced * BigT_reduced* [d1 ;d2]
        push!(resultsInternal, F_internal)

    end
    return resultsInternal
end

Internal = Local_F(Ke_minis, d, number_elements,Transformation)

#for each element i want to print the internal forces:
for i in 1:number_elements
    println("Internal Forces for Element $i: ", Internal[i])
    
end

println("Internal Forces: ", Internal)

