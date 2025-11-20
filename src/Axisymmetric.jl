using LinearAlgebra
using LinearSolve

#* Getting number of elements in the structure Int
function PromptElement(prompt::String)
    println(prompt)
    input = readline()
    number= parse(Int, input)
    return number
end

#* Getting coordinates of nodes Float for each element
function PromptCoordinates(number_of_triangles::Int)
    all_coords = zeros(Float64, number_of_triangles, 6)
    for i in 1:number_of_triangles
        println("Enter the following (format: ri zi rj zj rm zm) for element $i: ")
        input = readline()  # Read user input
        coords = parse.(Float64, split(input)) 
        all_coords[i, :] = coords 
        end
    return all_coords
end
#* Getting coordinates of nodes Float for each element
function PromptDisplacementFunction(number_of_triangles::Int)
    dis = zeros(Float64, number_of_triangles, 6)
    for i in 1:number_of_triangles
        println("Enter the Known displacement functions of the nodes: (format: u1 w1 u2 w2 u3 w3 ) for element $i: ")
        input = readline() 
        coords = parse.(Float64, split(input)) 
        dis[i, :] = coords 
        end
    return dis
end
#* Getting user input for constants Float64
function get_user_input(prompt::String)
    println(prompt)
    input = readline()
    return parse.(Float64, split(input))
end

number_of_triangles = PromptElement("Enter the number of triangles: ")
println("Number of triangles: ", number_of_triangles)

Nodes_Coordinates= PromptCoordinates(number_of_triangles)

println("Matrix of Coordinates: ", Nodes_Coordinates)

r_i = reshape(Nodes_Coordinates[:,1],number_of_triangles ,1)
z_i = reshape(Nodes_Coordinates[:,2],number_of_triangles ,1)
r_j = reshape(Nodes_Coordinates[:,3],number_of_triangles ,1)
z_j = reshape(Nodes_Coordinates[:,4],number_of_triangles ,1)
r_m = reshape(Nodes_Coordinates[:,5],number_of_triangles ,1)
z_m = reshape(Nodes_Coordinates[:,6],number_of_triangles ,1)

Alphas= zeros(Float64, number_of_triangles, 3)
Betas= zeros(Float64, number_of_triangles, 3)
Gammas= zeros(Float64, number_of_triangles, 3)

TwoA = zeros(Float64, number_of_triangles)

for i in 1:number_of_triangles
    αi = r_j[i]*z_m[i]- z_j[i]*r_m[i]
    βi  = z_j[i] - z_m[i]
    γi = r_m[i] - r_j[i]

    αj = z_i[i]*r_m[i]- r_i[i]*z_m[i]
    βj  = z_m[i] - z_i[i]
    γj = r_i[i] - r_m[i]

    αm = z_j[i]*r_i[i]- r_j[i]*z_i[i]
    βm  = z_i[i] - z_j[i]
    γm = r_j[i] - r_i[i]

    Alphas[i, :] = [αi, αj, αm] 
    Betas[i, :] = [βi, βj, βm]
    Gammas[i, :] = [γi, γj, γm]
    
    twoA = r_i[i]*βi + r_j[i]*βj + r_m[i]*βm
    TwoA[i] = twoA

end

println("Alphas: ", Alphas)
println("Betas: ", Betas)
println("Gammas: ", Gammas)
println("TwoA: ", TwoA)

#*Centroids 
function calculate_centroid(x_coords::Vector{Float64}, y_coords::Vector{Float64})
    C_x = sum(x_coords) / 3
    C_y = sum(y_coords) / 3
    return (C_x, C_y)
end

r_bar, z_bar= zeros(Float64, number_of_triangles), zeros(Float64, number_of_triangles)

for i in 1:number_of_triangles
    x_coords = [r_i[i], r_j[i], r_m[i]]
    y_coords = [z_i[i], z_j[i], z_m[i]]
    centroid = calculate_centroid(x_coords, y_coords)
    r_bar[i], z_bar[i] = centroid[1], centroid[2]
end

#*Getting B at centroids
BB = []
for i in 1:number_of_triangles
    B = zeros(Float64, number_of_triangles, 6)
    red  = vcat([Betas[i,1] 0], [0 Gammas[i,1]], [Alphas[i,1]/r_bar[i]+Betas[i,1]+(Gammas[i,1]*z_bar[i])/r_bar[i] 0], [Gammas[i,1] Betas[i,1]]) 

    blue = vcat([Betas[i,2] 0], [0 Gammas[i,2]], [Alphas[i,2]/r_bar[i]+Betas[i,2]+(Gammas[i,2]*z_bar[i])/r_bar[i] 0], [Gammas[i,2] Betas[i,2]])

    green= vcat([Betas[i,3] 0], [0 Gammas[i,3]], [Alphas[i,3]/r_bar[i]+Betas[i,3]+(Gammas[i,3]*z_bar[i])/r_bar[i] 0], [Gammas[i,3] Betas[i,3]])

    push!(BB,(1/TwoA[i])*hcat(red, blue, green))

end

#*Poisson's ratio
ν = get_user_input("Enter the Poisson's ratio: ")
ν=ν[1]

#*Young's Modulus
E = get_user_input("Enter the Young's Modulus: ")
E=E[1]

#* Ask if the problem is stress or strain problem 
yes_no = PromptElement("Is the problem a stress problem? (yes = [1] or no [2]): ")

#*Get D depending on the problem
if yes_no == 1
    D = (E/(1-ν^2)).*[1 ν ν 0; ν 1 ν 0; ν ν 1 0; 0 0 0 (1-ν)/2]

elseif yes_no == 2
    D = (E/((1+ν)*(1-2*ν))).*[1-ν ν ν 0;ν 1-ν ν 0; ν ν 1-ν 0; 0 0 0 (1-2*ν)/2]
   
end

# #* K for each element
# K_elements =[]
# for i in 1:number_of_triangles
#     k = TwoA[i] *π* r_bar[i] * BB[i]'*D*BB[i]
#     push!(K_elements, k)
#     println("k for element $i: ", k)
# end

# #*Take the number of nodes for each element: 
# Connectivity_Nodes= zeros(Int, number_of_triangles, 3)
# for i in 1:number_of_triangles
#     println("Enter the following (format: node1 node2 node3) for element $i: ")
#     input = readline()  # Read user input
#     nodes = parse.(Int, split(input)) 
#     Connectivity_Nodes[i, :] = nodes 
# end

# #*Global stiffness matrix
# nodes= maximum(Connectivity_Nodes)
# K_global = zeros(Float64, 2*nodes, 2*nodes)

# for i in 1:number_of_triangles
#     #will tak ehte values 1 2 5 of the frst row in the connectivity table and then there is a buffer that will see the rest values and insert them in these rows at this specific value
#     nodes_for_element = Connectivity_Nodes[i, :]

#     for j in 1:3 #will loop over the vector of nodes for each element
#         for k in 1:3  #will loop over the vector of nodes for each Element
#             K_global[2*nodes_for_element[j]-1, 2*nodes_for_element[k]-1] += K_elements[i][2*j-1, 2*k-1]
#             K_global[2*nodes_for_element[j]-1, 2*nodes_for_element[k]] += K_elements[i][2*j-1, 2*k]
#             K_global[2*nodes_for_element[j], 2*nodes_for_element[k]-1] += K_elements[i][2*j, 2*k-1]
#             K_global[2*nodes_for_element[j], 2*nodes_for_element[k]] += K_elements[i][2*j, 2*k]
#         end
#     end
# end

# println("Global Stiffness Matrix: ", K_global)

# #*Taking the surface force for all elements
# surface_force = get_user_input("Enter the surface forces for all the nodes f1r f1z ...fnr fnz: ")

# #^ Boundary Conditions
# BC= get_user_input("Enter the indices of the nodes with Homogeneous Boundary Conditions for the deflections and rotations: ")
# BC = Int.(BC)

# #* Reduction functions
# function BufferSquareMatrix(K::Matrix{Float64}, BC::Vector{Int64}) 
#     Buffer = trues(size(K,1))
#     Buffer[BC] .= false
#     Kᵣ = K[Buffer, Buffer]
#     return Kᵣ
# end

# function BufferColumnVector(force::Vector{Float64}, BC::Vector{Int64},K::Matrix{Float64})
#     Buffer = trues(size(K,1))
#     Buffer[BC] .= false
#     Fᵣ = force[Buffer]
#     return Fᵣ
# end

# function is_zero_column(matrix, col_index)
#     return all(matrix[:, col_index] .== 0.0)
# end

# #* Solving for the displacements 
# function Solving4Displacement(K::Matrix{Float64}, BC::Vector{Int64}, force::Vector{Float64})
#     #attach to the main d 
#     d = zeros(Float64, size(K,1))
#     Kᵣ = BufferSquareMatrix(float(K), BC)
#     Fᵣ = BufferColumnVector(force, BC, K)

#     # Solve for the displacements using linear solve

#     prob = LinearProblem(Kᵣ, Fᵣ)
#     linsolve = init(prob)
#     dᵣ = solve(linsolve)

#     d[setdiff(1:size(K,1), BC)] = dᵣ
    
#     return d
# end

# nodal_displacements = Solving4Displacement(K_global, BC, surface_force)

# println("Nodal displacements: ", nodal_displacements)

# #*Getting strains and stresses for each element
# strains = []
# stresses = []

# for i in 1:number_of_triangles
#     nodes = Connectivity_Nodes[i, :] # 1 2 5

#     B = BB[i] 

#     d_element = nodal_displacements[[2*nodes[1]-1, 2*nodes[1], 2*nodes[2]-1, 2*nodes[2], 2*nodes[3]-1, 2*nodes[3]]]

#     strain = B*d_element

#     stress = D*B*d_element

#     push!(strains, strain)
#     push!(stresses, stress)
# end

# println("Strains: ", strains)
# println("Stresses: ", stresses)

#! Stresses and strains from the displacement function
Displacement = PromptDisplacementFunction(number_of_triangles)
println("Known displacement fucntions: ", Displacement)

u1 = reshape(Displacement[:,1],number_of_triangles ,1)
w1 = reshape(Displacement[:,2],number_of_triangles ,1)
u2 = reshape(Displacement[:,3],number_of_triangles ,1)
w2 = reshape(Displacement[:,4],number_of_triangles ,1)
u3 = reshape(Displacement[:,5],number_of_triangles ,1)
w3 = reshape(Displacement[:,6],number_of_triangles ,1)

stress_displacement = []
strain_displacement = []

for i in 1:number_of_triangles
    B = BB[i]

    d_element = vcat(u1[i], w1[i], u2[i], w2[i], u3[i], w3[i])

    strain = B*d_element
    
    stress = D*B*d_element

    push!(strain_displacement, strain)
    push!(stress_displacement, stress)
end

println("Strains from displacement functions: ", strain_displacement)
println("Stresses from displacement functions: ", stress_displacement)

