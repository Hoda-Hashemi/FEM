#* Getting user input for constants Float64
function get_user_input(prompt::String)
    println(prompt)
    input = readline()
    return parse.(Float64, split(input))
end

#* E 
E = get_user_input("Enter the Young's Modulus: ")
E = E[1]

#* A 
A = get_user_input("Enter the cross-sectional area: ")
A = A[1]

#* L
L = get_user_input("Enter the length of the bar: ")
L = L[1]

#* ρ
ρ = get_user_input("Enter the density of the bar: ")
ρ = ρ[1]

#* Number of elements
n = get_user_input("Enter the number of elements: ")
n = Int(n[1])

#* Number of nodes
number_nodes = n + 1

#* BC 
BC = get_user_input("Enter the nodes where the boundary conditions are applied: ")
BC = Int.(BC)

#& Buffers:
    function BufferSquareMatrix(K::Matrix{Float64}, BC::Vector{Int64}) 
        Buffer = trues(size(K,1))
        Buffer[BC] .= false
        Kᵣ = K[Buffer, Buffer]
        return Kᵣ
    end
    function BufferColumnVector(force::Vector{Float64}, BC::Vector{Int64},K::Matrix{Float64})
        Buffer = trues(size(K,1))
        Buffer[BC] .= false
        Fᵣ = force[Buffer]
        return Fᵣ
    end
    function is_zero_column(matrix, col_index)
        return all(matrix[:, col_index] .== 0.0)
    end

#* Stiffness matrices
    #& Local stiffness matrix
    k = []
    for i in 1:n
        k_el = (E * A / L) .* [1 -1; -1 1]
        push!(k, k_el)

    end

    #& Global stiffness matrix
    K = zeros(Float64, number_nodes, number_nodes)
    for i in 1:n
        K[i:i+1, i:i+1] += k[i]
    end

#* M
    #& Local mass matrix
    m = []
    for i in 1:n
        m_el = (ρ * A * L / 2) .* [1 0; 0 1]
        push!(m, m_el)
    end

    #& Global mass matrix
    M = zeros(Float64, number_nodes, number_nodes)
    for i in 1:n
        M[i:i+1, i:i+1] += m[i]
    end

#*discretization
steps = get_user_input("Enter the number of steps: ")
n = Int(steps[1])
time = zeros(Float64, n)
for i in 1:n
    t = dt*i
    time[i] = t
end
time = vcat(0, time)

#* F 
F = zeros(Float64, n+1, number_nodes)
for i in 1:number_nodes
    f = get_user_input("Enter the forces for node $(i): " )
    F[:, i] = f
end

#* time step 
dt = 2* (L/ sqrt(E/ρ))

#* Reducing the matrices 
K_reduced = BufferSquareMatrix(K, BC)
M_reduced = BufferSquareMatrix(M, BC)
#remove the column of the node with BC
remained = setdiff(1:number_nodes, BC)
F_reduced = F[ :,remained ]

#* Solving for the accelerations and displacements using Explicit solver
    len = length(BC)
    nodes_reduced = number_nodes - len
    #& Initial conditions
    d0 = zeros(Float64, nodes_reduced)
    d_in = d0
    v0 = zeros(Float64, nodes_reduced)
    v_in = v0

    #Saving values in lists: 
    displacements = zeros(Float64, n+1, nodes_reduced)
    velocities = zeros(Float64, n+1,nodes_reduced)
    accelerations = zeros(Float64, n+1, nodes_reduced)

    a_in =inv(M_reduced) * (F_reduced[1,:] - K_reduced * d0)
    accelerations[1, :] = a_in

    displacements[1, :] = d_in
    velocities[1, :] = v_in
    
    for i in 1:n
        a0 = inv(M_reduced) * (F_reduced[i,:] - K_reduced * d0)
        
        d_minus1 = d0 - v0 * dt + 0.5 * a0 * dt^2

        d1 = inv(M_reduced)*(dt^2 * F_reduced[i,:] + (2*M_reduced - dt^2 * K_reduced) * d0 - M_reduced * d_minus1)

        a1 = inv(M_reduced)*(F_reduced[i+1, :] - K_reduced * d1)

        d_2 = inv(M_reduced)*(dt^2 * F_reduced[i+1, :] + (2*M_reduced - dt^2 * K_reduced) * d1 - M_reduced * d0)

        v1 =  (d_2 - d0)/(2*dt)

        println("Step: ", i)
        println("d$i: ", d1)
        println("v$i: ", v1)
        println("a$i: ", a1)

        displacements[i+1, :] = d1
        velocities[i+1, :] = v1
    
        accelerations[i+1, :] = a1

        d0 = d1
        v0 = v1
    end

u2 = displacements[1, :]
v2 = velocities[1, :]
a2 = accelerations[1, :]

u3 = displacements[2, :]
v3 = velocities[2, :]
a3 = accelerations[2, :]

#*Fancy table
using PrettyTables
#* Setting the Table
header = (["Time", "u2", "v2", "a2", "u3", "v3", "a3"])

data = hcat(time, u2, v2, a2, u3, v3, a3)

pretty_table(data;
            header = header,
            header_crayon = crayon"yellow bold",
            tf=tf_unicode_rounded,
            alignment = [:c, :c, :c, :c, :c, :c, :c])

