
# # Initialize and fill matrix of zeros
# @btime begin
#     n = 1000
#     matrix = zeros(Float64, n, n)
#     for i in 1:n
#         for j in 1:n
#             matrix[i, j] = i + j
#         end
#     end
# end

# # Append to a matrix
# @btime begin
#     matrix = Float64[]
#     for i in 1:1000
#         push!(matrix, i)
#     end
#     reshape(matrix, 1000, 1)
# end

# row1 = "1  4"
# row2 = "2  3"

# # Convert each row to a vector of numbers
# row1_values = parse.(Float64, split(row1))
# row2_values = parse.(Float64, split(row2))

# # Combine rows into a matrix
# matrix = hcat(row1_values, row2_values)

# # Print the resulting matrix
# println(matrix)

B = [1 2;
     3 4; 
     5 6; 
     7 8]
# A = [0 2; 1 3; 4 5; 6 7; 8 9]

# # Broadcast without operation
# C = A .+ B 
# println(C)

# println(B)

# using CairoMakie

# fig = Figure()

# #plotting matrix B where col1 is the x and col2 is the y
# scatter(B[:, 1], B[:, 2], label="Nodes", xlabel="x", ylabel="y", title="Structure")

B = reshape(B, (2,4))

# # Example data
# x = (4, 2)
# y = (3, 4)

# # Create a Figure and Axis
# fig = Figure()
# ax = Axis(fig[1, 1], xlabel = "x", ylabel = "y",
#           title = "Scatter Plot of Two Arrays", xticks = 0:1:5, yticks = 0:1:6)

# # Plot the points using scatter
# scatter!(ax, (x, y), color=:blue, label="Points", markersize=10)

# # Show the plot
# fig

# Example matrix
# matrix = [1 33 34; 456 566 6788; 0 87 9332]

# # Convert to a one-dimensional array
# vector = vec(matrix)

# println(vector)

# for i in eachindex(vector)
#      println(i)
# end

# x= [0.0, 2.0, 2.0, 0.0, 2.0]
# y= [0.0, 2.0, 2.0, 4.0, 6.0]

# function count_unique_nodes(x::Vector{Float64}, y::Vector{Float64})

#      # Create a set to store "unique" nodes, duplicates are removed
#      unique_nodes = Set{Tuple{Float64, Float64}}()
 
#      for i in eachindex(x)
#          push!(unique_nodes, (x[i], y[i]))
#      end
 
#      return length(unique_nodes)
# end

# function get_node_indices(x::Vector{Float64}, y::Vector{Float64})

#      node_indices = Dict{Tuple{Float64, Float64}, Int}()
     
#      index = 1
#      # Iterate over each index in the vectors
#      for i in eachindex(x)
#          coord = (x[i], y[i])
#          if !haskey(node_indices, coord)
#              node_indices[coord] = index
#              index += 1
#          end
#      end
 
#      return node_indices
# end

# # Example usage
# node_indices = get_node_indices(x, y)
# println("Node indices: $node_indices")

# x = [1 , 4, 7, 8]

# xfloat = Float64.(x)

# using PrettyTables
# using LinearAlgebra

# data = [1,290 ,3 , 4, 500,6];

# M = zeros(Float64, 6, 6)
# minis=[] 

# push!(minis, [1 2 3; 1 2 3])

# push!(minis, [1 20 0; 10 20 30])
# println(minis)


# #takes indices and reduces the matrix 
# function Reduction(K::Matrix{Float64}, BC::Array{Int64})
#      Buffer = trues(size(K,1))
#      Buffer[BC] .= false
 
#      Kᵣ = K[Buffer, Buffer]
#      return Kᵣ
     
#  end



#  # Function to reduce the stiffness matrix by removing specified rows and columns
# function BufferSquareMatrix(K::Matrix{Float64}, BC::Array{Int64}) 
#      Buffer = trues(size(K,1))
#      Buffer[BC] .= false
#      Kᵣ = K[Buffer, Buffer]
     
#      return Kᵣ
# end

# function BufferColumnVector(K::Vector{Float64}, BC::Array{Int64})
#      Buffer = trues(length(K))
#      Buffer[BC] .= false
#      Kᵣ = K[Buffer]
     
#      return Kᵣ

 
#  # Example usage
#  K_square = [1.0 2.0 3.0 4.0; 5.0 6.0 7.0 8.0; 9.0 10.0 11.0 12.0; 13.0 14.0 15.0 16.0]
#  K_column = [1.0; 2.0; 3.0; 4.0]
#  BC = [1, 3]  # Indices to remove
 
#  reduced_K_square = ReductionStiffnessMatrix(K_square, BC)
#  println("Reduced Square Matrix: ", reduced_K_square)
 
#  reduced_K_column = ReductionColumnVector(K_column, BC)
#  println("Reduced Column Matrix: ", reduced_K_column)



# k = rand(6,6)
# f = rand(6)


# #remove columns from k of the indices known
# k_new = kr[:, setdiff(index_knowns)] 

# column = zeros(Float64, size(fr))
# for i in index_knowns
#      f_new = fr - kr[:,i] * i
#      println(f_new)
# end

# prob = LinearProblem(k_new, f_new)
# linsolve = init(prob)
# sol1 = solve(linsolve)

# d = zeros(Float64, size(K,1))
# d[setdiff(1:size(K,1),index_knowns,BC)] = sol1
# d[index_knowns] = knowns

