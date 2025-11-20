
# #* Example to understand the logic
# #* For i=0 , need at t= 0.05
#     #& from the previous step
# F0 = 2000
# d0 = 0
# v0 = 0
# a0 = (F0 - K * d0)/M

#     #& from the prev prev step, get the displacement to use later in d1
# d_minus1 = d0 - v0 * dt + 0.5 * a0 * dt^2

#     #& at current step 
# F1 = 1500
# d1 = (dt^2 * F0  + (2*M - dt^2 * K) * d0 - M * d_minus1)/M
# a1 = (F1 - K * d1)/M

#     #& at next step, get the displacement to use later in v1
# d_2 = (dt^2 * F1 + (2*M - dt^2 * K) * d1 - M * d0)/M

#     #& at current step get the v1, using d2 
# v1 = (d_2 - d0)/(2*dt)

#* Getting user input for constants Float64
function get_user_input(prompt::String)
    println(prompt)
    input = readline()
    return parse.(Float64, split(input))
end

#& Number of steps
number_steps = get_user_input("Enter the number of steps: ")

n = Int.(number_steps)
n=n[1]

#& time step
dt = get_user_input("Enter the time step: ")
dt= dt[1]

#& Mass and Stiffness
M = get_user_input("Enter the mass: ")
M = M[1]

K = get_user_input("Enter the stiffness: ")
K = K[1]

#& Force
F = get_user_input("Enter all the discretization of the forces: ")

#& Initial conditions
d0 = get_user_input("Enter the initial displacement: ")
d0 = d0[1]

d_in = d0

v0 = get_user_input("Enter the initial velocity: ")
v0 = v0[1]

v_in = v0

#Saving values in lists: 
displacements = zeros(Float64, n+1)
velocities = zeros(Float64, n+1)
accelerations = zeros(Float64, n+1)

displacements[1] = d_in
velocities[1] = v_in

accelerations[1]= (F[1] .- K * d0) ./ M

time = zeros(Float64, n)
for i in 1:n
    t = dt*i
    time[i] = t
end

time = vcat(0, time)

for i in 1:n
    a0 = (F[i] .- K * d0) ./ M

    d_minus1 = d0 .- v0 * dt + 0.5 * a0 * dt^2

    d1 = (dt^2 * F[i]  + (2*M .- dt^2 * K) * d0 .- M * d_minus1)/M

    a1 = (F[i+1] .- K * d1)/M

    d_2 = (dt^2 * F[i+1] + (2*M .- dt^2 * K) * d1 .- M * d0)/M

    v1 =  (d_2 .- d0)/(2*dt)

    println("Step: ", i)
    println("d$i: ", d1)
    println("v$i: ", v1)
    println("a$i: ", a1)
    
    displacements[i+1] = d1
    velocities[i+1] = v1
    accelerations[i+1] = a1

    d0 = d1
    v0 = v1
end

#*Fancy table 
using PrettyTables

#* Setting the Table
header = (["Time", "Displacement", "Velocity", "Acceleration"])

data = hcat(time, displacements, velocities, accelerations)

pretty_table(data;
            header = header,
            header_crayon = crayon"yellow bold",
            tf=tf_unicode_rounded,
            alignment = [:c, :c, :c, :c])

#* Plotting the results
using Plots

scatter(time, displacements, label="Displacement", xlabel="Time", ylabel="Displacement", title="Displacement vs Time", lw=2)
scatter!(time, velocities, label="Velocity", lw=2)
scatter!(time, accelerations, label="Acceleration", lw=2)

