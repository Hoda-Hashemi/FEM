using LinearAlgebra
using LinearSolve
#* Getting number of elements in the structure Int
function PromptElement(prompt::String)
    println(prompt)
    input = readline()
    number= parse(Int, input)
    return number
end
#* Getting user input for constants Float64
function get_user_input(prompt::String)
    println(prompt)
    input = readline()
    return parse.(Float64, split(input))
end
#* Getting coordinates of nodes Float for each element
function PromptDisplacementFunction(number_of_triangles::Int)
    dis = zeros(Float64, number_of_triangles, 12)
    for i in 1:number_of_triangles
        println("Enter the Known displacement functions of the nodes: (format: u1 v1 u2 v2 u3 v3 u4 v4 u5 v5 u6 v6) for element $i: ")
        input = readline() 
        coords = parse.(Float64, split(input)) 
        dis[i, :] = coords 
        end
    return dis
end
#* Getting coordinates of nodes Float for each element
function PromptCoordinates(number_of_triangles::Int)
    all_coords = zeros(Float64, number_of_triangles, 12)
    for i in 1:number_of_triangles
        println("Enter the Coordinates of the nodes: (format: x1 y1 x2 y2 x3 y3 x4 y4 x5 y5 x6 y6) for element $i: ")
        input = readline() 
        coords = parse.(Float64, split(input)) 
        all_coords[i, :] = coords 
        end
    return all_coords
end
number_of_triangles = PromptElement("Enter the number of triangles: ")
println("Number of triangles: ", number_of_triangles)

Nodes_Coordinates= PromptCoordinates(number_of_triangles)
println("Matrix of Coordinates: ", Nodes_Coordinates)

x1 = reshape(Nodes_Coordinates[:,1],number_of_triangles ,1)
y1 = reshape(Nodes_Coordinates[:,2],number_of_triangles ,1)
x2 = reshape(Nodes_Coordinates[:,3],number_of_triangles ,1)
y2 = reshape(Nodes_Coordinates[:,4],number_of_triangles ,1)
x3 = reshape(Nodes_Coordinates[:,5],number_of_triangles ,1)
y3 = reshape(Nodes_Coordinates[:,6],number_of_triangles ,1)
x4 = reshape(Nodes_Coordinates[:,7],number_of_triangles ,1)
y4 = reshape(Nodes_Coordinates[:,8],number_of_triangles ,1)
x5 = reshape(Nodes_Coordinates[:,9],number_of_triangles ,1)
y5 = reshape(Nodes_Coordinates[:,10],number_of_triangles ,1)
x6 = reshape(Nodes_Coordinates[:,11],number_of_triangles ,1)
y6 = reshape(Nodes_Coordinates[:,12],number_of_triangles ,1)

Displacement = PromptDisplacementFunction(number_of_triangles)
println("Known displacement fucntions: ", Displacement)

u1 = reshape(Displacement[:,1],number_of_triangles ,1)
v1 = reshape(Displacement[:,2],number_of_triangles ,1)
u2 = reshape(Displacement[:,3],number_of_triangles ,1)
v2 = reshape(Displacement[:,4],number_of_triangles ,1)
u3 = reshape(Displacement[:,5],number_of_triangles ,1)
v3 = reshape(Displacement[:,6],number_of_triangles ,1)
u4 = reshape(Displacement[:,7],number_of_triangles ,1)
v4 = reshape(Displacement[:,8],number_of_triangles ,1)
u5 = reshape(Displacement[:,9],number_of_triangles ,1)
v5 = reshape(Displacement[:,10],number_of_triangles ,1)
u6 = reshape(Displacement[:,11],number_of_triangles ,1)
v6 = reshape(Displacement[:,12],number_of_triangles ,1)

Displacement= Displacement'

#* Solving for the coefficients:
X = [ 
    1 x1 y1 x1^2 x1*y1 y1^2 0 0 0 0 0 0;
    1 x2 y2 x2^2 x2*y2 y2^2 0 0 0 0 0 0;
    1 x3 y3 x3^2 x3*y3 y3^2 0 0 0 0 0 0;
    1 x4 y4 x4^2 x4*y4 y4^2 0 0 0 0 0 0;
    1 x5 y5 x5^2 x5*y5 y5^2 0 0 0 0 0 0;
    1 x6 y6 x6^2 x6*y6 y6^2 0 0 0 0 0 0;
    0 0 0 0 0 0  1 x1 y1 x1^2 x1*y1 y1^2; 
    0 0 0 0 0 0  1 x2 y2 x2^2 x2*y2 y2^2;
    0 0 0 0 0 0  1 x3 y3 x3^2 x3*y3 y3^2;
    0 0 0 0 0 0  1 x4 y4 x4^2 x4*y4 y4^2;
    0 0 0 0 0 0  1 x5 y5 x5^2 x5*y5 y5^2;
    0 0 0 0 0 0  1 x6 y6 x6^2 x6*y6 y6^2 
    ]
    
coefficients = inv(X) * Displacement

#* Solving strains and stresses 
#!Change the coordinates of the centroid, h,b and the A for each exrcise:
h= 4
b= 6
x= sum([x1,x2,x3]) / 3
y= sum([y1,y2,y3]) / 3

twoA = h*b

β1 = -3*h + (4*h*x)/b +4*y 
β2 = -h + (4*h*x)/b 
β3 = 0
β4 = 4*y 
β5 = -4*y 
β6 = 4*h - (8*h*x)/b -4*y

γ1 = -3*b +4*x + (4*b*y)/4
γ2 = 0
γ3 = -b +( 4 *b*y)/h 
γ4 = 4*x 
γ5 = 4*b -4*x - (8*b*y)/h 
γ6 = -4*x 

B = (1/twoA)* [
                β1 0  β2 0  β3 0  β4 0  β5 0  β6 0 ;
                0  γ1 0  γ2 0  γ3 0  γ4 0  γ5 0  γ6;
                γ1 β1 γ2 β2 γ3 β3 γ4 β4 γ5 β5 γ6 β6
]

#*Poisson's ratio
ν = get_user_input("Enter the Poisson's ratio: ")
ν=ν[1]

#*Young's Modulus
E = get_user_input("Enter the Young's Modulus: ")
E=E[1]

#*Thickness
t = get_user_input("Enter the thickness: ")
t= t[1]

#* Ask if the problem is stress or strain problem 
yes_no = PromptElement("Is the problem a stress problem? (yes = [1] or no [2]): ")

#*Get D depending on the problem
if yes_no == 1
    D = (E/(1-ν^2)).*[1 ν 0; ν 1 0; 0 0  (1-ν)/2]

elseif yes_no == 2
    D = (E/((1+ν)*(1-2*ν))).*[1-ν ν 0;ν 1-ν 0; 0 0 (1-2*ν)/2]
   
end

#*Take the number of nodes for each element: 
Connectivity_Nodes= zeros(Int, number_of_triangles, 6)
for i in 1:number_of_triangles
    println("Enter the following (format: node1 node2 node3) for element $i: ")
    input = readline()  # Read user input
    nodes = parse.(Int, split(input)) 
    Connectivity_Nodes[i, :] = nodes 
end
#*Getting strains and stresses for each element
strains = []
stresses = []
principal_max = []
principal_min = []
principal_angle= []
for i in 1:number_of_triangles
    nodes = Connectivity_Nodes[i, :] 
    B = BB[i] 

    d_1, d_11 = 2*nodes[1]-1, 2*nodes[1]
    d_2, d_22 = 2*nodes[2]-1, 2*nodes[2]
    d_3, d_33 = 2*nodes[3]-1, 2*nodes[3]

    d_element= vcat(d[d_1], d[d_11], d[d_2], d[d_22], d[d_3], d[d_33])

    strain = B*d_element

    stress = D*B*d_element

    push!(strains, strain)
    push!(stresses, stress)
        
    println("Strains: ", strains)
    println("Stresses: ", stresses)

    sigma_max = (stress[1]+stress[2])/2 + sqrt(((stress[1]+stress[2])/2)^2+ stress[3]^2)
    sigma_min = (stress[1]+stress[2])/2 + sqrt(((stress[1]-stress[2])/2)^2+ stress[3]^2)
    angle = 1/2 * atan((2*stress[3])/(stress[1]-stress[2]))

    push!(principal_max, sigma_max)
    push!(principal_min, sigma_min)
    push!(principal_angle, angle)
end

println("Principal stress max: ", principal_max)
println("Principal stress min: ", principal_min)
println("Principal angle: ", principal_angle)

