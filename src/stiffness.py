# #%%
# import numpy as np 

# NumberElements= int(input("Enter the number of elements: "))

# Connectivity = np.zeros((NumberElements,2))

# for i in range(NumberElements):
#     coordinates = input("Enter the coordinates of the nodes for Element %i as x1 y1 x2 y2: ")
#     Connectivity[i] = coordinates.split()

# print(Connectivity)

# # %%

# from sympy import symbols, Matrix

# # Define symbols
# λ, ω, L = symbols('λ ω L')

# # Define the matrix
# matrix = Matrix([
#     [648*λ - ω**2/3, 0, -324*λ, 54*L*λ],
#     [0, 24*L**2*λ, -54*λ, 6*L**2*λ],
#     [-324*λ, -54*λ, 648*λ - ω**2/3, 54*L*λ],
#     [54*L*λ, 6*L**2*λ, 0, 24*L**2*λ]
# ])

# # Calculate the determinant
# det = matrix.det()
# print(det)

#  %%

import matplotlib.pyplot as plt  
import numpy as np

# Define beam properties and nodal forces/moments
length1 = 4  # Length of first beam element (m)
length2 = 4  # Length of second beam element (m)
L_total = length1 + length2

# Nodal forces and moments (in N and N-m)
forces = [10000, -10000, 0, 0]  # Vertical forces at nodes
moments = [12500, 17500, 2500, -2500]  # Moments at nodes

# Shear force diagram
shear = [forces[0], forces[0] + forces[1], forces[0] + forces[1] + forces[2]]

# Bending moment diagram
bending_moment = [
    moments[0], 
    moments[0] - forces[0] * length1, 
    moments[1] - forces[1] * length2, 
    moments[3]
]

# X-coordinates for each section
x_shear = [0, length1, L_total]
x_bending = [0, length1, L_total]

# Plotting the diagrams
fig, axes = plt.subplots(2, 1, figsize=(8, 8), sharex=True)

# Plot shear force diagram
axes[0].step(x_shear, [shear[0], shear[1], shear[2]], where='post', label="Shear Force", color="blue")
axes[0].axhline(0, color="black", linewidth=0.8, linestyle="--")
axes[0].set_title("Shear Force Diagram")
axes[0].set_ylabel("Shear Force (N)")
axes[0].grid()
axes[0].legend()

# Plot bending moment diagram
axes[1].plot([0, length1, L_total], bending_moment, marker="o", label="Bending Moment", color="green")
axes[1].axhline(0, color="black", linewidth=0.8, linestyle="--")
axes[1].set_title("Bending Moment Diagram")
axes[1].set_xlabel("Length (m)")
axes[1].set_ylabel("Bending Moment (N-m)")
axes[1].grid()
axes[1].legend()

plt.tight_layout()
plt.show()

# %%

