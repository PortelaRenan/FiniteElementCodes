import numpy as np

# Boudary conditions and material properties
T0 = 40         # Temperature at the wall (C)
Tinf = -10      # Free stream temperature (C)
h = 55          # W/(m².C)
kxx = 35        # W/(m.C)

# Rod features
l = 1          # length (m)
r = 25e-3      # radius (m) 
a = np.pi*r**2 # area (m²)

# Nodal connectivitity
nel = 4          # number of elements
nnodes = nel + 1 # number of nodes
le = 1/nel

# stiffness matrix
Kglobal = np.zeros((nnodes, nnodes))

for element in range(nel):
    # local stiffness 
    kele = a*kxx/le*np.array([[1, -1], [-1, 1]])

    DOF = [element , element + 1]
    Kglobal[np.ix_(DOF, DOF)] += kele


# convection term at the end of the rod
Kglobal[np.ix_(DOF, DOF)] += h*a*np.array([[0, 0], [0, 1]])

# force vector
Fglobal = np.zeros(nnodes)
Fglobal[DOF] = h*Tinf*a*np.array([0, 1])
Fglobal[1] = 0.275*40

# boundary conditions
bc = [0]
mask = np.arange(nnodes)
mask = [False if x in bc else True for x in mask]

# solution
temperature = np.zeros(nnodes)
temperature[0] = 40
temperature[mask] = np.linalg.solve(Kglobal[np.ix_(mask, mask)], 
                                       Fglobal[mask])

print(temperature)