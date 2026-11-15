import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent.parent))

import numpy as np
import matplotlib.pyplot as plt
from fem.elements.heat import NodeTemperature, rateHeat

# Boudary conditions and material properties
T0 = 100        # Temperature at the wall (C)
q = 5000        # W/(m³)
kxx =  6        # W/(m.C)

# Rod features
l = 0.4        # length (m)
A = 0.1        # area (m²)

# Nodal connectivitity
nel = 4          # number of elements
nnodes = nel + 1 # number of nodes
le = l/nel

# stiffness matrix + force vector
Kglobal = np.zeros((nnodes, nnodes))
Fglobal = np.zeros(nnodes)

for element in range(nel):
    # local stiffness 
    kele = A*kxx/le*np.array([[1, -1], [-1, 1]])       # conduction

    DOF = [element , element + 1]
    Kglobal[np.ix_(DOF, DOF)] += kele 

Fglobal[DOF] += q*A*np.array([0, 1])
Fglobal -= Kglobal[:, 0]*T0

# boundary conditions
bc = [0]
mask = np.arange(nnodes)
mask = [False if x in bc else True for x in mask]

# solution
temperature = np.zeros(nnodes)
temperature[0] = T0
temperature[mask] = np.linalg.solve(Kglobal[np.ix_(mask, mask)], 
                                       Fglobal[mask])

NodeTemperature(temperature)

print(f'\n{"Element":^9}|{"q (W/m²)":^16}|{"Q (W)":^12}')
print(f'{"-"*9}+{"-"*16}+{"-"*12}')
for i in range(nel):
    
    DOF = [element , element + 1]
    q, Qr = rateHeat(temperature[[i, i + 1]], kxx, le, A)
    print(f'{i + 1:^9}|{q:^16.2f}|{Qr:^12.3f}')