import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent.parent))

import numpy as np
import matplotlib.pyplot as plt
from fem.elements.heat import NodeTemperature, rateHeat

# Boudary conditions and material properties
T0 = 200        # Temperature at the wall (C)
Q = 400         # W/(m³)
kxx = 25        # W/(m.C)

# Wall features
l = 1          # length (m)
t = 1          # thickness (m)
A = 1          # area (m²)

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
    Fglobal[DOF] += Q*A*le/2*np.array([1, 1])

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


x = np.linspace(0, l, nel + 1)
Tx = Q*x*l/kxx*(1 - x/2/l) + T0
plt.plot(x, Tx, label = 'Closed-form solution')
plt.scatter(x, temperature, marker='^', c = 'orange', label = 'FEM')
plt.ylim([200, 210])
plt.xlim([0, 1.1])
plt.grid()
plt.legend()
plt.show()