import numpy as np

def NodeTemperature(temperature: np.ndarray):
   
    print(f'{"Node":^6}|{"Temperature (C)":^18}')
    print(f'{"-"*6}+{"-"*18}')

    for node, temp in enumerate(temperature):
        print(f'{node + 1:^6}|{temp:^18.3f}')

def rateHeat(temperature: np.ndarray, kxx: float, le: float, a: float):
    B = np.array([-1/le, 1/le])
    q = -kxx * (B @ temperature)   # heat flux (W/m²)
    return q, q * a                # flux and heat rate (W)

# Boudary conditions and material properties
T0 = 100        # Temperature at the wall (C)
Tinf = 10       # Free stream temperature (C)
h = 800         # W/(m².C)
kxx = 60        # W/(m.C)

# Rod features
l = 225e-3     # length (m)
r = 50e-3      # radius (m) 
a = np.pi*r**2 # area (m²)

# Nodal connectivitity
nel = 3          # number of elements
nnodes = nel + 1 # number of nodes
le = l/nel

# stiffness matrix + force vector
Kglobal = np.zeros((nnodes, nnodes))
Fglobal = np.zeros(nnodes)

for element in range(nel):
    # local stiffness 
    kper = h*2*np.pi*r*le/6*np.array([[2, 1], [1, 2]]) # convective heat loss over the perimeter
    kele = a*kxx/le*np.array([[1, -1], [-1, 1]])       # conduction

    DOF = [element , element + 1]
    Kglobal[np.ix_(DOF, DOF)] += kele + kper
    Fglobal[DOF] += h*Tinf*np.pi*r*le*np.array([1, 1])

# convection term at the end of the rod
Kglobal[np.ix_(DOF, DOF)] += h*a*np.array([[0, 0], [0, 1]])
Fglobal[DOF] += h*Tinf*a*np.array([0, 1])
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
    q, Q = rateHeat(temperature[[i, i + 1]], kxx, le, a)
    print(f'{i + 1:^9}|{q:^16.2f}|{Q:^12.3f}')