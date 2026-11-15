import numpy as np

def NodeTemperature(temperature: np.ndarray):
   
    print(f'{"Node":^6}|{"Temperature (C)":^18}')
    print(f'{"-"*6}+{"-"*18}')

    for node, temp in enumerate(temperature):
        print(f'{node + 1:^6}|{temp:^18.2f}')

def rateHeat(temperature: np.ndarray, kxx: float, le: float, a: float):
    B = np.array([-1/le, 1/le])
    q = -kxx * (B @ temperature)   # heat flux (W/m²)
    return q, q * a                # flux and heat rate (W)