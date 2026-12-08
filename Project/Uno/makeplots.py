from gauss_newton import gauss_newton   # import this FIRST (it sets up the paths)
from func_gn import get_data_json, phi1, phi2
import numpy as np, os
import matplotlib.pyplot as plt

proj = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
cases = [
    (phi1, "data1.json", [1., 1.]),
    (phi1, "data2.json", [1., 1.]),
    (phi2, "data1.json", [1., 2., 3., 4.]),
    (phi2, "data2.json", [8.75538, 3.22733, 5.24550, 0.96908]),  # peeling start
]
for phi, data, x0 in cases:
    t, y = get_data_json(os.path.join(proj, data))
    gauss_newton(phi, t, y, np.array(x0), 1e-4, False, True)