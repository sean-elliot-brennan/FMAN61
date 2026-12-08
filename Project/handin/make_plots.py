"""Save the data + fitted curve for the four cases as PNG files."""
import os
import numpy as np
import matplotlib.pyplot as plt

from func_gn import get_data_json, phi1, phi2
from gauss_newton import gauss_newton

HERE = os.path.dirname(os.path.abspath(__file__))

CASES = [
    (phi1, "data1.json", [1., 1.]),
    (phi1, "data2.json", [1., 1.]),
    (phi2, "data1.json", [1., 2., 3., 4.]),
    (phi2, "data2.json", [8.75538, 3.22733, 5.24550, 0.96908]),  # peeling start
]

if __name__ == "__main__":
    plt.show = lambda: None    # keep gauss_newton from opening windows

    for phi, data, x0 in CASES:
        t, y = get_data_json(os.path.join(HERE, data))
        gauss_newton(phi, t, y, np.array(x0), 1e-4, False, True)
        name = f"fig_{phi.__name__}_{data.replace('.json', '')}.png"
        plt.savefig(os.path.join(HERE, name), dpi=200, bbox_inches="tight")
        plt.close()
        print("saved", name)
