"""The calls the Labelizer makes, on a fixed system: shared by the native
reference and the Pyodide smoke test (smoke_test.mjs runs this file)."""
import json
import numpy as np
import LabelLib as ll

# a small obstacle set (as FlexLabel/python/usage.py) and two attachment points
atoms = np.array([[0.0, -4.0, 22.0, 1.5], [9.0, 0.0, 0.0, 3.0], [9.0, 8.0, 0.0, 3.0],
                  [0.0, -10.5, 0.0, 1.5], [5.0, 0.0, 0.0, 2.0], [0.0, -4.0, -10.5, 1.3],
                  [0.0, -4.0, -11.5, 1.0], [0.0, -4.0, -12.5, 2.5], [0.0, -4.0, -13.5, 1.7],
                  [0.0, -4.0, -14.5, 1.8], [0.0, -4.0, 95.0, 1.5]]).T
s1, s2 = np.array([0.0, -4.0, 0.0]), np.array([20.0, 10.0, 5.0])


def run():
    av1 = ll.dyeDensityAV1(atoms, s1, 20.0, 4.5, 3.5, 0.9)
    av3 = ll.dyeDensityAV3(atoms, s2, 22.0, 4.5, [5.0, 4.5, 1.5], 0.9)
    p1, p3 = av1.points(), av3.points()
    out = {
        "av1_points": int(p1.shape[1]), "av3_points": int(p3.shape[1]),
        "av1_sum_w": float(p1[3].sum()), "av3_sum_w": float(p3[3].sum()),
        "av1_mean_xyz": p1[:3].mean(axis=1).tolist(),
        # Monte Carlo (unseeded in LabelLib): compared with a tolerance
        "mean_distance": float(ll.meanDistance(av1, av3, 100000)),
        "mean_efficiency": float(ll.meanEfficiency(av1, av3, 52.0, 100000)),
    }
    return out


if __name__ == "__main__":
    print(json.dumps(run()))
