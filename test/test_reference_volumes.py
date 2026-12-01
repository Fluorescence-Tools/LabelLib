"""Accessible volumes on a fixed protein-like obstacle cloud, against the
values of LabelLib 1!1.0.0's algorithms (binary-heap path search, no
pruning; computed 2026-12-01 with sourceClearRadius added).

Speed-ups of the path search and the dye exclusion must not change a single
accessible cell: on arm64 the grids were bit-identical on 720 real-protein
cases. The tolerances below only absorb float differences between platforms
(x86, arm64, wasm)."""
import itertools

import numpy as np
import pytest

import LabelLib as ll

RNG = np.random.default_rng(20261201)
# a protein-like obstacle cloud: 1500 atoms in a 22 A ball, radii 1.6-2.3 A
pts = RNG.normal(size=(1500, 3)); pts /= np.linalg.norm(pts, axis=1)[:, None]
pts *= 22.0 * RNG.random(1500)[:, None] ** (1 / 3)
atoms = np.vstack([pts.T, 1.6 + 0.7 * RNG.random(1500)]).astype(np.float32)
src = np.array([0.0, 0.0, 23.5], dtype=np.float32)   # on the surface


# [AV1 points, AV3 weight sum, reachable path cells, sum of path lengths]
REFERENCE = {
    "2.5 0.7 0.0": [
        45980,
        45275.0,
        54384,
        894502.642
    ],
    "2.5 0.7 4.0": [
        48764,
        48018.0,
        54384,
        876820.876
    ],
    "2.5 1.0 0.0": [
        16435,
        16206.333,
        18553,
        300346.726
    ],
    "2.5 1.0 4.0": [
        16757,
        16520.0,
        18553,
        298653.411
    ],
    "4.5 0.7 0.0": [
        0,
        0.0,
        0,
        0.0
    ],
    "4.5 0.7 4.0": [
        47798,
        46141.668,
        54384,
        881828.277
    ],
    "4.5 1.0 0.0": [
        15564,
        15030.334,
        18553,
        305943.688
    ],
    "4.5 1.0 4.0": [
        16440,
        15885.333,
        18553,
        300214.634
    ]
}


@pytest.mark.parametrize("key", sorted(REFERENCE))
def test_matches_reference(key):
    lw, grid, clear = (float(v) for v in key.split())
    src = np.array([0.0, 0.0, 23.5], dtype=np.float32)
    a1 = np.asarray(ll.dyeDensityAV1(atoms, src, 20.0, lw, 3.5, grid, sourceClearRadius=clear).grid_arr())
    a3 = np.asarray(ll.dyeDensityAV3(atoms, src, 20.0, lw, [5.0, 4.5, 1.5], grid, sourceClearRadius=clear).grid_arr())
    m = np.asarray(ll.minLinkerLength(atoms, src, 20.0, lw, 3.5, grid, sourceClearRadius=clear).grid_arr())
    r = m[(m > 0) & (m < 1e30)]
    n1, w3, nm, sm = REFERENCE[key]
    assert abs(int((a1 > 0).sum()) - n1) <= max(2, 1e-3 * n1)
    assert float(a3[a3 > 0].sum()) == pytest.approx(w3, rel=1e-3, abs=2)
    assert int(r.size) == nm
    assert float(r.astype(np.float64).sum()) == pytest.approx(sm, rel=1e-5)
