"""Copy a few frame pairs of the dense run (x, v at steps 2i and 2i+2) to an .npz for replay.py (the oracle venv has no h5py).

    slice_frames.py trajectory.h5 OUT.npz FRAME [FRAME ...]
"""

import sys

import h5py
import numpy as np

with h5py.File(sys.argv[1]) as h:
    g = h["particles/all"]
    fr = [int(a) for a in sys.argv[3:]]
    idx = [i + k for i in fr for k in (0, 1)]
    np.savez(sys.argv[2], x=np.stack([g["position/value"][i] for i in idx]), v=np.stack([g["velocity/value"][i] for i in idx]),
             t=np.array([g["velocity/time"][i] for i in idx]), box=np.stack([g["box/edges/value"][i] for i in idx]), m=g["mass"][:])  # fmt: skip
