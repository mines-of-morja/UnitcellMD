import importlib.util
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location("peaks", Path(__file__).with_name("peaks.py"))
peaks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(peaks)


def test_two_gaussians_shifted():
    nu = np.arange(300.0, 2100.0, 0.4)
    g = lambda c, w=8.0: np.exp(-0.5 * ((nu - c) / w) ** 2)
    free = g(893.0) + 0.5 * g(1780.0)
    bound = g(903.0) + 0.5 * g(1760.0)
    rows = peaks.pair(
        peaks.local_maxima(nu, free, 0.15), peaks.local_maxima(nu, bound, 0.15), 15.0
    )
    assert len(rows) == 2
    assert abs(rows[0]["shift_cm1"] - 10.0) < 0.05
    assert rows[1]["bound_cm1"] is None  # 20 cm⁻¹ apart: beyond the match distance
