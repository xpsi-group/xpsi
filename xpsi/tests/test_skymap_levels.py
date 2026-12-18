"""Regression test for the sky-map contour levels with single-precision
intensities (NumPy >= 2 keeps ``0.001 * float32`` in single precision, so the
extra zero-intensity level could underflow to zero)."""

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from xpsi.PhotospherePlotter import _intensity_levels


@pytest.mark.parametrize("scale", [1.0, 1.0e-30, 1.0e-43])
def test_levels_strictly_increasing_for_float32(scale):
    images = np.zeros((2, 3, 50), dtype=np.float32)
    images[:, :, 10:] = np.float32(scale) * np.arange(1, 41, dtype=np.float32)

    levels = _intensity_levels(images[:, 0, :], 100, True)
    assert levels.dtype == np.float64
    assert levels[0] == 0.0 and levels[1] > 0.0
    assert np.all(np.diff(levels) > 0.0)

    # matplotlib accepts them (it raised "Contour levels must be increasing")
    rng = np.random.default_rng(1)
    fig, ax = plt.subplots()
    ax.tricontourf(rng.random(50), rng.random(50), images[0, 0], levels=levels)
    plt.close(fig)

    levels = _intensity_levels(images, 100, False)
    assert len(levels) == 100 and np.all(np.diff(levels) > 0.0)
