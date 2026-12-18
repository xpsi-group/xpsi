"""Caching sky-map intensities at a subset of the imaged phases (allowed for
``time_is_space`` sky maps). The integrator must store each cached phase in its
own row of the cache, not at its index among all phases (which would write past
the end of the cache), the ``images`` setter must accept a partial cache, and
``image()`` must accept ``cache_phase_indices``."""

import numpy as np
import pytest

import xpsi
from xpsi.tests.test_skymap_global_variables import _star

pytestmark = pytest.mark.filterwarnings("ignore")


def test_partial_phase_cache():
    photosphere, _ = _star(["ST"])
    pl = xpsi.PhotospherePlotter(photosphere)
    phases = np.linspace(0.0, 1.0, 9) * 2.0 * np.pi
    energies = np.array([0.5, 1.0, 2.0])
    cached = np.array([0, 4, 8], dtype=np.int32)

    pl.image(reimage=True, energies=energies, phases=phases, sqrt_num_rays=40,
             threads=2, cache_intensities=0.5, cache_phase_indices=cached,
             sky_map_kwargs=dict(time_is_space=True), deactivate_verbosity=True)
    partial = np.array(pl.images[-1], dtype=float)
    assert partial.shape[0] == len(cached)

    # the same maps as when caching every phase
    pl.image(reimage=True, energies=energies, phases=phases, sqrt_num_rays=40,
             threads=2, cache_intensities=0.5, deactivate_verbosity=True)
    full = np.array(pl.images[-1], dtype=float)
    assert np.allclose(partial, full[cached], rtol=1.0e-6, atol=0.0)
