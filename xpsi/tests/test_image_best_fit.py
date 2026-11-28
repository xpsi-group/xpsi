"""Tests of :func:`xpsi.PhotospherePlotter.image_best_fit` on the fast ST
example (``examples/examples_fast``: model script and MultiNest outputs)."""

import os
import sys

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

from xpsi.PhotospherePlotter import (image_best_fit, _read_multinest_summary,
                                     _read_best_fit)

pytestmark = pytest.mark.filterwarnings("ignore")

EXAMPLE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..",
                                       "examples", "examples_fast"))
RUN = os.path.join(EXAMPLE, "Outputs", "ST_live_1000_eff_0.3_seed0_v2")
# the full run: samples file but no summary file
FULL_RUN = os.path.join(EXAMPLE, "Outputs", "ST_live_1000_eff_0.3_seed0")


@pytest.fixture(scope="module")
def likelihood():
    if not os.path.isfile(RUN + "summary.txt"):
        pytest.skip("examples/examples_fast is not available")
    modules = os.path.join(EXAMPLE, "Modules")
    cwd = os.getcwd()
    sys.path.insert(0, modules)
    os.chdir(modules)  # the model script uses relative paths
    try:
        import main
    finally:
        os.chdir(cwd)
        sys.path.remove(modules)
    return main.likelihood


def test_read_summary(likelihood):
    best_fit, map_point = _read_multinest_summary(RUN)
    assert len(best_fit) == len(map_point) == len(likelihood.names)


def test_image_best_fit(likelihood, tmp_path):
    out = image_best_fit(likelihood, RUN, point="MAP", sqrt_num_rays=40,
                         num_phases=9, energies=np.geomspace(0.3, 3.0, 6),
                         threads=2, movie=False, sky_map=True,
                         projection_2D_model="ST", root_dir=str(tmp_path),
                         sky_map_kwargs=dict(show_projection_2D=True),
                         verbose=False)
    assert np.allclose(out["vector"], _read_multinest_summary(RUN)[1])
    assert np.isfinite(out["log_likelihood"])
    for key in ("sky_map", "projection_2D"):
        assert os.path.isfile(out["files"][key])


def test_image_best_fit_from_dict(likelihood, tmp_path):
    out = image_best_fit(likelihood, point={"cos_inclination": 0.5},
                         sqrt_num_rays=40, num_phases=9,
                         energies=np.geomspace(0.3, 3.0, 6), threads=2,
                         movie=False, sky_map=False, root_dir=str(tmp_path),
                         verbose=False)
    assert out["vector"][likelihood.names.index("cos_inclination")] == 0.5
    assert np.isclose(out["plotter"]._ray_map_inclination, np.arccos(0.5))


def test_max_likelihood_from_samples_file(likelihood):
    """ Without a summary file, the maximum likelihood comes from the
    samples file. (The likelihood is not compared: the example runs were
    made with an earlier version of the example model.) """
    if not os.path.isfile(FULL_RUN + ".txt"):
        pytest.skip("the full example run is not available")
    assert not os.path.isfile(FULL_RUN + "summary.txt")
    samples = np.loadtxt(FULL_RUN + ".txt")
    vector = _read_best_fit(FULL_RUN, "maxL", len(likelihood.names))
    assert len(vector) == len(likelihood.names)
    assert np.array_equal(vector, samples[np.argmin(samples[:, 1]), 2:])
    with pytest.raises(IOError):
        _read_best_fit(FULL_RUN, "MAP", len(likelihood.names))
