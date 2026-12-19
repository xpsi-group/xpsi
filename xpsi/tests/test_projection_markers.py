"""The pole and phase-zero markers of the 2D projection tool can be turned
off, in the main view, the back view and the movies."""

import numpy as np
import pytest

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from xpsi.utilities.ProjectionToolFilled import (plot_projection_filled,
                                                 animate_projection_filled)

pytestmark = pytest.mark.filterwarnings("ignore")

# a spot on the near side; with the observer at i = 60 deg the north pole
# and phase 0 on the equator are visible
SPOT = dict(p__phase_shift=0.0, p__super_colatitude=1.0,
            p__super_radius=0.3, p__super_temperature=6.3,
            cos_inclination=0.5)


def _markers(ax):
    """ Pole stars, phase-zero circles and their labels on the axes. """
    stars = sum(line.get_marker() == "*" for line in ax.lines)
    circles = sum(line.get_marker() == "o" for line in ax.lines)
    labels = [t.get_text() for t in ax.texts]
    return stars, circles, labels


@pytest.mark.parametrize("show_poles,show_phase_zero",
                         [(True, True), (False, True), (True, False),
                          (False, False)])
def test_marker_options(show_poles, show_phase_zero):
    ax = plot_projection_filled(SPOT, "ST", "I", resolution=51, colorbar=False,
                                show_poles=show_poles,
                                show_phase_zero=show_phase_zero)
    stars, circles, labels = _markers(ax)
    plt.close(ax.figure)
    assert (stars > 0) == show_poles
    assert ("N" in labels) == show_poles
    assert (circles > 0) == show_phase_zero
    assert (r"$\phi=0$" in labels) == show_phase_zero


def test_marker_options_back_view():
    for show in (True, False):
        axes = plot_projection_filled(SPOT, "ST", "I", resolution=51,
                                      back_view=True, show_poles=show,
                                      show_phase_zero=show)
        for ax in axes:
            stars, circles, _ = _markers(ax)
            assert (stars + circles > 0) == show
        plt.close(axes[0].figure)


def test_marker_options_movie(tmp_path):
    out = animate_projection_filled(SPOT, "ST", filename=str(tmp_path / "m.gif"),
                                    n_frames=2, resolution=40, dpi=30,
                                    show_poles=False, show_phase_zero=False)
    assert (tmp_path / "m.gif").exists() and out.endswith("m.gif")
