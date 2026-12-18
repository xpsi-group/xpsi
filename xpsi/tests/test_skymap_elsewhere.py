"""Imaging of emission from the rest of the surface: ``Elsewhere`` (outside
the hot regions) and ``Everywhere`` (a uniform surface without hot regions).

1. The 17th global variable (the elsewhere log10 temperature) and its
   Python counterpart in the sky maps (fast).
2. The atmospheres passed to the image-plane integrator (fast).
3. End to end: the pulse profile computed by the image-plane code
   (:meth:`xpsi.PhotospherePlotter.image`) must match the ordinary pulse
   calculation, with elsewhere in a blackbody or in its own numerical
   atmosphere, and inside an omission circle. At 0.3 keV the elsewhere
   emission dominates, so a missing elsewhere, or one in the wrong
   atmosphere or normalisation, changes the ratio of the two codes' fluxes
   between 0.3 and 2 keV by tens of percent.
4. The 2D projection tool with elsewhere and everywhere.
"""

import numpy as np
import pytest

import xpsi
from xpsi.PhotospherePlotter import (hot_region_global_variables,
                                     _image_plane_atmospheres)
from xpsi.tests.test_skymap_global_variables import _region, FREQ, COSI
from xpsi.tools import phase_interpolator

pytestmark = pytest.mark.filterwarnings("ignore")

ENERGIES = np.array([0.3, 2.0])  # keV; elsewhere dominates at 0.3 keV
T_ELSEWHERE = 5.9


def _spacetime():
    return xpsi.Spacetime(bounds={}, values=dict(frequency=FREQ, mass=1.4,
                                                 radius=12.0, distance=0.2,
                                                 cos_inclination=COSI))


def _write_table(path):
    """ A small Num4D table in the NSX format: a blackbody times
    2 (0.4 + 0.9 mu), i.e. limb-darkened and twice as bright. """
    k, h, c = 1.380649e-16, 6.62607015e-27, 2.99792458e10
    rows = []
    for logT in np.round(np.arange(5.7, 6.101, 0.05), 3):
        for logg in np.round(np.arange(13.9, 14.51, 0.1), 3):
            for logx in np.round(np.arange(-1.3, 1.701, 0.075), 3):
                x = 10.0 ** logx
                for mu in np.linspace(1.0, 0.01, 8):  # descending, as in NSX
                    I = (2.0 * k**3 * x**3 / (h**2 * c**2 * np.expm1(x))
                         * 2.0 * (0.4 + 0.9 * mu))
                    rows.append((logx, mu, np.log10(I), logT, logg))
    np.savetxt(path, np.array(rows), fmt='%.8e')
    return str(path)


def _star(names, elsewhere_atm="BB", table=None):
    regions = [_region(tag, name, tag == "s") for tag, name in zip("ps", names)]
    hot = regions[0] if len(regions) == 1 else xpsi.HotRegions(tuple(regions))
    elsewhere = xpsi.Elsewhere(bounds={},
                               values=dict(elsewhere_temperature=T_ELSEWHERE),
                               sqrt_num_cells=64, num_rays=512,
                               atm_ext=elsewhere_atm)
    photosphere = xpsi.Photosphere(hot=hot, elsewhere=elsewhere,
                                   values=dict(mode_frequency=FREQ))
    if table is not None:
        photosphere.elsewhere_atmosphere = table
    xpsi.Star(_spacetime(), photosphere).update(threads=2, force_update=True)
    return photosphere, regions


def _everywhere(T=6.0):
    everywhere = xpsi.Everywhere(time_invariant=True, bounds={},
                                 values=dict(temperature=T),
                                 sqrt_num_cells=64, num_rays=512)
    photosphere = xpsi.Photosphere(hot=None, elsewhere=None,
                                   everywhere=everywhere,
                                   values=dict(mode_frequency=FREQ))
    xpsi.Star(_spacetime(), photosphere).update(threads=2, force_update=True)
    return photosphere


def _image(photosphere, phases, sqrt_num_rays=250):
    plotter = xpsi.PhotospherePlotter(photosphere)
    plotter.image(reimage=True, energies=ENERGIES, phases=phases * 2 * np.pi,
                  sqrt_num_rays=sqrt_num_rays, threads=2, max_steps=100000,
                  epsrel_ray=1.0e-12, deactivate_verbosity=True)
    return plotter


# ---------------------------------------------------------------------------
# Global variables and the Python surface model
# ---------------------------------------------------------------------------

def test_global_variables_with_elsewhere():
    photosphere, _ = _star(["ST"])
    gv = hot_region_global_variables(photosphere)
    assert len(gv) == 17 and gv[16] == T_ELSEWHERE
    gv = xpsi.PhotospherePlotter(photosphere).global_variables
    assert gv[16] == T_ELSEWHERE


def test_global_variables_everywhere():
    gv = xpsi.PhotospherePlotter(_everywhere(6.1)).global_variables
    assert len(gv) == 17 and gv[16] == 6.1
    assert np.all(gv[[2, 5, 8, 11]] == 0.0)  # no hot-region circles


def test_surface_log_temperature_elsewhere():
    from xpsi.utilities.SkyMapRenderer import (surface_log_temperature,
                                               temperature_norm)
    gv = np.zeros(17)
    gv[0:3] = (np.pi / 2, 0.0, 0.2)          # omission circle (T = -1)
    gv[3:6] = (np.pi / 2, 0.0, 0.4)          # emitting circle
    gv[12:14] = (-1.0, 6.3)
    gv[16] = 5.8
    theta = np.array([np.pi / 2, np.pi / 2, np.pi / 2, 0.0])
    phi = np.array([0.0, 0.3, 1.0, 0.0])
    T = surface_log_temperature(theta, phi, gv)
    # omission circle and outside: elsewhere; the secondary circles (zero
    # radius, centred on the pole) are empty
    assert list(T) == [5.8, 6.3, 5.8, 5.8]
    norm = temperature_norm(gv)
    assert norm.vmin < 5.8 and norm.vmax > 6.3
    gv[16] = -1.0
    T = surface_log_temperature(theta, phi, gv)
    assert np.isnan(T[0]) and T[1] == 6.3 and np.isnan(T[2]) and np.isnan(T[3])
    assert np.array_equal(np.isnan(surface_log_temperature(theta, phi, gv[:16])),
                          np.isnan(T))


def test_intensity_from_globals_pads_16_variables():
    """ The compiled module reads 17 variables; 16 mean no elsewhere. """
    from xpsi.surface_radiation_field import intensity_from_globals
    spacetime = _spacetime()
    gv = np.zeros(16)
    gv[0:3] = (np.pi / 2, 0.0, 0.2)
    gv[12] = 6.3
    n = 2
    args = (np.ones(n), np.ones(n), np.array([np.pi / 2, np.pi / 2]),
            np.array([0.0, 1.0]), np.zeros(n))
    geometry = (spacetime.R, spacetime.zeta, spacetime.epsilon,
                spacetime.obl_surfgrav_ind)
    I16 = intensity_from_globals(*args, gv, *geometry)
    I17 = intensity_from_globals(*args, np.append(gv, 5.8), *geometry)
    assert I16[0] > 0.0 and I16[1] == 0.0
    assert I17[0] == I16[0] and I17[1] > 0.0


# ---------------------------------------------------------------------------
# Atmospheres for the integrator
# ---------------------------------------------------------------------------

def test_image_plane_atmospheres():
    from types import SimpleNamespace
    table = ('table',)

    def ph(hot=None, elsewhere=None, everywhere=None):
        return SimpleNamespace(hot=hot, elsewhere=elsewhere,
                               everywhere=everywhere, _hot_atmosphere=(),
                               _elsewhere_atmosphere=table,
                               _everywhere_atmosphere=table)

    hot = SimpleNamespace(objects=[SimpleNamespace(atm_ext=5)])
    # hot "user" is hot_user (5 in hot_wrapper), not the burst blackbody (3)
    assert _image_plane_atmospheres(ph(hot), 'user') == (5, None, 0, None)
    # elsewhere in its own atmosphere (elsewhere_wrapper codes)
    assert _image_plane_atmospheres(
        ph(hot, SimpleNamespace(atm_ext=2)), 'BB') == (1, None, 2, table)
    # everywhere: the whole surface is elsewhere, in the everywhere atmosphere
    assert _image_plane_atmospheres(ph(None, None, object()), 'user') \
        == (1, None, 3, table)
    # a custom surface radiation field: no separate elsewhere atmosphere
    assert _image_plane_atmospheres(
        ph(hot, SimpleNamespace(atm_ext=2)), 'BB', False) == (1, None, 0, None)
    missing = ph(hot, SimpleNamespace(atm_ext=2))
    missing._elsewhere_atmosphere = ()
    with pytest.raises(ValueError, match="not loaded"):
        _image_plane_atmospheres(missing, 'BB')


# ---------------------------------------------------------------------------
# End to end: image-plane pulse versus the ordinary pulse calculation
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("names,atm,shape_tolerance", [
    (["ST"], "BB", 0.04),
    (["CST"], "BB", 0.08),    # thin ring (0.05 rad): resolution limited
    (["ST"], "Num4D", 0.04),
], ids=["ST", "CST-omission", "ST-elsewhere-Num4D"])
def test_image_plane_pulse_with_elsewhere(names, atm, shape_tolerance,
                                          tmp_path):
    table = _write_table(tmp_path / "fake_nsx.out") if atm == "Num4D" else None
    photosphere, regions = _star(names, atm, table)
    photosphere.integrate(ENERGIES, threads=2)
    phases = np.linspace(0.0, 1.0, 33)
    ordinary = np.zeros((len(ENERGIES), len(phases)))
    for region, signal in zip(regions, photosphere.signal):
        for component in signal:  # includes the elsewhere spectrum
            ordinary += phase_interpolator(phases, region.phases_in_cycles,
                                           np.ascontiguousarray(component),
                                           region["phase_shift"])
    image = _image(photosphere, phases).images[0]
    for i in range(len(ENERGIES)):
        a = ordinary[i] / ordinary[i].mean()
        b = image[i] / image[i].mean()
        assert np.max(np.abs(a - b)) < shape_tolerance
    ratio = ordinary.mean(axis=1) / image.mean(axis=1)
    assert abs(ratio[0] / ratio[1] - 1.0) < 0.01


def test_image_plane_spectrum_everywhere():
    photosphere = _everywhere()
    photosphere.integrate(ENERGIES, threads=2)
    ordinary = np.asarray(photosphere.signal[0][0])[:, 0]
    image = _image(photosphere, np.linspace(0.0, 1.0, 3)).images[0][:, 0]
    ratio = ordinary / image
    assert abs(ratio[0] / ratio[1] - 1.0) < 0.015


# ---------------------------------------------------------------------------
# 2D projection tool
# ---------------------------------------------------------------------------

def _projection_rgba(params, model, **kwargs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from xpsi.utilities.ProjectionToolFilled import plot_projection_filled
    ax = plot_projection_filled(params, model, "I", resolution=101,
                                colorbar=False, **kwargs)
    images = [im.get_array() for im in ax.get_images()]
    plt.close(ax.figure)
    return images[-1]   # the near hemisphere


def test_projection_tool_elsewhere_and_everywhere():
    from xpsi.utilities.ProjectionToolFilled import (
        surface_background_temperature, animate_projection_filled)
    spot = dict(p__phase_shift=0.0, p__super_colatitude=np.arccos(COSI),
                p__super_radius=0.3, p__super_temperature=6.3,
                cos_inclination=COSI)
    centre, corner = (50, 50), (50, 5)   # spot centre; outside the spot

    near = _projection_rgba(spot, "ST")
    assert near[centre][3] == 1.0 and near[corner][3] == 0.0

    params = dict(spot, elsewhere_temperature=5.9)
    assert surface_background_temperature(params, "ST") == 5.9
    near = _projection_rgba(params, "ST", elsewhere_alpha=0.6)
    assert near[centre][3] == 1.0 and near[corner][3] == pytest.approx(0.6)
    assert not np.allclose(near[centre][:3], near[corner][:3])
    near = _projection_rgba(params, "ST", elsewhere_temperature=False)
    assert near[corner][3] == 0.0
    near = _projection_rgba(spot, "ST", elsewhere_temperature=6.0)
    assert near[corner][3] > 0.0

    # an opaque surface hides the far side: no far-side layer is drawn
    import matplotlib.pyplot as plt
    from xpsi.utilities.ProjectionToolFilled import plot_projection_filled
    counts = []
    for alpha in (0.6, 1.0):
        ax = plot_projection_filled(params, "ST", "I", resolution=51,
                                    colorbar=False, elsewhere_alpha=alpha)
        counts.append(len(ax.get_images()))
        plt.close(ax.figure)
    assert counts[1] == counts[0] - 1

    uniform = dict(temperature=6.0, cos_inclination=COSI)
    near = _projection_rgba(uniform, "Everywhere")
    assert near[centre][3] == near[corner][3] > 0.0
    assert np.allclose(near[centre][:3], near[corner][:3])


def test_projection_tool_everywhere_movie(tmp_path):
    from xpsi.utilities.ProjectionToolFilled import animate_projection_filled
    out = animate_projection_filled(dict(temperature=6.0, cos_inclination=COSI),
                                    "Everywhere", filename=str(tmp_path / "m.gif"),
                                    n_frames=2, resolution=60, dpi=30)
    assert (tmp_path / "m.gif").exists() and out.endswith("m.gif")
