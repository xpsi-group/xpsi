"""Tests of :func:`xpsi.PhotospherePlotter.hot_region_global_variables`, which
builds the global variables for imaging a photosphere's hot regions with the
compiled default ``local_variables`` module.

1. The 17 numbers for each hot-region type (fast, no imaging).
2. End to end: for the same parameters, the pulse profile computed by the
   image-plane code (:meth:`xpsi.PhotospherePlotter.image`) must match the
   ordinary pulse calculation (``Photosphere.integrate``). This fixes the
   conventions (antiphase, ceding and omission azimuths, omission handled as a
   non-emitting superseding circle): flipping the sign of an offset azimuth
   changes the profile by tens of percent or more.
"""

import numpy as np
import pytest

import xpsi
from xpsi.PhotospherePlotter import hot_region_global_variables
from xpsi.tools import phase_interpolator

pytestmark = pytest.mark.filterwarnings("ignore")

FREQ, COSI = 300.0, 0.4
ENERGIES = np.array([0.5, 2.0])  # keV; the cooler ceding circles dominate at 0.5

PARAMS = {"p": dict(phase_shift=0.12, super_colatitude=1.1, super_radius=0.25,
                    super_temperature=6.3,
                    cede_colatitude=1.35, cede_radius=0.5, cede_azimuth=0.6,
                    cede_temperature=6.1,
                    omit_colatitude=1.3, omit_radius=0.2, omit_azimuth=0.4),
          "s": dict(phase_shift=-0.07, super_colatitude=2.2, super_radius=0.3,
                    super_temperature=6.25,
                    cede_colatitude=2.0, cede_radius=0.55, cede_azimuth=-0.5,
                    cede_temperature=6.05,
                    omit_colatitude=2.1, omit_radius=0.2, omit_azimuth=-0.3)}


def _region(tag, name, antiphased):
    """ A hot region of type name ('ST', 'CDT', 'PDT', 'CST', 'PST', ...). """
    kind = name[-2:]
    geom = name[0] if len(name) == 3 else None
    cede = kind == "DT"
    omit = kind == "ST" and geom is not None
    concentric = geom == "C"
    keys = ["phase_shift", "super_colatitude", "super_radius", "super_temperature"]
    if cede:
        keys += ["cede_radius", "cede_temperature"]
        if not concentric:
            keys += ["cede_colatitude", "cede_azimuth"]
    if omit:
        keys += ["omit_radius"]
        if not concentric:
            keys += ["omit_colatitude", "omit_azimuth"]
    values = {k: PARAMS[tag][k] for k in keys}
    return xpsi.HotRegion(bounds={}, values=values, symmetry=True, omit=omit,
                          cede=cede, concentric=concentric, sqrt_num_cells=32,
                          min_sqrt_num_cells=16, max_sqrt_num_cells=64,
                          num_leaves=128, num_rays=256, is_antiphased=antiphased,
                          prefix=tag, atm_ext="BB")


def _star(names):
    """ names: e.g. ['PDT', 'PDT'] for PDT-U; the secondary is antiphased. """
    regions = [_region(tag, name, tag == "s") for tag, name in zip("ps", names)]
    hot = regions[0] if len(regions) == 1 else xpsi.HotRegions(tuple(regions))
    spacetime = xpsi.Spacetime(bounds={}, values=dict(frequency=FREQ, mass=1.4,
                                                      radius=12.0, distance=0.2,
                                                      cos_inclination=COSI))
    photosphere = xpsi.Photosphere(hot=hot, elsewhere=None,
                                   values=dict(mode_frequency=FREQ))
    xpsi.Star(spacetime, photosphere).update(threads=2, force_update=True)
    return photosphere, regions


def test_global_variables_layout():
    photosphere, _ = _star(["PDT", "PST"])
    gv = hot_region_global_variables(photosphere)
    p, s = PARAMS["p"], PARAMS["s"]
    phi_p = 2 * np.pi * p["phase_shift"]
    phi_s = 2 * np.pi * s["phase_shift"] + np.pi       # antiphased secondary
    expected = [p["super_colatitude"], phi_p, p["super_radius"],
                p["cede_colatitude"], phi_p + p["cede_azimuth"], p["cede_radius"],
                s["omit_colatitude"], phi_s, s["omit_radius"],      # omission
                s["super_colatitude"], phi_s - s["omit_azimuth"], s["super_radius"],
                p["super_temperature"], p["cede_temperature"],
                -1.0, s["super_temperature"],
                -1.0]                                               # no elsewhere
    assert np.allclose(gv, expected)


def test_global_variables_concentric_and_single():
    photosphere, _ = _star(["CDT"])
    gv = hot_region_global_variables(photosphere)
    p = PARAMS["p"]
    assert np.allclose(gv[3:6], [p["super_colatitude"], 2 * np.pi * p["phase_shift"],
                                 p["cede_radius"]])
    assert np.all(gv[6:12] == 0.0) and gv[14] == 0.0 and gv[15] == 0.0

    photosphere, _ = _star(["ST"])
    gv = hot_region_global_variables(photosphere)
    assert np.all(gv[3:6] == 0.0) and gv[13] == 0.0


def _pulses(names, sqrt_num_rays=250):
    photosphere, regions = _star(names)

    photosphere.integrate(ENERGIES, threads=2)
    phases = np.linspace(0.0, 1.0, 33)
    ordinary = np.zeros((len(ENERGIES), len(phases)))
    for region, signal in zip(regions, photosphere.signal):
        for component in signal:  # superseding and (if present) ceding
            ordinary += phase_interpolator(phases, region.phases_in_cycles,
                                           np.ascontiguousarray(component),
                                           region["phase_shift"])

    plotter = xpsi.PhotospherePlotter(photosphere)
    plotter.image(reimage=True, energies=ENERGIES, phases=phases * 2 * np.pi,
                  sqrt_num_rays=sqrt_num_rays, threads=2, max_steps=100000,
                  epsrel_ray=1.0e-12, deactivate_verbosity=True)
    return ordinary, plotter.images[0]


@pytest.mark.parametrize("names", [["PDT", "PDT"], ["ST", "PST"], ["CDT", "CST"]],
                         ids=["PDT-U", "ST+PST", "CDT+CST"])
def test_image_plane_pulse_matches_ordinary_pulse(names):
    """ At 250 rays per ring the profiles agree to ~2% of the mean (mostly a
    constant offset of ~0.002 cycles between the two codes); a wrong azimuth
    convention gives differences of tens of percent or more. The ratio of the
    two (in different units) must be the same at both energies: a missing or
    extra ceding contribution changes the 0.5 keV flux by ~30%. """
    ordinary, image = _pulses(names)
    for i in range(len(ENERGIES)):
        a = ordinary[i] / ordinary[i].mean()
        b = image[i] / image[i].mean()
        assert np.max(np.abs(a - b)) < 0.04
    ratio = ordinary.mean(axis=1) / image.mean(axis=1)
    assert abs(ratio[0] / ratio[1] - 1.0) < 0.01
