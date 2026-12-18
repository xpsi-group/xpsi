"""Smoke tests of the sky-map styles in PhotospherePlotter (dark/light
styles, options, plot_sky_map, the cos_inclination override) on a small PDT-U
test star. They check that each mode runs and writes its frames, not what
the images look like."""

import os

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

import xpsi
from xpsi.utilities.SkyMapRenderer import (surface_log_temperature,
                                           temperature_norm)
from xpsi.tests.test_skymap_global_variables import _star

pytestmark = pytest.mark.filterwarnings("ignore")

PHASES = np.linspace(0.0, 1.0, 9) * 2.0 * np.pi
ENERGIES = np.geomspace(0.4, 2.5, 6)


@pytest.fixture(scope="module")
def plotter():
    photosphere, _ = _star(["PDT", "PDT"])
    pl = xpsi.PhotospherePlotter(photosphere)
    pl.image(reimage=True, energies=ENERGIES, phases=PHASES, sqrt_num_rays=60,
             threads=2, cache_intensities=0.5, deactivate_verbosity=True)
    return pl


@pytest.mark.parametrize("options", [
    dict(),                                                    # temperature
    dict(colour_by=["temperature", "intensity"], panel_indices=[0, 5]),
    dict(colour_by="intensity", log_intensity=False, panel_indices=[2]),
    dict(colour_by="intensity", energy_bounds=[(0.5, 1.0), (1.0, 2.0)]),
    dict(colour_by=["temperature", "intensity"], phase_average=True,
         panel_indices=[0]),
    dict(style="light", show_projection_2D=True, colormap="viridis"),
    dict(transparent=True, grid_step=30.0, show_grid=True),
    dict(colour_by=["temperature", "intensity"], panel_indices=[0, 5],
         with_pulse_profile_and_spectrum=True),
    dict(show_spectrum=True),                                  # T + spectrum
    dict(show_pulse_profile=True, show_projection_2D=True),
    dict(style="classic", panel_indices=[0, 1, 2]),
], ids=["temperature", "both", "linear", "bands", "phase-average", "light-2D",
        "transparent", "pulse-profile", "temperature-spectrum",
        "pulse-profile-geometric", "classic"])
def test_sky_map_modes(plotter, tmp_path, options):
    kw = dict(options, root_dir=str(tmp_path), file_root="skymap")
    plotter.image(reimage=False, energies=ENERGIES, phases=PHASES,
                  generate_sky_maps=True, sky_map_kwargs=kw,
                  deactivate_verbosity=True)
    n_expected = 1 if options.get("phase_average") else len(PHASES)
    files = [f for f in os.listdir(tmp_path) if f.endswith(".png")]
    assert len(files) == n_expected


def test_plot_sky_map(plotter):
    fig = plotter.plot_sky_map(phase_index=3, colour_by=["temperature",
                                                         "intensity"],
                               energy_index=2, show_projection_2D=True)
    assert len(fig.axes) >= 3
    assert plotter.plot_sky_map(style="classic") is not None


def test_cos_inclination_override():
    photosphere, _ = _star(["ST"])
    pl = xpsi.PhotospherePlotter(photosphere)
    model_cos_i = photosphere._spacetime["cos_inclination"]
    pl.image(reimage=True, energies=ENERGIES[:2], phases=PHASES[:2],
             sqrt_num_rays=40, threads=2, cos_inclination=0.9,
             deactivate_verbosity=True)
    assert np.isclose(pl._ray_map_inclination, np.arccos(0.9))
    assert photosphere._spacetime["cos_inclination"] == model_cos_i
    # the cached ray map must not be reused at another inclination
    pl.image(reimage=True, energies=ENERGIES[:2], phases=PHASES[:2],
             sqrt_num_rays=40, threads=2, deactivate_verbosity=True)
    assert np.isclose(pl._ray_map_inclination, np.arccos(model_cos_i))


def test_surface_log_temperature_and_norm():
    gv = np.zeros(16)
    gv[0:3] = (np.pi / 2, 0.0, 0.2)          # primary superseding circle
    gv[3:6] = (np.pi / 2, 0.0, 0.4)          # primary ceding circle
    gv[12:14] = (6.3, 6.0)
    T = surface_log_temperature(np.array([np.pi / 2, np.pi / 2, np.pi / 2]),
                                np.array([0.0, 0.3, 1.0]), gv)
    assert T[0] == 6.3 and T[1] == 6.0 and np.isnan(T[2])
    norm = temperature_norm(gv)
    assert norm.vmin < 6.0 and norm.vmax > 6.3


def test_background_left_out_of_tight_bbox():
    """ Inline notebook figures crop to the content (no plain border). """
    import matplotlib.pyplot as plt
    from xpsi.utilities.SkyMapRenderer import figure_background
    fig = plt.figure(figsize=(4, 3))
    ax = fig.add_axes([0.2, 0.2, 0.6, 0.6])
    ax.axis('off')
    figure_background(fig, 'dark')
    bbox = fig.get_tightbbox(fig.canvas.get_renderer())
    assert bbox.width < 4.0 and bbox.height < 3.0
    plt.close(fig)


def test_phase_average_min_phases():
    """ The phase-averaged sky map warns below about 1 + pi sqrt(N_rays) / 2.5
    phases (about 250 for 200 x 200 rays). """
    from xpsi.PhotospherePlotter import _phase_average_min_phases
    assert _phase_average_min_phases(200**2) == 253
    assert _phase_average_min_phases(100**2) == 127


def test_image_rejects_unknown_keywords(plotter):
    """ A misspelt option (here the old name plot_sky_maps) is an error,
    not silently ignored. """
    with pytest.raises(TypeError, match="plot_sky_maps"):
        plotter.image(reimage=False, plot_sky_maps=True)


def _photosphere_with_atmospheres(*codes):
    from types import SimpleNamespace
    regions = [SimpleNamespace(atm_ext=c) for c in codes]
    return SimpleNamespace(hot=SimpleNamespace(objects=regions))


def test_image_plane_atm_ext_follows_the_hot_regions():
    from xpsi.PhotospherePlotter import _image_plane_atm_ext
    assert _image_plane_atm_ext(_photosphere_with_atmospheres(1, 1)) == 'BB'
    assert _image_plane_atm_ext(_photosphere_with_atmospheres(2, 2)) == 'Num4D'
    assert _image_plane_atm_ext(_photosphere_with_atmospheres(5)) == 'user'
    assert _image_plane_atm_ext(_photosphere_with_atmospheres(2), 'Num4D') == 'Num4D'
    with pytest.raises(ValueError, match="differs"):
        _image_plane_atm_ext(_photosphere_with_atmospheres(2, 2), 'BB')
    with pytest.raises(ValueError, match="pass atm_ext explicitly"):
        _image_plane_atm_ext(_photosphere_with_atmospheres(1, 2))
    assert _image_plane_atm_ext(_photosphere_with_atmospheres(1, 2), 'BB') == 'BB'


def test_image_rejects_another_atmosphere_than_the_hot_regions(plotter):
    with pytest.raises(ValueError, match="differs"):
        plotter.image(reimage=True, energies=ENERGIES, phases=PHASES,
                      sqrt_num_rays=20, atm_ext="Num4D",
                      deactivate_verbosity=True)
