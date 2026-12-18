r""" Rendering of relativistic sky maps in the style of the 2D projection tool.

Used by :class:`~xpsi.PhotospherePlotter.PhotospherePlotter` (``style="dark"``
or ``style="light"``) to draw the images computed by the image-plane ray
tracer: a lensed latitude/longitude grid that rotates with the star, the star's
disc, its limb, and the surface emission coloured either by the surface
temperature or by the observed specific intensity. An orthographic projection
of the same star without light bending can be drawn alongside for comparison.

The colours and styles are shared with
:mod:`xpsi.utilities.ProjectionToolFilled` (``STYLES``, ``INFERNO_DARK_CMAP``).

Conventions (from the image-plane integrator):

* ``images[1]``, ``images[2]``: ray positions :math:`(X, Y)` on the image plane,
  in units of :math:`b_{\rm max} = R_{\rm eq}/\sqrt{1 - r_{\rm s}/R_{\rm eq}}`;
  :math:`+Y` points towards the projected northern spin axis and :math:`+X`
  towards increasing azimuth.
* ``images[3]``, ``images[4]``: colatitude and azimuth of the surface point
  each ray reaches, in the stellar frame at phase zero; ``images[5]`` is the
  radial coordinate (:math:`\le 0` for rays that miss the star).
* ``images[6]``: the phase lag of each ray (radians). At rotational phase
  :math:`p` (radians) the integrator rotates the surface pattern by
  :math:`p - \mathrm{lag}`, so the stellar-frame azimuth seen in a pixel is
  :math:`\phi - p + \mathrm{lag}`. The grid lines drawn here follow the same
  rule, so they rotate with the star, light-travel delays included.

"""

import numpy as np
import matplotlib
import matplotlib.tri as mtri
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.transforms import Bbox
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure

from xpsi.utilities.ProjectionToolFilled import STYLES, INFERNO_DARK_CMAP

__all__ = ["surface_log_temperature", "temperature_norm", "figure_background",
           "style_colours", "SkyMapRenderer", "OrthographicRenderer",
           "INFERNO_DARK_CMAP", "STYLES"]


def surface_log_temperature(theta, phi, global_variables):
    r""" Python version of the compiled default surface radiation field
    (``xpsi/surface_radiation_field/local_variables.pyx``).

    :param theta: Colatitude(s) [radians].
    :param phi: Stellar-frame azimuth(s) [radians].
    :param global_variables: The 17 global variables, as built by
        :func:`xpsi.PhotospherePlotter.hot_region_global_variables` (16 for no
        emission elsewhere).

    :returns: :math:`\log_{10}(T\,[\mathrm{K}])` at each point, or NaN where the
        surface does not emit. Where the two hot regions overlap, the secondary
        takes precedence, as in the compiled module. Outside the hot regions
        (and inside omission circles) the surface is at the elsewhere
        temperature, if that is non-negative.
    """
    gv = np.asarray(global_variables, dtype=float)
    theta = np.asarray(theta, dtype=float)
    phi = np.asarray(phi, dtype=float)

    def separation(colatitude, azimuth):
        c = (np.cos(colatitude) * np.cos(theta)
             + np.sin(colatitude) * np.sin(theta) * np.cos(phi - azimuth))
        return np.arccos(np.clip(c, -1.0, 1.0))

    T_elsewhere = gv[16] if len(gv) > 16 and gv[16] >= 0.0 else np.nan
    T = np.full(np.broadcast(theta, phi).shape, T_elsewhere)
    for b, t in ((0, 12), (6, 14)):
        s_colat, s_azi, s_rad, c_colat, c_azi, c_rad = gv[b:b+6]
        T_super, T_cede = gv[t], gv[t+1]
        # a circle of zero radius is empty
        in_cede = (c_rad > 0.0) & (separation(c_colat, c_azi) <= c_rad)
        in_super = (s_rad > 0.0) & (separation(s_colat, s_azi) <= s_rad)
        T = np.where(in_cede & ~in_super, T_cede, T)
        T = np.where(in_super & (T_super >= 0.0), T_super, T)
    return T


def temperature_norm(global_variables, padding=0.05):
    """ A colour normalisation spanning the emitting temperatures in the
    global variables (log10 K), padded by ``padding`` dex on each side. """
    gv = np.asarray(global_variables, dtype=float)
    temps = []
    for b, t in ((0, 12), (6, 14)):
        if gv[b+2] > 0.0 and gv[t] >= 0.0:
            temps.append(gv[t])
        if gv[b+5] > 0.0 and gv[t+1] >= 0.0:
            temps.append(gv[t+1])
    if len(gv) > 16 and gv[16] >= 0.0:
        temps.append(gv[16])
    if not temps:
        return Normalize(5.0, 7.0)
    lo, hi = min(temps), max(temps)
    if hi - lo < 0.1:
        lo, hi = lo - 0.1, hi + 0.1
    return Normalize(lo - padding, hi + padding)


def style_colours(style):
    """ The colour set for ``style`` (``"dark"`` or ``"light"``). """
    if style not in STYLES:
        raise ValueError("style must be one of %s." % ", ".join(sorted(STYLES)))
    return STYLES[style]


def figure_background(fig, style="dark", transparent=False):
    """ Give the whole figure the style's background (a vertical gradient for
    the dark style), behind all axes; or make it transparent. """
    st = style_colours(style)
    key = (style, transparent)
    if getattr(fig, "_xpsi_background", None) == key:
        return
    fig._xpsi_background = key
    if transparent:
        fig.patch.set_alpha(0.0)
    else:
        fig.patch.set_facecolor(st["bg_bottom"])
        if st["bg_top"] != st["bg_bottom"]:
            bax = fig.add_axes([0, 0, 1, 1], zorder=-100)
            bax.axis("off")
            # leave the background out of tight bounding boxes (e.g. inline
            # notebook figures), so they crop to the content and show no
            # border of the plain face colour
            bax.set_in_layout(False)
            bax.get_tightbbox = lambda *args, **kwargs: Bbox.null()
            gradient = np.linspace(0, 1, 256)[:, None] * np.ones((1, 2))
            cmap = LinearSegmentedColormap.from_list(
                "xpsi_background", [st["bg_bottom"], st["bg_top"]])
            bax.imshow(gradient, cmap=cmap, extent=[0, 1, 0, 1], origin="lower",
                       aspect="auto")
    for ax in fig.axes:
        ax.patch.set_alpha(0.0)


_SCRATCH_AXES = None


def _contour_lines(triangulation, z, levels):
    """ Contour lines of ``z`` on ``triangulation`` at ``levels``, as a list of
    (N, 2) vertex arrays (computed on an off-screen axes and reused). """
    global _SCRATCH_AXES
    if _SCRATCH_AXES is None:
        _SCRATCH_AXES = Figure().add_subplot(111)
    if len(levels) == 0:
        return []
    cs = _SCRATCH_AXES.tricontour(triangulation, z, levels=list(levels))
    try:                                   # matplotlib >= 3.8
        paths = cs.get_paths()
    except AttributeError:                 # older matplotlib
        paths = [p for c in cs.collections for p in c.get_paths()]
    lines = []
    for path in paths:
        # split at MOVETO codes (no simplification: Path.to_polygons would
        # simplify in data units, far too coarsely)
        vertices = np.asarray(path.vertices)
        codes = path.codes
        if codes is None:
            starts = [0]
        else:
            starts = list(np.flatnonzero(codes == path.MOVETO))
            if not starts or starts[0] != 0:
                starts = [0] + starts
        bounds = starts + [len(vertices)]
        for a, b in zip(bounds[:-1], bounds[1:]):
            segment = vertices[a:b]
            if codes is not None:
                closing = codes[a:b] == path.CLOSEPOLY
                if closing.any():  # close the loop explicitly
                    segment = np.vstack([segment[~closing], segment[:1]])
            if len(segment) > 1:
                lines.append(segment)
    cs.remove() if hasattr(cs, 'remove') else None
    _SCRATCH_AXES.cla()
    return lines


def _fill_nearest(z, mask):
    """ Fill NaNs of z inside mask with the nearest finite value. """
    bad = mask & ~np.isfinite(z)
    if not bad.any() or not np.isfinite(z).any():
        return z
    from scipy.ndimage import distance_transform_edt
    idx = distance_transform_edt(~np.isfinite(z), return_distances=False,
                                 return_indices=True)
    return np.where(bad, z[tuple(idx)], z)


def _rgba_layer(z, emit, norm, cmap):
    rgba = cmap(norm(np.where(emit, z, norm.vmin)))
    rgba[..., 3] = emit
    return rgba


def _crosses(values, level):
    """ True for rows (triangles) whose vertex values straddle ``level``. """
    return (values.min(axis=1) < level) & (values.max(axis=1) >= level)


def _clip_to_colatitudes(lines, theta_at, lo, hi):
    """ Cut polylines (arrays of image-plane vertices) to the parts with
    colatitude between ``lo`` and ``hi``. Colatitude is linear along each
    segment (both lie within one triangle of the linear interpolant
    ``theta_at``), so each line ends exactly on the parallel it meets. """
    out = []
    for line in lines:
        th = np.ma.filled(theta_at(line[:, 0], line[:, 1]), np.nan)
        inside = (th >= lo) & (th <= hi)
        current = []
        for k in range(len(line)):
            if k > 0 and inside[k] != inside[k - 1] \
                    and np.isfinite(th[k]) and np.isfinite(th[k - 1]):
                level = lo if min(th[k], th[k - 1]) < lo else hi
                f = (level - th[k - 1]) / (th[k] - th[k - 1])
                point = line[k - 1] + f * (line[k] - line[k - 1])
                current.append(point)
                if not inside[k]:
                    out.append(np.array(current))
                    current = []
            if inside[k]:
                current.append(line[k])
        if len(current) > 1:
            out.append(np.array(current))
    return [seg for seg in out if len(seg) > 1]


def _grid_zorder(emit, inside):
    """ Draw the grid under the emission (zorder 2), unless the emission
    covers most of the disc (e.g. emission elsewhere or everywhere), where
    the grid goes on top (zorder 4) so that it stays visible. """
    n_inside = np.count_nonzero(inside)
    if n_inside and np.count_nonzero(emit & inside) > 0.5 * n_inside:
        return 4
    return 2


def _disc_layer(inside, st):
    disc = np.zeros(inside.shape + (4,))
    disc[..., :3] = to_rgb(st["disk"])
    disc[..., 3] = inside * st["disk_alpha"]
    return disc


def _prepare_axes(ax, L, title, st):
    ax.set_xlim(-L, L)
    ax.set_ylim(-L, L)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.patch.set_alpha(0.0)
    if title:
        ax.set_title(title, color=st["text"])


class SkyMapRenderer(object):
    """ Draws sky-map panels from the image-plane ray map.

    Set up once per image (triangulation of the ray positions and a raster
    grid), then call :meth:`draw` for each panel and frame.

    :param X, Y: Ray positions on the image plane (``images[1]``, ``images[2]``).
    :param theta, phi: Surface colatitude and azimuth reached by each ray
        (``images[3]``, ``images[4]``).
    :param lag: Phase lag of each ray in radians (``images[6]``).
    :param radial: Radial coordinate reached by each ray (``images[5]``); rays
        with ``radial <= 0`` miss the star.
    :param int resolution: Raster size (pixels per side) for the emission.
    :param float extent: Half-width of the plotted region; by default the
        extent of the ray grid plus 4%.
    """

    def __init__(self, X, Y, theta, phi, lag, radial, resolution=700,
                 extent=None):
        self.X = np.asarray(X, dtype=float)
        self.Y = np.asarray(Y, dtype=float)
        self.theta = np.asarray(theta, dtype=float)
        self.phi = np.asarray(phi, dtype=float)
        self.lag = np.asarray(lag, dtype=float)
        self.hit = np.asarray(radial, dtype=float) > 0.0

        self.tri = mtri.Triangulation(self.X, self.Y)
        triangles = self.tri.triangles
        self.tri_miss = ~self.hit[triangles].all(axis=1)
        self.tri_star = mtri.Triangulation(self.X, self.Y, triangles=triangles,
                                           mask=self.tri_miss)
        self._finder = self.tri_star.get_trifinder()

        if extent is None:
            extent = 1.04 * max(np.abs(self.X).max(), np.abs(self.Y).max())
        self.L = float(extent)
        n = int(resolution)
        g = (np.arange(n) + 0.5) / n * 2.0 * self.L - self.L
        self.gx, self.gy = np.meshgrid(g, g)
        tri_index = self._finder(self.gx, self.gy)
        self.inside = tri_index >= 0

        # barycentric weights of each raster pixel in its triangle, so that
        # linear interpolation is a weighted sum of three ray values
        t = triangles[np.where(self.inside, tri_index, 0)]
        x0, y0 = self.X[t[..., 0]], self.Y[t[..., 0]]
        x1, y1 = self.X[t[..., 1]], self.Y[t[..., 1]]
        x2, y2 = self.X[t[..., 2]], self.Y[t[..., 2]]
        det = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2)
        det = np.where(det == 0.0, 1.0, det)
        w0 = ((y1 - y2) * (self.gx - x2) + (x2 - x1) * (self.gy - y2)) / det
        w1 = ((y2 - y0) * (self.gx - x2) + (x0 - x2) * (self.gy - y2)) / det
        self._bary_index = t
        self._bary_weights = np.stack([w0, w1, 1.0 - w0 - w1], axis=-1)

        # phase-independent surface coordinates per pixel: colatitude, and
        # cos/sin of (azimuth + lag), which are rotated by the phase
        hit_theta = np.where(self.hit, self.theta, 0.0)
        a = self.phi + self.lag
        self._theta_raster = self._raster(hit_theta)
        self._cos_raster = self._raster(np.where(self.hit, np.cos(a), 0.0))
        self._sin_raster = self._raster(np.where(self.hit, np.sin(a), 0.0))
        # the stellar disc: pixels whose surrounding rays mostly hit the star
        # (the surface coordinates above are meaningless outside it)
        self._on_star = self._raster(self.hit.astype(float)) >= 0.5
        self._grid_cache = {}

    # ---- helpers
    def _raster(self, values):
        values = np.asarray(values, dtype=float)
        z = np.einsum('...k,...k->...', values[self._bary_index],
                      self._bary_weights)
        return np.where(self.inside, z, np.nan)

    def surface_azimuth(self, phase):
        """ Stellar-frame azimuth reached by each ray at rotational phase
        ``phase`` [radians]. """
        return self.phi - (phase - self.lag)

    def surface_coordinates_raster(self, phase):
        """ Colatitude and stellar-frame azimuth of the surface point seen in
        each raster pixel (NaN off the star), interpolated from the rays. """
        c, s = np.cos(phase), np.sin(phase)
        # cos/sin of (azimuth + lag - phase), from the precomputed rasters
        cos_az = self._cos_raster * c + self._sin_raster * s
        sin_az = self._sin_raster * c - self._cos_raster * s
        return self._theta_raster, np.arctan2(sin_az, cos_az)

    def temperature_raster(self, phase, pattern):
        """ log10 T per raster pixel at ``phase``, from ``pattern(theta, phi)``
        (e.g. :func:`surface_log_temperature` with the global variables). """
        th, az = self.surface_coordinates_raster(phase)
        return np.where(self._on_star, pattern(th, az), np.nan)

    def intensity_raster(self, values, phase=0.0, pattern=None):
        """ Interpolate per-ray intensities to the raster.

        With ``pattern`` (a function of colatitude and azimuth returning a
        region label, e.g. the temperature), each pixel's emission is decided
        by the exact region shapes and its value is interpolated only from rays
        that see the same region, so edges are sharp and values never mix
        across a boundary. Without it, a pixel emits if most of the surrounding
        rays do.

        :returns: (values, emitting mask) on the raster.
        """
        values = np.asarray(values, dtype=float)
        emitting = self.hit & np.isfinite(values) & (values > 0.0)
        if pattern is not None:
            th, az = self.surface_coordinates_raster(phase)
            label_pix = np.where(self._on_star, pattern(th, az), np.nan)
            emit = np.isfinite(label_pix)
            label_ray = np.where(self.hit,
                                 pattern(self.theta, self.surface_azimuth(phase)),
                                 np.nan)
            z = np.full(emit.shape, np.nan)
            for label in np.unique(label_pix[emit]):
                sel = emitting & (label_ray == label)
                if not sel.any():
                    continue
                w = self._raster(sel.astype(float))
                zw = self._raster(np.where(sel, values, 0.0))
                ok = np.isfinite(w) & (w > 0.0) & (label_pix == label)
                z = np.where(ok, zw / np.where(ok, w, 1.0), z)
            z = _fill_nearest(z, emit)
            emit &= np.isfinite(z)
        else:
            w = self._raster(emitting.astype(float))
            zw = self._raster(np.where(emitting, values, 0.0))
            emit = np.isfinite(w) & (w >= 0.5)
            ok = np.isfinite(w) & (w > 0.0)
            z = np.where(ok, zw / np.where(ok, w, 1.0), np.nan)
        return z, emit

    # ---- drawing
    def draw(self, ax, norm, cmap=INFERNO_DARK_CMAP, values=None,
             raster_values=None, phase=0.0, pattern=None, style="dark",
             show_grid=True, show_longitudes=True, grid_step=15.0,
             title=None):
        """ Draw one sky-map panel.

        Give either per-ray ``values`` (e.g. specific intensities, normalised)
        or per-pixel ``raster_values`` (e.g. from :meth:`temperature_raster`;
        NaN = no emission).

        :param norm: Colour normalisation (e.g. ``Normalize`` or ``LogNorm``).
        :param phase: Rotational phase [radians] of this frame (for the grid
            and the region shapes).
        :param bool show_longitudes: Draw the meridians. Set to ``False`` for
            phase-averaged or phase-integrated panels, where only the
            parallels are meaningful.
        """
        st = style_colours(style)
        L = self.L
        _prepare_axes(ax, L, title, st)
        ext = [-L, L, -L, L]
        ax.imshow(_disc_layer(self.inside, st), extent=ext, origin="lower",
                  zorder=1, interpolation="antialiased")
        if raster_values is not None:
            z = np.asarray(raster_values, dtype=float)
            emit = np.isfinite(z)
        else:
            z, emit = self.intensity_raster(values, phase, pattern)
        ax.imshow(_rgba_layer(z, emit, norm, cmap), extent=ext, origin="lower",
                  zorder=3, interpolation="antialiased")
        if show_grid:
            self._draw_grid(ax, phase, st, grid_step, show_longitudes,
                            zorder=_grid_zorder(emit, self.inside))
        if not hasattr(self, '_limb_lines'):
            self._limb_lines = _contour_lines(self.tri, self.hit.astype(float),
                                              [0.5])
        ax.add_collection(LineCollection(self._limb_lines, colors=[st["limb"]],
                                         linewidths=1.4, zorder=5))

    def _grid_paths(self, phase, grid_step, show_longitudes):
        """ Line paths of the grid at ``phase``, cached so that the panels of
        one frame share them: (parallels, equator, meridians, prime meridian),
        each a list of (N, 2) vertex arrays. """
        key = (round(float(phase), 12), float(grid_step), bool(show_longitudes))
        if key in self._grid_cache:
            return self._grid_cache[key]
        if len(self._grid_cache) > 8:
            self._grid_cache.clear()
        step = np.deg2rad(grid_step)
        triangles = self.tri.triangles
        tri = mtri.Triangulation(self.X, self.Y, triangles=triangles,
                                 mask=self.tri_miss)
        th = np.where(self.hit, self.theta, 0.0)
        levels = np.arange(step, np.pi - 1.0e-6, step)
        levels = levels[~np.isclose(levels, 0.5 * np.pi)]
        parallels = _contour_lines(tri, th, levels)
        equator = _contour_lines(tri, th, [0.5 * np.pi])
        meridians, prime = [], []
        if show_longitudes:
            az = self.surface_azimuth(phase)
            # where the azimuth changes by more than half a grid step across
            # a triangle (near the poles, and at the limb) the one-contour
            # trick below would alias, so the meridians leave those
            # triangles out
            a = az[triangles]
            span = np.max(np.abs(np.angle(np.exp(1j * (a - np.roll(a, 1, axis=1))))),
                          axis=1)
            near_pole = span > 0.5 * step
            # the meridians end at the innermost parallels (colatitudes step
            # and pi - step): triangles wholly inside a polar cap are left
            # out, and the lines are cut where they cross into a cap
            th_tri = th[triangles]
            in_cap = (np.all(th_tri < step, axis=1)
                      | np.all(th_tri > np.pi - step, axis=1))
            near_pole &= ~_crosses(th_tri, step) & ~_crosses(th_tri, np.pi - step)
            theta_at = mtri.LinearTriInterpolator(
                mtri.Triangulation(self.X, self.Y, triangles=triangles,
                                   mask=self.tri_miss), th)
            # all meridians at once: zeros of the wrapped N * azimuth
            N = max(1, int(round(2.0 * np.pi / step)))
            w = np.where(self.hit, np.angle(np.exp(1j * N * az)), 0.0)
            tri.set_mask(self.tri_miss | near_pole | in_cap
                         | (np.ptp(w[triangles], axis=1) > np.pi))
            meridians = _clip_to_colatitudes(_contour_lines(tri, w, [0.0]),
                                             theta_at, step, np.pi - step)
            w = np.where(self.hit, np.angle(np.exp(1j * az)), 0.0)
            tri.set_mask(self.tri_miss | near_pole | in_cap
                         | (np.ptp(w[triangles], axis=1) > np.pi))
            prime = _clip_to_colatitudes(_contour_lines(tri, w, [0.0]),
                                         theta_at, step, np.pi - step)
        paths = (parallels, equator, meridians, prime)
        self._grid_cache[key] = paths
        return paths

    def _draw_grid(self, ax, phase, st, grid_step, show_longitudes, zorder=2):
        parallels, equator, meridians, prime = self._grid_paths(
            phase, grid_step, show_longitudes)
        for lines, colour, lw, alpha in ((parallels, st["grid"], 0.7, 0.75),
                                         (meridians, st["grid"], 0.7, 0.75),
                                         (equator, st["equator"], 1.6, 0.95),
                                         (prime, st["grid"], 1.3, 0.95)):
            if lines:
                ax.add_collection(LineCollection(lines, colors=[colour],
                                                 linewidths=lw, alpha=alpha,
                                                 zorder=zorder))


class OrthographicRenderer(object):
    r""" The same star without light bending: an orthographic projection of a
    sphere, for comparison with the relativistic sky map.

    Uses the sky-map conventions (north up, azimuth increasing to the right,
    the sub-observer point at stellar-frame azimuth :math:`-p` at phase
    :math:`p`). The disc radius should be :math:`R_{\rm eq}/b_{\rm max} =
    \sqrt{1 - r_{\rm s}/R_{\rm eq}}` in the sky map's units, so that the
    apparent magnification by light bending shows. The star is drawn as a
    sphere (no oblateness), with temperature colouring only.
    """

    def __init__(self, inclination, radius, extent, resolution=700):
        self.inclination = float(inclination)
        self.R = float(radius)
        self.L = float(extent)
        n = int(resolution)
        g = (np.arange(n) + 0.5) / n * 2.0 * self.L - self.L
        self.gx, self.gy = np.meshgrid(g, g)
        x, y = self.gx / self.R, self.gy / self.R
        rho2 = x * x + y * y
        self.inside = rho2 < 1.0
        self._x, self._y = x, y
        self._z = np.sqrt(np.clip(1.0 - rho2, 0.0, None))

    def surface_coordinates_raster(self, phase):
        i = self.inclination
        phi_o = -phase
        n = np.array([np.sin(i) * np.cos(phi_o), np.sin(i) * np.sin(phi_o), np.cos(i)])
        ex = np.array([-np.sin(phi_o), np.cos(phi_o), 0.0])
        ey = np.array([-np.cos(i) * np.cos(phi_o), -np.cos(i) * np.sin(phi_o), np.sin(i)])
        r = (self._x[..., None] * ex + self._y[..., None] * ey
             + self._z[..., None] * n)
        th = np.arccos(np.clip(r[..., 2], -1.0, 1.0))
        az = np.arctan2(r[..., 1], r[..., 0])
        th = np.where(self.inside, th, np.nan)
        az = np.where(self.inside, az, np.nan)
        return th, az

    def draw(self, ax, norm, cmap=INFERNO_DARK_CMAP, phase=0.0, pattern=None,
             style="dark", show_grid=True, grid_step=15.0, title=None):
        st = style_colours(style)
        L = self.L
        _prepare_axes(ax, L, title, st)
        ext = [-L, L, -L, L]
        ax.imshow(_disc_layer(self.inside, st), extent=ext, origin="lower",
                  zorder=1, interpolation="antialiased")
        th, az = self.surface_coordinates_raster(phase)
        gz = 2
        if pattern is not None:
            z = pattern(th, az)
            emit = np.isfinite(z) & self.inside
            ax.imshow(_rgba_layer(z, emit, norm, cmap), extent=ext,
                      origin="lower", zorder=3, interpolation="antialiased")
            gz = _grid_zorder(emit, self.inside)
        if show_grid:
            step = np.deg2rad(grid_step)
            levels = np.arange(step, np.pi - 1.0e-6, step)
            equator = np.isclose(levels, 0.5 * np.pi)
            th0 = np.where(self.inside, th, -1.0)
            if (~equator).any():
                ax.contour(self.gx, self.gy, np.ma.masked_less(th0, 0.0),
                           levels=levels[~equator], colors=[st["grid"]],
                           linewidths=0.7, alpha=0.75, zorder=gz)
            ax.contour(self.gx, self.gy, np.ma.masked_less(th0, 0.0),
                       levels=[0.5 * np.pi], colors=[st["equator"]],
                       linewidths=1.6, alpha=0.95, zorder=gz)
            for lon in np.arange(0.0, 2.0 * np.pi - 1.0e-6, step):
                w = np.angle(np.exp(1j * (az - lon)))
                # meridians end at the innermost parallels, as on the sky map
                w = np.ma.masked_where(~self.inside | (np.abs(w) > 0.5 * np.pi)
                                       | (th < step) | (th > np.pi - step), w)
                ax.contour(self.gx, self.gy, w, levels=[0.0], colors=[st["grid"]],
                           linewidths=1.3 if lon == 0.0 else 0.7,
                           alpha=0.95 if lon == 0.0 else 0.75, zorder=gz)
        t = np.linspace(0.0, 2.0 * np.pi, 400)
        ax.plot(self.R * np.cos(t), self.R * np.sin(t), color=st["limb"],
                lw=1.4, zorder=5)
