from xpsi.global_imports import *
from xpsi import _warning, _verbose
from xpsi.utils import  make_verbose, verbose

from os.path import join as _join

import xpsi
from xpsi.global_imports import _2pi
from xpsi.pixelmesh.integrator import integrate as _integrate
from xpsi.tools.energy_integrator import energy_integrator
from xpsi.tools.phase_integrator import phase_integrator

if _mpl is not None:
    from matplotlib import pyplot as plt
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg as FigureCanvas
    from matplotlib import rcParams
    from matplotlib.ticker import MultipleLocator, AutoLocator, AutoMinorLocator
    from matplotlib import gridspec
    from matplotlib import cm
    from matplotlib import animation
    import matplotlib.image as mgimg
    from matplotlib.colors import LinearSegmentedColormap
else:
    pass

from xpsi.Photosphere import Photosphere

class PhotospherePlotter( Photosphere ):
    """ A photosphere plotter to do all sorts of cool images.

    """
    def __init__ (self, Photosphere) :
        self.photosphere = Photosphere

    @property
    def global_variables(self):
        """ Get a vector of global surface radiation field variables.

        :returns: An *ndarray[n]* of scalars required to evaluate variables
                  that control the radiation field w.r.t local comoving frames
                  across the stellar surface.

        By default the vector is built from the photosphere itself, for the
        surface radiation field module that X-PSI compiles by default
        (``xpsi/surface_radiation_field/local_variables.pyx``), which
        describes up to two hot regions, each made of a superseding and a
        ceding circle, and a uniform temperature elsewhere on the surface.
        See :func:`hot_region_global_variables` for what is supported. If the
        photosphere has no hot regions but has a uniform ``temperature``
        (e.g. an ``Everywhere`` object), the whole surface emits at that
        temperature (the elsewhere slot of the vector).

        Subclass and override this property if you have compiled a different
        ``local_variables`` module (with its own global variables), such as
        ``xpsi/surface_radiation_field/archive/local_variables/tutorial_spot_and_ring.pyx``.

        """
        if self.photosphere.hot is not None:
            return hot_region_global_variables(self.photosphere)

        temperature = None
        for source in (self.photosphere, self.photosphere.everywhere):
            if source is None:
                continue
            try:
                temperature = source['temperature']
                break
            except KeyError:
                pass
        if temperature is None:
            raise NotImplementedError('The photosphere has no hot regions and '
                                      'no uniform temperature: subclass and '
                                      'provide an implementation of '
                                      'global_variables.')
        gv = _np.zeros(17)
        gv[16] = temperature  # no hot regions: the whole surface emits
        return gv

    @property
    def global_to_local_file(self):
        try:
            return self._global_to_local_file
        except AttributeError:
            return None

    @global_to_local_file.setter
    def global_to_local_file(self, filepath):
        if not isinstance(filepath, str):
            raise TypeError('File path must be a string.')
        elif not _os.path.isfile(filepath):
            raise IOError('File does not exist.')
        self._global_to_local_file = filepath

    @property
    def images(self):
        """ Get the precomputed image information. """
        return self._images

    @images.setter
    def images(self, images):
        """ Store an *ndarray[i,j,k]* of images and associated information. """
        try:
            for i, obj in enumerate(images):
                if not isinstance(obj, _np.ndarray):
                    if i < len(images) - 3:
                        raise TypeError('Image information was expected to be '
                                        'contained in an ndarray.')
                    elif obj is not None and not isinstance(obj, float):
                        raise TypeError('Unexpected type for image information.')
        except TypeError:
            raise TypeError('An iterable of objects containing image '
                            'information must be supplied.')

        if len(images) != 13:
            raise ValueError('There must be six ndarray objects specifing '
                             'image information.')

        msg = 'Image information element %i must have %i dimensions.'

        # tuple elements:
        #   10: elliptical image-plane semi-major axis
        #   11: elliptical image-plane semi-minor axis
        #   the last element is None if intensities not cached
        assert images[0].ndim == 2, msg % (0, 2) # energy-phase resolved signal (2D array)
        assert images[1].ndim == 1, msg % (1, 1) # x coordinate on image plane (1D array)
        assert images[2].ndim == 1, msg % (2, 1) # y coordinate on image plane (1D array)
        assert images[3].ndim == 1, msg % (3, 1) # colatitude mapped to point (x,y) on image plane (1D array)
        assert images[4].ndim == 1, msg % (4, 1) # azimuth mapped to point (x,y) on image plane (1D array)
        assert images[5].ndim == 1, msg % (5, 1) # radial coord mapped to point (x,y) on image plane (1D array)
        assert images[6].ndim == 1, msg % (6, 1) # phase lag
        assert images[7].ndim == 1, msg % (7, 1) # redshift
        assert images[8].ndim == 1, msg % (8, 1) # aberrated ray angle to local surface normal
        assert images[9].ndim == 1, msg % (9, 1) # elliptical image-plane radial array
        if images[12] is not None:               # energy-phase resolved specific intensity sky maps (3D array)
            assert images[12].ndim == 3, msg % (12, 3)

        _num_rays = len(images[1])
        for i in range(2,9):
            assert len(images[i]) == _num_rays,\
                ('Ray map: array length mismatch (array at tuple index %i is '
                 'not equal in length to array at tuple index 1).' % i)

        assert int( _m.sqrt( _num_rays - 1 ) ) == len(images[9]),\
                ('Ray map: array length mismatch for image-plane radial '
                 'coordinate array (array at tuple index 9).')

        if images[12] is not None:
            # intensities may be cached at a subset of the phases (allowed
            # for sky maps that render time in space, ``time_is_space``)
            assert images[12].shape[0] <= images[0].shape[1],\
                    ('Intensity cache dimension 0 exceeds the length of '
                     'dimension 1 of the specific flux array '
                     '(at tuple index 1), meaning the number of phases '
                     'is mismatched.')
            assert images[12].shape[2] == _num_rays,\
                    ('Intensity cache dimension 2 does not match the length of '
                     'ray map arrays (e.g., array at tuple index 1), meaning '
                     'the number of rays is mismatched.')

        self._images = images

    @images.deleter
    def images(self):
        del self._images

    def load_image_data(self, directory):
        """ Load imaging data from disk.

        :param str directory:
            Path to directory to load files from. Should contain files written
            to disk by :meth:`write_image_data`.
        """
        _d = directory

        photon_specific_flux = _np.load(_join(_d, 'photon_specific_flux.npy'))
        x_coordinate = _np.load(_join(_d, 'x_coordinate.npy'))
        y_coordinate = _np.load(_join(_d, 'y_coordinate.npy'))
        colatitude = _np.load(_join(_d, 'colatitude.npy'))
        azimuth = _np.load(_join(_d, 'azimuth.npy'))
        radial_coord = _np.load(_join(_d, 'radial_coord.npy'))
        phase_lag = _np.load(_join(_d, 'phase_lag.npy'))
        redshift = _np.load(_join(_d, 'redshift.npy'))
        abberated_angle = _np.load(_join(_d, 'abberated_angle.npy'))
        IP_radial_array = _np.load(_join(_d, 'IP_radial_array.npy'))
        IP_ellipse_axes = _np.load(_join(_d, 'IP_ellipse_axes.npy'))
        intensity = _np.load(_join(_d, 'intensity.npy'))

        self.images = [photon_specific_flux,
                       x_coordinate,
                       y_coordinate,
                       colatitude,
                       azimuth,
                       radial_coord,
                       phase_lag,
                       redshift,
                       abberated_angle,
                       IP_radial_array,
                       IP_ellipse_axes[0],
                       IP_ellipse_axes[1],
                       intensity]

    def write_image_data(self, directory):
        """ Write imaging data to disk.

        :param str directory:
            Path to directory to write to. Must exist.
        """
        _d = directory

        _np.save(_join(_d, 'photon_specific_flux.npy'), self.images[0])
        _np.save(_join(_d, 'x_coordinate.npy'), self.images[1])
        _np.save(_join(_d, 'y_coordinate.npy'), self.images[2])
        _np.save(_join(_d, 'colatitude.npy'), self.images[3])
        _np.save(_join(_d, 'azimuth.npy'), self.images[4])
        _np.save(_join(_d, 'radial_coord.npy'), self.images[5])
        _np.save(_join(_d, 'phase_lag.npy'), self.images[6])
        _np.save(_join(_d, 'redshift.npy'), self.images[7])
        _np.save(_join(_d, 'abberated_angle.npy'), self.images[8])
        _np.save(_join(_d, 'IP_radial_array.npy'), self.images[9])
        _np.save(_join(_d, 'IP_ellipse_axes.npy'),
                 _np.array(self.images[10:12], dtype=_np.double))
        _np.save(_join(_d, 'intensity.npy'), self.images[12])

    @property
    def photon_specific_flux(self):
        """ Get the photon specific flux as a function of phase and energy.

        :return: A two-dimensional :class:`numpy.ndarray`, where photon energy
                 varies with row number, and phase varies with column number.
        """
        return self._images[0]

    @property
    def photon_specific_intensity(self):
        """ Get the photon specific intensity.

        Function of phase, energy and sky direction.

        :return: A three-dimensional :class:`numpy.ndarray`, where the first
                 dimension is phase, the second dimension is photon energy,
                 and the third dimension is sky direction (flattened from
                 two-dimensional sky coordinates to one dimension).
        """
        return self._images[12]

    @make_verbose('Imaging the star', 'Star imaged')
    def image(self,
              reimage = False,
              reuse_ray_map = True,
              energies = None,
              num_phases = None,
              phases = None,
              phases_in_cycles = False,
              sqrt_num_rays = 100,
              epsabs_ray = 1.0e-12,
              epsrel_ray = 1.0e-12,
              max_steps = 100000,
              init_step = 0.1,
              image_plane_radial_increment_power = 1.0 / 2.0,
              threads = 1,
              cache_intensities = False,
              cache_energy_indices = None,
              cache_phase_indices = None,
              single_precision_intensities = True,
              generate_sky_maps = False,
              sky_map_kwargs = None,
              animate_sky_maps = False,
              free_memory = True,
              atm_ext=None,
              animate_kwargs = None,
              cos_inclination = None,
              deactivate_verbosity = False,
              **kwargs):
        r""" Image the star as a function of phase and energy.

        :param bool reimage:
            (Re)image the star. If ``False``, but the spacetime configuration
            has been updated or the photosphere parameters have been updated,
            a warning will be generated. In principle, one might want to plot
            sky maps using cached imaging information, or animate sky maps
            using images on disk, so reimaging is not forced if (non-fixed)
            parameters have been changed.

        :param bool reuse_ray_map:
            Reuse a precomputed ray map from the stellar surface to the image
            plane. If the spacetime configuration has changed (non-fixed
            parameters have changed), a cached ray map will *not* be reused. If
            the spacetime configuration is unchanged, but resolution settings
            have changed for ray tracing, pass ``False`` to adhere to the new
            resolution settings.

        :param ndarray[n] energies:
            Energies in keV to evaluate incident specific intensities at.

        :param int num_phases:
            The number of phases spanning the unit interval (zero and unity
            inclusive) to image at.

        :param ndarray[m] phases:
            Phases in *radians* or *cycles* at which to evaluate incident
            specific intensities at. If not ``None``, takes precedence over
            :obj:`num_phases`. The units need to be specified with the
            :obj:`phases_in_cycles` keyword argument: if ``False``, give
            the phase array in *radians*.

        :param bool phases_in_cycles:
            Is the phase array, if not ``None``, in units of rotational cycles?

        :param int sqrt_num_rays:
            Square-root of the number of rays. This is the level of
            discretisation in both a radial coordinate and a polar coordinate
            on an elliptical image plane.

        .. note::

            When the spacetime is static or extremely close to being static in
            a numerical context, at the resolutions we are interested in, we
            need to mitigate problems with rays that graze the pole
            infinitesimally close to the polar axis. In the vicinity of the
            polar coordinate singularity the ODE system is stiff and the
            solution is unstable. The most straightforward way to mitigate this
            is to perform a fallback forward Euler step for a ray that passes
            exactly through the pole, and use that ray as an approximation for
            the grazing ray that started very nearby on the image plane.
            Internally, if a ray intersects the image plane at
            :math:`x`-coordinate that is numerically very close to, but not
            exactly, zero (which would mean alignment to the rotational axis),
            it is approximated by a ray that intersects :math:`x=0`.
            Image-plane interpolation of quantities (such as intensity) for
            the purpose of visualisation will then smooth out any such
            artefacts.

            Moreover, as an additional measure against artefacts in the sky
            maps in the vicinity of the rotational pole, rays are distributed
            accordingingly. For example, if we request :math:`n=400` rays per
            dimension, a maximal spacing of the rays from the rotational axis
            is achieved by rotating the *spokes* of rays (by up to
            :math:`\pm\pi/n`) so that no spoke is aligned (or anti-aligned)
            with the :math:`y`-direction.

        :param float epsabs_ray:
            Absolute error tolerance per ray to adhere to during numerical
            integration.

        :param float epsrel_ray:
            Relative error tolerance per ray to adhere to during numerical
            integration.

        :param int max_steps:
            Maximum number of steps to permit per ray before forced termination
            of integration.

        :param float init_step:
            The initial *suggested* step size at the image plane for the
            affine parameter for each ray.

        :param float image_plane_radial_increment_power:
            Controls the behaviour of the radial discretisation.
            Higher values towards unity result in linear spacing of rays with
            the radial coordinate. Lower values towards zero squeeze the rays
            towards the visible stellar limb, which is necessary for resolving
            images of extended radiating elements. Values above unity are not
            recommended, and would squeeze rays towards the image-plane origin,
            compromising resolution at the stellar limb.

        :param int threads:
            Number of OpenMP threads to spawn for parallel blocks of code.
            Parallel blocks include ray integration to generate a global ray
            map from image plane to surface; and image calculation at a
            sequence of rotational phases.

        :param float cache_intensities:
            Cache the photon specific intensity sky maps in memory, as a
            function of phase and energy? The type must be a float (greater than
            or equal to zero) or ``False``. The value represents the limiting
            size in GB that can be allocated for the intensity cache. Defaults
            to zero because this dominates memory consumption. You need to
            activate this option if you want to plot the sky maps (see below).
            To activate, supply a limit. A hard limit of 1 GB is imposed for
            safety. To override, use the secret :obj:`_OVERRIDE_MEM_LIM`
            keyword argument to supply a positive limit in GB.

        :param ndarray[m] cache_phase_indices:
            A one-dimensional :class:`numpy.ndarray` of ``dtype=numpy.int32``,
            specifying the phase-array indices to cache intensities at. This
            is useful to save memory when you want to plot specific intensity
            skymaps but also compute the specific flux at many more phases. If
            ``None``, intensities will be cached at all phases subject to
            memory constraints. Note that the order of the list matters for
            plotting order, so the indices should generally increase, as should
            the phases themselves. If plotting the pulse-profile and spectrum,
            then this is a case where many more phases are useful for the
            resolving specific flux pulse-profile than are needed to plot
            specific intensity skymaps and specific flux spectra at three
            representative phases.

        :param ndarray[m] cache_energy_indices:
            A one-dimensional :class:`numpy.ndarray` of ``dtype=numpy.int32``,
            specifying the energy-array indices to cache intensities at. This
            is useful to save memory when you want to plot specific intensity
            skymaps but also compute the specific flux at many more energies. If
            ``None``, intensities will be cached at all energies subject to
            memory constraints. Note that the order of the list matters for
            plotting order, so the indices should generally increase, as should
            the energies themselves. If plotting the pulse-profile and spectrum,
            then this is a case where many more energies are useful for the
            resolving specific flux spectrum than are needed to plot specific
            intensity skymaps and specific flux pulse-profiles at three
            representative energies.

        :param bool single_precision_intensities:
            Cache the intensities in single precision? In most use cases,
            double precision is simply unnecessary, and because memory
            consumption can be high, choosing single precision can reduce
            memory requirements by a factor of two. Note that this only applies
            to the caching of intensities, not the calculation of intensities,
            which is done safely in double precision; only the final caching
            operation is a demotion cast to single precision. The default
            is single precision caching. Option ignored if intensities are not
            cached.

        :param float cos_inclination:
            Image the star from a different viewing angle: the cosine of the
            observer inclination to use instead of the spacetime's
            ``cos_inclination`` parameter, for this call only (the model is not
            changed). ``None`` (default) uses the model's value. A cached ray
            map is only reused if it was traced at the same inclination.

        :param bool generate_sky_maps:
            Generate (specific) intensity sky maps at a sequence of phases, or
            by averaging over phase. Maps can be made at one more energies
            or energy intervals. The images will be written to disk and
            can be used as frames in an animated sequence.

        :param dict sky_map_kwargs:
            Dictionary of keyword arguments passed to
            :meth:`~Photosphere._generate_sky_maps`. Refer to the associated
            method docstring for available options.

        :param bool animate_sky_maps:
            Compile images from disk into an animated sequence.

        :param bool free_memory:
            Try to free the imaging information before animating a sequence of
            sky maps written to disk, to try to avoid high memory usage. For
            safety the default is to free the memory, so deactivate this at your
            own risk. If there are other non-weak references created to the
            underlying objects, the memory may fail to be freed. In the
            methods below, the aim is that the native garbage collection cleans
            up the references because they only exist in the method local scope
            (no closures or globals).

        .. note::

            Memory used for plotting the sky maps and loading the images from
            disk to animate a phase sequence might not be straightforwardly
            freed despite efforts to do so, because of non-weak references
            covertly held by the matplotlib module.

        :param str atm_ext:
            Used to determine which atmospheric extension to use.
            Options at the moment:
            "BB": Analytical blackbody
            "Num4D": Numerical atmosphere using 4D-interpolation from the provided
            atmosphere data
            "user": A user-provided extension which can be set up by replacing the contents of
            the file hot_user.pyx (and elsewhere_user.pyx if needed) and re-installing X-PSI
            (if not changed, "user" is the same as "BB").
            If ``None`` (default), the atmosphere of the hot regions is used
            (or of ``everywhere`` if there are no hot regions).
            A value that differs from that atmosphere raises
            :class:`ValueError`, so that the images and the ordinary pulse
            calculation use the same atmosphere. Emission from ``elsewhere``
            always uses the atmosphere of the ``elsewhere`` object.

        :param dict animate_kwargs:
            Dictionary of keyword arguments passed to
            :meth:`~Photosphere._animate`. Refer to the associated method
            docstring for available options.

        :param bool deactivate_verbosity:
            Deactivate the verbose output? Note that despite this keyword
            argument not appearing in the method signature, it is a valid
            switch.
        """
        # the only extra keyword is the cache-limit override; any other
        # (e.g. a misspelt option) would otherwise be ignored silently
        unknown = sorted(set(kwargs) - {'_OVERRIDE_MEM_LIM'})
        if unknown:
            raise TypeError('image() got unexpected keyword argument(s): %s.'
                            % ', '.join(unknown))

        atm_ext = _image_plane_atm_ext(self.photosphere, atm_ext)
        if atm_ext not in ('BB', 'Num4D', 'user'):
            raise TypeError('Got an unrecognised atm_ext argument. Note that the only allowed '
                            'atmosphere options are at the moment "BB", "Num4D", and "user".')
        (atmosphere_extension, atmosphere,
         elsewhere_extension, elsewhere_atmosphere) = _image_plane_atmospheres(
             self.photosphere, atm_ext,
             type(self).global_variables is PhotospherePlotter.global_variables)
        ref = self.photosphere._spacetime # geometry shortcut saves characters
        _DV = deactivate_verbosity

        _exc = ValueError('You need to cache intensity sky maps if you '
                          'want to plot them.')
        try:
            self.images
        except AttributeError:
            if not reimage:
                if generate_sky_maps:
                    raise _exc
                else:
                    yield ('Warning: star will not be reimaged... assuming '
                           'images exist on disk.')
        else:
            if not reimage and generate_sky_maps and self.images[-1] is None:
                raise _exc

        if phases is not None and not isinstance(phases, _np.ndarray):
            raise TypeError('Imaging phases must be in a 1D ndarray.')
        elif isinstance(phases, _np.ndarray):
            if phases_in_cycles:
                if phases[0] != 0.0 or phases[-1] != 1.0:
                    _warning('Phase array does not span the unit interval.')
                phases *= _2pi
        elif phases is None:
            if num_phases is None or not isinstance(num_phases, int):
                raise TypeError('Integer number of phases required.')
            phases = _np.linspace(0.0, 1.0, num_phases) * _2pi

        if not isinstance(energies, _np.ndarray):
            raise TypeError('Imaging energies must be in a 1D ndarray.')

        # the integrator needs contiguous double arrays (e.g. not phases[::4])
        energies = _np.ascontiguousarray(energies, dtype=_np.double)
        if isinstance(phases, _np.ndarray):
            phases = _np.ascontiguousarray(phases, dtype=_np.double)

        time_is_space = False
        if sky_map_kwargs is not None:
            time_is_space = sky_map_kwargs.get('time_is_space', False)

        if reimage:
            if generate_sky_maps and not cache_intensities:
                raise _exc

            if cache_intensities:
                _override_mem_lim = kwargs.get('_OVERRIDE_MEM_LIM', 1.0)
                if not isinstance(_override_mem_lim, float):
                    raise TypeError('Intensity cache limit override must be a '
                                    'float.')
                elif _override_mem_lim < 0.0:
                    raise ValueError('Intensity cache limit override must be '
                                     'positive or zero.')
                if not isinstance(cache_intensities, float):
                    raise TypeError('Intensity cache limit must be a float.')
                elif not 0.0 <= cache_intensities <= _override_mem_lim:
                    raise ValueError('Intensity cache limit must be positive '
                                     'and less than the safety limit, which '
                                     'in turn can be overridden as described '
                                     'in the method docstring.')

                if cache_energy_indices is None:
                    cache_energy_indices = _np.arange(len(energies),
                                                      dtype=_np.int32)
                elif not isinstance(cache_energy_indices, _np.ndarray):
                    raise TypeError('Energy indices for intensity caching '
                                    'must be supplied in a 1D numpy.ndarray.')
                elif cache_energy_indices.dtype != _np.int32:
                    raise TypeError('Energy indices for intensity caching '
                                    'must be integers.')
                elif time_is_space and len(cache_energy_indices) != len(energies):
                    raise TypeError('Sky maps must be cached at all energies.')

                if cache_phase_indices is None:
                    cache_phase_indices = _np.arange(len(phases),
                                                      dtype=_np.int32)
                elif not isinstance(cache_phase_indices, _np.ndarray):
                    raise TypeError('Phase indices for intensity caching '
                                    'must be supplied in a 1D numpy.ndarray.')
                elif cache_phase_indices.dtype != _np.int32:
                    raise TypeError('Phase indices for intensity caching '
                                    'must be integers.')
                elif not time_is_space and len(cache_phase_indices) != len(phases):
                    raise TypeError('Sky maps must be cached at all phases.')

                _req_size = 4.0 if single_precision_intensities else 8.0
                _req_size *= len(cache_phase_indices) * len(cache_energy_indices) # bytes
                _req_size *= sqrt_num_rays**2.0 # + 1.0 # origin ray negligible

                if _req_size/1.0e9 >= cache_intensities:
                    raise MemoryError('Too much memory would be required to '
                                      'cache the intensities at this '
                                      'resolution. Try decreasing the number '
                                      'of rays, energies, and/or phases, or '
                                      'override the cache size limit if '
                                      'safe.')
                cache_intensities = True
            else:
                cache_intensities = False

            if cos_inclination is None:
                inclination = ref.i
            else:
                if not -1.0 <= cos_inclination <= 1.0:
                    raise ValueError('cos_inclination must be in [-1, 1].')
                inclination = _m.acos(cos_inclination)
                yield ('Imaging at inclination %.4f rad (cos i = %.4f) instead '
                       'of the model value.' % (inclination, cos_inclination))

            try:
                self.images
            except AttributeError:
                if reuse_ray_map:
                    yield ('Warning: a ray map has not been cached... '
                           'tracing new ray set')
            else:
                # if spacetime configuration was updated, or the ray map was
                # traced from a different viewing angle
                if (ref.needs_update or not reuse_ray_map
                        or getattr(self, '_ray_map_inclination', None) != inclination):
                    # try to free up memory; CPython reference counting means
                    # this should have immediate effect
                    del self.images
                else:
                    # del self.images[0] # doesn't require much memory
                    del self.images[-1]  # requires far more memory

            try:
                _ray_map = tuple(self.images[1:])
                yield 'Cached ray set to be reused... commencing imaging'
            except AttributeError:
                _ray_map = None
                yield 'Commencing ray tracing and imaging'

            if ref.obl_surfgrav in ref.STAR_OBLATENESS_SURFGRAV_NO_SPIN_QUADRUPOLE:
                raise NotImplementedError(
                    f"Imaging is not available for the oblateness and "
                    f"surface-gravity relation '{ref.obl_surfgrav}', because "
                    f"its moment of inertia and quadrupole coefficient are "
                    f"not implemented yet.")

            _global_variables = self.global_variables
            images = _integrate(threads,
                                ref.r_s,
                                ref.R,
                                ref.Omega,
                                self.photosphere['mode_frequency'],
                                ref.zeta,
                                ref.epsilon,
                                ref.a, # spin parameter a = J/(Mc), in metres
                                ref.q, # quadrupole deviation kappa from Kerr (see Spacetime.q)
                                ref.d,
                                inclination,
                                sqrt_num_rays,
                                epsabs_ray,
                                epsrel_ray,
                                max_steps,
                                init_step,
                                image_plane_radial_increment_power,
                                _global_variables,
                                energies,
                                phases,
                                cache_intensities,
                                cache_energy_indices,
                                cache_phase_indices,
                                single_precision_intensities,
                                ref.obl_surfgrav_ind,
                                _ray_map,
                                self.global_to_local_file,
                                atmosphere,
                                atmosphere_extension,
                                elsewhere_atmosphere,
                                elsewhere_extension)

            if images[0] == 1:
                raise Exception('A numerical error arose during imaging '
                                'computation... terminating simulation.')
            elif _ray_map is not None: # only recalculated info is returned
                # tuple elements:
                #   energy-phase resolved signal (2D array)
                #   energy-phase resolved specific intensity sky maps (3D array)
                # the last element is None if intensities not cached
                # transpose so signal phase increments along columns
                self.images[0] = images[1].T
                self.images.append(images[2])
            else: # the ray map is also returned
                # tuple elements:
                #   energy-phase resolved signal (2D array)
                #   x coordinate on image plane (1D array)
                #   y coordinate on image plane (1D array)
                #   colatitude mapped to point (x,y) on image plane (1D array)
                #   azimuth mapped to point (x,y) on image plane (1D array)
                #   radial coord mapped to point (x,y) on image plane (1D array)
                #   phase lag
                #   redshift
                #   aberrated ray angle to local surface normal
                #   elliptical image-plane radial array
                #   elliptical image-plane semi-major axis
                #   elliptical image-plane semi-minor axis
                #   energy-phase resolved specific intensity sky maps (3D array)
                # the last element is None if intensities not cached
                # transpose so signal phase increments along columns
                self.images = [images[1].T] + list(images[2:])
                yield 'Ray tracing complete.'
                yield 'Ray set cached.'
            # what was imaged, for drawing the sky maps later
            self._ray_map_inclination = inclination
            self._imaged_global_variables = _np.array(_global_variables,
                                                      dtype=_np.double)
            if len(self._imaged_global_variables) == 16:
                # as in the integrator: no emission elsewhere
                self._imaged_global_variables = _np.append(
                    self._imaged_global_variables, -1.0)
            self._imaged_default_surface = (
                type(self).global_variables is PhotospherePlotter.global_variables
                and len(self._imaged_global_variables) == 17)
            self._imaged_phases = (_np.asarray(phases)[cache_phase_indices]
                                   if cache_intensities else None)
            self._imaged_energies = (_np.asarray(energies)[cache_energy_indices]
                                     if cache_intensities else None)

            if cache_intensities:
                yield 'Intensity caching complete.'
            else:
                if len(phases) > 1:
                    yield 'Phase-resolved specific flux integration complete.'
                else:
                    yield 'Specific flux integration complete.'

            # memoization
            self.photosphere._spacetime([param.value for param in self.photosphere._spacetime])

        if sky_map_kwargs is None: sky_map_kwargs = {}
        if animate_kwargs is None: animate_kwargs = {}

        if generate_sky_maps or animate_sky_maps:
            if cache_phase_indices is None:
                cache_phase_indices = _np.arange(len(phases),
                                                  dtype=_np.int32)
            if cache_energy_indices is None:
                cache_energy_indices = _np.arange(len(energies),
                                                  dtype=_np.int32)

            root_dir = sky_map_kwargs.pop('root_dir', './images')
            file_root = sky_map_kwargs.pop('file_root', 'skymap')
            file_root = _os.path.join(root_dir, file_root)

            phase_average = sky_map_kwargs.get('phase_average', False)
            if phase_average and time_is_space:
                raise ValueError('Cannot phase average sky maps when spatial '
                                 'dimensions are used to render time.')
            if phase_average and animate_sky_maps:
                raise ValueError('Phase averaged sky maps cannot be animated.')
            if phase_average:
                num_phases = len(cache_phase_indices)
                needed = _phase_average_min_phases(len(self.images[1]))
                if num_phases < needed:
                    yield ('Warning: a phase-averaged sky map from %i phases '
                           'may show the overlapping edges of the separate '
                           'hot-region images ("petals"); image at least %i '
                           'phases for this number of rays.'
                           % (num_phases, needed))

            bolometric = sky_map_kwargs.get('bolometric', False)
            if bolometric and not time_is_space:
                raise ValueError('Cannot energy-integrate sky maps when spatial '
                                 'dimensions are used to render energy.')
            if bolometric and animate_sky_maps:
                raise ValueError('Bolometric sky maps cannot be animated.')

        if generate_sky_maps:
            if not _os.path.isdir(root_dir):
                _os.mkdir(root_dir)
            elif _os.path.isfile(file_root + '_0.png'):
                yield ('\nWarning: at least one image file exists '
                      'in ``%s``.' % root_dir)
                yield ('Attempting to move image files to a subdirectory '
                      'of ``%s``.' % root_dir)
                try: # to archive the existing image files
                    from datetime import datetime
                    obj = datetime.now()
                    temp = '__datetime__%i.%i.%i__%i.%i.%i' % (obj.day,
                                                               obj.month,
                                                               obj.year,
                                                               obj.hour,
                                                               obj.minute,
                                                               obj.second)
                    temp = _os.path.join(root_dir, 'archived_%s' % temp)
                    _os.mkdir(temp)

                    image_files = _os.listdir(root_dir)

                    for image in image_files:
                        if '.png' in image:
                            _os.rename(_os.path.join(root_dir, image),
                                       _os.path.join(temp, image))
                except Exception as e:
                    raise Exception('Aborting: image files would be '
                                    'overwritten. %s' %  str(e))
                else:
                    yield 'Image files archived in subdirectory ``%s``.' % temp

            figsize, dpi, num_frames = self._generate_sky_maps(file_root,
                                               _phases = phases,
                                               _energies = energies,
                                               _c_idxs = cache_energy_indices,
                                               _c_pidxs = cache_phase_indices,
                                               _redraw = True,
                                               deactivate_verbosity = _DV,
                                               **sky_map_kwargs)
        elif animate_sky_maps:
            if reimage:
                raise ValueError('Star was reimaged but sky maps were not '
                                 'plotted... aborting animation.')

            figsize, dpi, num_frames = self._generate_sky_maps(file_root,
                                               _phases = phases,
                                               _energies = energies,
                                               _c_idxs = cache_energy_indices,
                                               _c_pidxs = cache_phase_indices,
                                               _redraw = False,
                                               deactivate_verbosity = _DV,
                                               **sky_map_kwargs)

        if animate_sky_maps:
            if not _os.path.isfile(file_root + '_0.png'):
                raise IOError('No images located for animation.')

            if num_frames is None and reimage:
                if not time_is_space:
                    num_frames = self.images[-1].shape[0]
                else:
                    num_frames = self.images[-1].shape[1]
            elif num_frames is None:
                if not time_is_space:
                    try:
                        num_frames = len(phases)
                    except TypeError:
                        raise TypeError('You need to declare the image phases '
                                        'in order to include all images from disk.')
                else:
                    try:
                        num_frames = len(energies)
                    except TypeError:
                        raise TypeError('You need to declare the image energies '
                                        'in order to include all images from disk.')
            if free_memory:
                try:
                    del self.images # try to free up memory
                except AttributeError:
                    pass

            self._animate(file_root, num_frames,
                          figsize, dpi,
                          deactivate_verbosity = _DV,
                          **animate_kwargs)

        yield None

    @make_verbose('Plotting intensity sky maps', 'Intensity sky maps plotted')
    def _generate_sky_maps(self,
                       _file_root,
                       _phases,
                       _energies,
                       _c_idxs,
                       _c_pidxs,
                       _redraw,
                       threads = 1,
                       with_pulse_profile_and_spectrum = False,
                       time_is_space = False,
                       panel_layout = None,
                       panel_indices = None,
                       cycles = 1,
                       phase_average = False,
                       bolometric = False,
                       energy_bounds = None,
                       phase_bounds = None,
                       num_levels = 100,
                       add_zero_intensity_level = True,
                       normalise_each_panel = True,
                       invert = False,
                       annotate_energies=False,
                       annotate_phases=False,
                       energy_annotation_format='[%.1f keV]',
                       phase_annotation_format='[%.1f cycles]',
                       annotate_location=(0.05,0.05),
                       colormap = None,
                       figsize = (10,10),
                       usetex = False,
                       fontsize_scale = 1.0,
                       tick_spacing = (0.2,1.0),
                       tick_length_scaling = 1.0,
                       dpi_scale = 1.0,
                       style = 'dark',
                       transparent = False,
                       colour_by = 'temperature',
                       log_intensity = True,
                       intensity_decades = 2.0,
                       show_grid = True,
                       grid_step = 15.0,
                       show_projection_2D = False,
                       temperature_range = None,
                       raster_resolution = None,
                       show_pulse_profile = False,
                       show_spectrum = False,
                       **kwargs):
        r""" Helper method for specific intensity sky map visualization.

        Uses Delaunay triangulation to create an irregular sky mesh and
        calculate photon (specific) intensity contours at a sequence of phases.

        Each figure generated contains a sequence of panels arranged in
        one or two spatial dimensions. Each panel is an intensity sky map,
        either at a particular energy or integrated over a finite energy
        interval. Panels cannot mix specific and integrated intensities. Only
        a some sequence of energy (intervals), in any order, can be identified
        as labelling panels in one or two spatial dimensions. Time (rotational
        phase), whilst it could be defined to label a sequence of panels, is
        only identified as a labelling a sequence of *figures*.

        Similarly, sequence of energies could be identified as a variable
        labelling a sequence of figures, but is not. Moreover, energy and time
        could label panels in to spatial dimensions, but such mixing is not
        permitted. Finally, variables controlling the source-receiver system
        could be identified as labels of panels and/or figures, but this
        is also not supported. More complicated rendering patterns may be
        supported in future versions, but for now can be achieved via
        custom extensions building off of the current functionality.

        :param str _file_root:
            Relative or absolute path to parent directory for images,
            extended with the root name for the image files. E.g., the
            default is ``./images/skymap``. You do not need to change this
            unless you wish to, and is otherwise reserved for internal use.
            You may supply a custom file path via keywords ``root_dir`` and
            ``file_root`` upon calling :meth:`~Photosphere.image`, which are
            concatenated appropriately.

        :param ndarray[n] _phases:
            The phases at which the star was imaged. This is handled
            internally, so do *not* pass a keyword argument. If phase averaging,
            the minimum and maximum phases must be zero and :math:`2\pi`
            radians (i.e., zero and one cycles).

        :param ndarray[n] _energies:
            The energies at which the star was imaged. This is handled
            internally, so do *not* pass a keyword argument.

        :param ndarray[n] _c_idxs:
            The energy indices for which the intensity maps were cached for
            memory-efficieny plotting. This is handled internally, so do *not*
            pass a keyword argument.

        :param ndarray[n] _c_pidxs:
            The energy indices for which the intensity maps were cached for
            memory-efficieny plotting. This is handled internally, so do *not*
            pass a keyword argument.

        :param bool _redraw:
            Redraw the sky maps? This is handled internally, so do *not* pass
            a keyword argument.

        :param int threads:
            Number of OpenMP threads to spawn.

        :param bool with_pulse_profile_and_spectrum:
            Add the pulse profile and the spectrum to each frame? (In the
            ``'dark'`` and ``'light'`` styles they can also be added on their
            own, with ``show_pulse_profile`` and ``show_spectrum``.) If
            deactivated (the default), each frame has only the sky-map
            panels. The following frame (default style; the surface
            temperature and the intensity at two energies) is an example:

        .. image:: _static/_skymap_plot.png

        :param bool with_pulse_profile_and_spectrum:
            If *activated*, each frame also shows the photon specific flux
            pulse profiles, each normalised to its maximum, with the current
            phase marked, at the energies of the intensity panels (selected
            with :obj:`panel_indices`; otherwise three energies spread over
            the imaged energies), and the photon specific flux spectrum at
            the current phase and averaged over phase. The following frame is
            an example:

        .. image:: _static/_skymap_with_pulse_profile_and_spectrum_plot.png

        :param bool with_pulse_profile_and_spectrum:
            In ``style='classic'``, the frames show intensity sky maps at
            exactly three energies (:obj:`panel_indices`) with their pulse
            profiles and the spectrum, and a subset of other keyword
            arguments are ignored: :obj:`energy_bounds`,
            :obj:`phase_average`, :obj:`panel_layout`, and :obj:`invert`.
            The classic panel layout is rigid (not customisable) in order to
            focus on the plot quality. If more energies were added, the
            information density in the plot-space might become too high without
            adding much more new information.

        :param bool time_is_space:
            Each image is at constant energy (or is a spectral trace up to
            that energy) instead of being at constant phase (or a pulse-profile
            trace up to that phase).

        :param tuple[int,int] panel_layout:
            Two elements: the number of rows and columns of panels. If ``None``,
            a layout is automatically determined based on the number of
            images to be plotted.

        :param iterable panel_indices:
            These ordered integers will be used to select intensity information
            by indexing the energy dimension of a 3D intensity array. If
            specific intensites are plotted, these integers should index
            a subset of energies at which the star was imaged. If intensities
            are plotted, these integers should index a subset of the energy
            intervals over which specific intensities are integrated. See
            the :obj:`energy_bounds` keyword argument. If the flux is
            calculated at more energies than specific intensities are cached
            at, then these integers need to index the
            :obj:`cache_energy_indices` array appropriately.

        :param int cycles:
            Nuber of cycles to generate images for. Only relevant if one cycle
            is different to the next in terms of the frame, e.g., most commonly
            if plotting the pulse-profile traces over more than one cycle. If
            frames separated by one cycle are identical, declare the number
            of cycles to the animator instead.

        :param bool phase_average:
            Average each sky map over one revolution (cycle) in phase?
            Note that the resulting image is incompatible with the currently
            supported animation mode. The average needs many phases: with
            too few, the separate images of each hot region show as
            overlapping "petals". Use at least about
            ``1 + pi * sqrt_num_rays / 2.5`` phases (about 250 for
            ``sqrt_num_rays = 200``); a warning is given for fewer. Small
            hot regions also need enough rays across them. The following
            image is an example:

        .. image:: _static/_skymap_phaseaveraged.png

        :param bool bolometric:
            Integrate each sky map over energy? Note that the resulting image
            is incompatible with the currently supported animation mode.

        :param iterable energy_bounds:
            A set of two-element containers. Each container has an ordered pair
            of energies which delimit an integration domain. Specific intensity
            is integrated along each sky direction, at each phase, between
            these energy bounds. The bounds must be between the minimum and
            maximum energies at which the star was imaged. If ``None``,
            specific intensity sky maps will be plotted (the default). This
            option is ignored if energy is defined as the time dimension,
            meaning the sky maps are animated with respect to energy.

        :param iterable phase_bounds:
            A set of two-element containers. Each container has an ordered pair
            of energies which delimit an integration domain. Specific intensity
            is integrated along each sky direction, at each phase, between
            these energy bounds. The bounds must be between the minimum and
            maximum energies at which the star was imaged. If ``None``,
            specific intensity sky maps will be plotted (the default). This
            option is ignored if phase is defined as the time dimension,
            meaning the sky maps are animated with respect to phase.

        .. note::

            To use this functionality, the specific intensities must have
            been cached at all energies the specific flux is calculated at.

        :param int num_levels:
            Number of contour levels in (specific) intensity, distributed
            between minimum finite, and maximum values per panel, or over all
            panels. See :obj:`normalise_each_panel` keyword argument.

        :param bool add_zero_intensity_level:
            Add a contour level at zero intensity such that the colormap
            minimum corresponds to zero intensity? If ``True`` (the default),
            then the background sky, where there is by definition zero model
            intensity, has the same colour only as the subset of the image of
            the surface that is not radiating in the model. The disadvantage of
            this choice is that the intensity structure of the image as a
            function of phase and sky direction is generally not as well-
            resolved by the colour and greyscale variation. In the limit
            that the minimum finite intensity of the image is far smaller than
            the maximum, then the intensity resolution by colour and greyscale
            values is highest. If ``False``, then the minimum colour is
            assigned to the minimum finite intensity as a function of phase
            and sky direction. This also maximally resolves the intensity by
            colour and greyscale values, which is useful for models wherein the
            surface radiation field is constructed, for instance, from
            uniform-temperature localised hot regions. However, in this case
            the background sky colour is undefined; the background sky colour
            is thus set to the minimum colour in the colormap, meaning that the
            fainest subset of the image over phase and sky direction merges
            with the background sky in terms of colour and greyscale values.

        :param bool normalise_each_panel:
            Normalise the contour colormap to each skymap panel uniquely, or
            globally over all panels? The former yields relative intensity
            as function of phase and sky direction for an energy or energy
            interval, whilst the latter offers more spectral information but
            emission in some panels may not be discernable.

        :param bool invert:
            Invert the greyscale to show bright pixels as dark on a white
            plot background. If a colormap is manually supplied, this just
            controls the plot background colour. Inversion is recommended
            for printed format, whilst a black background is more intuitive
            when in digital format.

        :param obj colormap:
            Usage dependent on other settings. If not plotting the pulse-profile
            and spectrum, then this is simply a (matplotlib) colormap object.
            Choose something appropriate and *accessible* for a non-negative
            scalar field (sky intensities). If plotting the pulse-profile and
            spectrum too, then :obj:`colormap` can be the string
            ``'RedGreyBlue'`` to invoke the default colour scheme which is reds
            for the lowest energy intensity skymap and pulse-profile; pure
            greyscale for the intermediate energy; and blues for the highest
            energy.  Alternatively, if :obj:`colormap` is simply ``None``, the
            default greyscale will be used for all energies, with all
            pulse-profiles in black. Lastly, you can supply a three-element
            list or tuple of colormap objects, ordered from lowest to highest
            energy; the pulse-profile line colours will be retrieved as the
            midpoint of the colormap. Note that the background sky colour will
            be set to the lowest colour in each colourmap.

        :param tuple(int,int) figsize:
            Classic style only. The figure size (width, height) in *inches*.
            If the dimensions are inconsistent with the aspect ratio suggested
            by the :obj:`panel_layout` settings, the height of the figure will
            be automatically rescaled to achieve congruence, meaning each panel
            is approximately square. The other styles size the figure from the
            panels; use :obj:`dpi_scale` to change the resolution.

        :param bool usetex:
            Use TeX backend for figure text.

        :param float fontsize_scale:
            Use this argument to scale the font size of figure text relative
            to the default font size that is automatically determined based
            on the approximate panel size, which is in turn based on the
            figure size and the panel layout.

        :param tuple[float,float] tick_spacing:
            A two-element container. The first element is the minor tick
            spacing, and the second is the major tick spacing, for both
            the :math:`x` and :math:`y` directions on the image plane. The
            units are both the maximum possible angular size of the image of the
            surface in an ambient Schwarzschild spacetime,
            :math:`R_{\\rm eq}/\\sqrt{1-r_{\\rm s}/R_{\\rm eq}}`.

        :param float tick_length_scaling:
            Use this argument to scale the axis tick lengths relative to the
            default lengths that are automatically determined based on the
            panel size.

        :param float dpi_scale:
            Use this argument to scale the dots per inch of the figure,
            relative to the default that is automatically determined based
            on the panel size.

        The following options select and control the sky-map style, in the
        look of the 2D projection tool (:mod:`xpsi.utilities.ProjectionToolFilled`).
        The colour map is any matplotlib colour map given as ``colormap``
        (default: inferno-based); ``panel_layout``, ``panel_indices``,
        ``energy_bounds``, ``phase_average``, ``time_is_space``, ``phase_bounds``,
        ``bolometric``, ``normalise_each_panel`` and
        ``with_pulse_profile_and_spectrum`` work as described above (the
        pulse-profile layout is not limited to three panels, and shows the
        photon specific flux before interstellar absorption and instrument
        response). Tick, annotation and font options other than
        ``fontsize_scale``, ``energy_annotation_format`` and
        ``phase_annotation_format`` apply to ``style='classic'`` only.

        :param str style:
            ``'dark'`` (default) or ``'light'``: filled maps on a dark or
            light background, with a lensed latitude/longitude grid that
            rotates with the star (light-travel delays included).
            ``'classic'``: greyscale contour maps of the intensity.

        :param bool transparent:
            Transparent figure background (``'dark'`` and ``'light'`` only).

        :param colour_by:
            ``'temperature'`` (default): the surface temperature, which needs
            the default surface radiation field (hot regions, see
            :func:`hot_region_global_variables`); ``'intensity'``: the observed
            photon specific intensity at each energy (or energy band) in
            ``panel_indices``; or a list of both, in which case the
            temperature panel comes first. Temperature colouring is not
            available for phase-averaged or phase-integrated maps.

        :param bool log_intensity:
            Logarithmic intensity scale (default), spanning
            ``intensity_decades`` decades below the maximum; otherwise linear.
            Intensities are normalised to their maximum over the imaged phases
            (per energy if ``normalise_each_panel``).

        :param float intensity_decades:
            Range of the logarithmic intensity scale in decades.

        :param bool show_grid:
            Draw the latitude/longitude grid.

        :param float grid_step:
            Grid spacing in degrees.

        :param bool show_projection_2D:
            Add a "Geometric" panel: the same star without light bending (an
            orthographic projection of a sphere, at the size it would have
            without gravity), coloured by temperature, for comparison.

        :param bool show_pulse_profile:
            Show the pulse profile(s) below the sky maps, with a marker at the
            frame's phase.

        :param bool show_spectrum:
            Show the spectrum at the frame's phase (and the phase average)
            below the sky maps. ``with_pulse_profile_and_spectrum=True`` is
            the same as setting both. The curves are for the energies of the
            intensity panels (or ``panel_indices``, if given), otherwise for
            three energies spread over those imaged; they are the photon
            specific flux before interstellar absorption and instrument
            response.

        Panels are chosen independently: for example
        ``colour_by='temperature', show_spectrum=True`` gives just the
        temperature map and the spectrum.

        :param tuple temperature_range:
            (min, max) of :math:`\log_{10}(T\,[\mathrm{K}])` for the colour
            scale; by default the hot-region temperatures, padded by 0.05 dex.

        :param int raster_resolution:
            Pixels per side used to draw each panel (default: from the panel
            size and dpi).

        """
        if style != 'classic':
            for _message in self._styled_sky_maps(
                    _file_root, _phases, _energies, _c_idxs, _c_pidxs, _redraw,
                    threads=threads,
                    with_pulse_profile_and_spectrum=with_pulse_profile_and_spectrum,
                    time_is_space=time_is_space, panel_layout=panel_layout,
                    panel_indices=panel_indices, phase_average=phase_average,
                    bolometric=bolometric, energy_bounds=energy_bounds,
                    phase_bounds=phase_bounds,
                    normalise_each_panel=normalise_each_panel,
                    energy_annotation_format=energy_annotation_format,
                    phase_annotation_format=phase_annotation_format,
                    colormap=colormap, usetex=usetex,
                    fontsize_scale=fontsize_scale, dpi_scale=dpi_scale,
                    style=style, transparent=transparent, colour_by=colour_by,
                    log_intensity=log_intensity,
                    intensity_decades=intensity_decades, show_grid=show_grid,
                    grid_step=grid_step, show_projection_2D=show_projection_2D,
                    temperature_range=temperature_range,
                    raster_resolution=raster_resolution,
                    show_pulse_profile=(show_pulse_profile
                                        or with_pulse_profile_and_spectrum),
                    show_spectrum=(show_spectrum
                                   or with_pulse_profile_and_spectrum)):
                yield _message
            return

        file_root = _file_root
        phases = _phases
        energies = _energies
        redraw = _redraw

        if with_pulse_profile_and_spectrum:
            if len(panel_indices) != 3:
                raise ValueError('Selected plot type designed for showcasing '
                                 'the specific photon intensity skymaps and '
                                 'their associated specific photon flux '
                                 'pulse-profiles or spectra specifically at '
                                 'at three energies or phases to avoid '
                                 'excessive information density.')
            panel_layout = (2,3)

            if not isinstance(cycles, int):
                raise TypeError('Declare the number of cycles with an integer.')
            elif cycles < 1:
                cycles = 1 # quietly ignore input
                if not time_is_space:
                    num_frames = len(phases)
                else:
                    num_frames = len(energies)
            elif cycles > 1:
                if not time_is_space:
                    num_frames = len(phases) + (cycles - 1) * (len(phases) - 1)
                else:
                    num_frames = len(energies)
        elif panel_layout is None:
            x = int(_m.ceil(_m.sqrt(len(panel_indices))))
            if x * (x - 1) >= len(panel_indices):
                panel_layout = (x, x - 1)
            else:
                panel_layout = (x, x)
            if not time_is_space:
                num_frames = len(phases)
            else:
                num_frames = len(energies)

        # try to improve the aspect ratio so that each panel is
        # approximately square
        width = panel_layout[1] + (panel_layout[1] - 1) * 0.2
        _hspace = 0.25 if with_pulse_profile_and_spectrum else 0.2
        height = panel_layout[0] + (panel_layout[0] - 1) * _hspace
        aspect_ratio = height/float(width)
        if aspect_ratio != 1.0:
            if _np.abs(figsize[1]/float(figsize[0]) - aspect_ratio)/aspect_ratio > 0.1:
               figsize = (figsize[0], figsize[0] * aspect_ratio)

        # calculate an appropriate dpi to resolve each panel adequately
        dpi = (max(panel_layout) / 2.0) * 150.0 * dpi_scale

        if redraw:
            rcParams['text.usetex'] = usetex

            try:
                iter(panel_indices)
            except TypeError:
                raise TypeError('Panel indices object must be iterable.')

            if _np.prod(panel_layout) < len(panel_indices):
                raise ValueError('There are too few panels for the requested '
                                 'number of intensity sky maps.')

            # some scaling for appropriate fontsize
            panel_size = max(figsize[1]/float(panel_layout[0]),
                             figsize[0]/float(panel_layout[1]))
            fontsize = (panel_size/5.0) * 14.0 * fontsize_scale
            rcParams['font.size'] = int(fontsize)

            tick_length = int((panel_size/5.0) * 8 * tick_length_scaling)

            # get coordinates of irregular set of points for triangulation
            X = self.images[1]
            Y = self.images[2]

            images = self.images[-1]
            if time_is_space: # transpose dimensions
                _images_ = _np.zeros((images.shape[1],
                                     images.shape[0],
                                     images.shape[-1]), dtype=_np.double)
                for i in range(images.shape[-1]):
                    _images_[:,:,i] = images[:,:,i].T

                images = _images_

            if with_pulse_profile_and_spectrum:
                if not time_is_space:
                    flux = self.images[0]
                else:
                    flux = self.images[0].T

            if not with_pulse_profile_and_spectrum and not time_is_space and energy_bounds:
                with verbose(True,
                         'Integrating specific intensity over energy intervals',
                         'Integrated specific intensity over energy intervals'):
                    for bounds in energy_bounds:
                        if bounds[0] > bounds[1]:
                            raise ValueError('Energy bounds in a tuple must be '
                                             'ordered.')
                        for bound in bounds:
                            if not energies[0] <= bound <= energies[-1]:
                                raise ValueError('Extrapolation would be required.')

                    if len(panel_indices) < len(energy_bounds):
                        yield 'Warning: fewer panels than energy intervals.'

                    integrated = _np.zeros((images.shape[0],
                                            len(energy_bounds),
                                            images.shape[2]), dtype=_np.double)

                    intensities = _np.zeros((images.shape[1],
                                             images.shape[2]), dtype=_np.double)

                    for i in range(images.shape[0]): # phases
                        intensities[...] = images[i,...] # sky directions

                        for k in range(len(energy_bounds)):
                            bounds = _np.log10( _np.array(energy_bounds[k]) )
                            _integrated = energy_integrator(threads,
                                                            intensities,
                                                            _np.log10(energies),
                                                            bounds)

                            integrated[i,k,:] = _integrated[0,:]

                    images = integrated
            elif not with_pulse_profile_and_spectrum and not time_is_space:
                if len(panel_indices) != len(_c_idxs):
                    yield ('Warning: number of panels not equal to number of '
                            'phases.')
            elif not with_pulse_profile_and_spectrum and time_is_space:
                if len(panel_indices) != len(_c_pidxs):
                    yield ('Warning: number of panels not equal to number of '
                           'phases.')

            if not with_pulse_profile_and_spectrum and not time_is_space and phase_average:
                with verbose(True,
                         'Averaging (specific) intensity over rotational phase',
                         'Averaged (specific) intensity over rotational phase'):
                    if phases[0] != 0.0 or phases[-1] != _2pi:
                        raise ValueError('Minimum and maximum phases at which '
                                         'star is imaged must be zero and unity '
                                         'if you are phase averaging.')

                    averaged = _np.zeros((1,
                                          images.shape[1],
                                          images.shape[2]), dtype = _np.double)

                    intensities = _np.zeros((images.shape[2],
                                             images.shape[0]), dtype = _np.double)

                    for i in range(images.shape[1]): # energies
                        for j in range(images.shape[2]): # sky directions
                            intensities[j,:] = images[:,i,j]

                        _averaged = phase_integrator(1.0, # exposure time
                                                     _np.array([0.0, 1.0]),
                                                     intensities,
                                                     phases / _2pi,
                                                     0.0) # phase shift

                        for j in range(images.shape[2]):
                            averaged[:,i,j] = _averaged[j,:]

                    images = averaged

            if not with_pulse_profile_and_spectrum and time_is_space and phase_bounds:
                with verbose(True,
                         'Integrating specific intensity over phase intervals',
                         'Integrated specific intensity over phase intervals'):
                    for bounds in phase_bounds:
                        if bounds[0] > bounds[1]:
                            raise ValueError('Phase bounds in a tuple must be '
                                             'ordered.')
                        for bound in bounds:
                            if not phases[0] <= bound <= phases[-1]:
                                raise ValueError('Extrapolation would be required.')

                    if len(panel_indices) < len(phase_bounds):
                        yield 'Warning: fewer panels than phase intervals.'

                    integrated = _np.zeros((images.shape[0],
                                            len(phase_bounds),
                                            images.shape[2]), dtype=_np.double)

                    intensities = _np.zeros((images.shape[2],
                                             images.shape[1]), dtype=_np.double)

                    for i in range(images.shape[0]): # energies
                        intensities[...] = images[i,...].T # sky directions

                        for k in range(len(phase_bounds)):
                            bounds = _np.array(phase_bounds[k])
                            _integrated = phase_integrator(1.0,
                                                           bounds,
                                                           intensities,
                                                           phases / _2pi,
                                                           0.0)

                            integrated[i,k,:] = _integrated[:,0]

                    images = integrated

            if not with_pulse_profile_and_spectrum and time_is_space and bolometric:
                with verbose(True,
                         'Integrating bolometric intensity',
                         'Averaged bolometric intensity'):
                    if phases[0] != 0.0 or phases[-1] != _2pi:
                        raise ValueError('Minimum and maximum phases at which '
                                         'star is imaged must be zero and unity '
                                         'if you are phase averaging.')

                    integrated = _np.zeros((images.shape[0],
                                            1,
                                            images.shape[2]), dtype = _np.double)

                    intensities = _np.zeros((images.shape[1],
                                             images.shape[2]), dtype = _np.double)

                    for i in range(images.shape[0]): # phases
                        for j in range(images.shape[2]): # sky directions
                            intensities[:,j] = images[i,:,j]

                        bounds = _np.log10( _np.array([energies[0], energies[-1]]) )
                        _integrated = energy_integrator(threads,
                                                        intensities,
                                                        _np.log10(energies),
                                                        bounds)

                        for j in range(images.shape[2]):
                            integrated[i,:,j] = _integrated[:,j]

                    images = integrated

            if normalise_each_panel:
                with verbose(True,
                             'Normalising each sky map panel separately',
                             'Normalised sky map panels separately'):
                    # normalise intensity for each individual panel
                    levels = []

                    if not time_is_space:
                        for j in range(images.shape[1]): # at each energy
                            # extreme intensities over the discrete set of
                            # image phases and sky directions
                            levels.append(_intensity_levels(images[:,j,:],
                                                            num_levels,
                                                            add_zero_intensity_level))
                    else:
                        for j in range(images.shape[0]): # at each energy
                            levels.append(_intensity_levels(images[j,:,:],
                                                            num_levels,
                                                            add_zero_intensity_level))
            else:
                with verbose(True,
                             'Normalising sky map panels globally',
                             'Normalised sky map panels globally'):
                    levels = _intensity_levels(images, num_levels,
                                               add_zero_intensity_level)

            # because of default tick formatting and a minus sign,
            # the left and bottom margins need to be different
            left = 0.09 * (fontsize/14.0)
            bottom = 0.11 * (fontsize/14.0)
            right = 0.975
            top = bottom + (right - left)

            ref = self.photosphere._spacetime

            fig = Figure(figsize = figsize)
            canvas = FigureCanvas(fig)

            if with_pulse_profile_and_spectrum:
                if not time_is_space and colormap == 'RedGreyBlue':
                    cmap = [cm.Reds_r, cm.Greys_r, cm.Blues_r]
                    _line_colors = [cm.Reds_r(0.25),
                                    cm.Greys_r(0.0),
                                    cm.Blues_r(0.25)]
                elif not isinstance(colormap, (list, tuple)):
                    cmap = [cm.Greys_r] * 3
                    _line_colors = [cm.Greys_r(0.0)] * 3
                else:
                    cmap = colormap
                    _line_colors = [cmap[j](0.5) for j in range(len(cmap))]

                gs = gridspec.GridSpec(panel_layout[0],
                                       panel_layout[1],
                                       left=left, right=right,
                                       bottom=bottom, top=top,
                                       wspace=0.2, hspace=_hspace)

                axes = [fig.add_subplot(gs[j]) for j in range(len(panel_indices))]
                pp_ax = fig.add_subplot(gs[len(panel_indices):-1])
                spec_ax = fig.add_subplot(gs[-1])

                line_styles = ['-', '--', '-.']
            else:
                cmap = colormap or (cm.Greys if invert else cm.Greys_r)
                gs = gridspec.GridSpec(panel_layout[0],
                                       panel_layout[1],
                                       left=left, right=right,
                                       bottom=bottom, top=top,
                                       wspace=0.2, hspace=_hspace)

                axes = [fig.add_subplot(gs[j]) for j in range(len(panel_indices))]

            if with_pulse_profile_and_spectrum:
                if not time_is_space: annotate_energies = True
                else: annotate_phases = True

            _I = 10
            for i in range(images.shape[0]):
                if phase_average:
                    yield 'Rendering phase-averaged images'
                elif bolometric:
                    yield 'Rendering bolometric images'
                elif i == 0 and images.shape[0] < 10:
                    yield 'Rendering images'
                elif i == 0 and images.shape[0] >= 10:
                    yield 'Rendering image numbers [%i, %i]'%(i+1, i+_I)
                elif i%_I == 0:
                    yield 'Rendering image numbers (%i, %i]'%(i, i+_I)

                for j, idx in enumerate(panel_indices):
                    ax = axes[j]
                    if with_pulse_profile_and_spectrum:
                        _cmap = cmap[j]
                    else:
                        _cmap = cmap
                    if (with_pulse_profile_and_spectrum or
                        _np.prod(panel_layout) - j - 1 < panel_layout[1]):
                        if ref.R < 1.5 * ref.r_s:
                            ax.set_xlabel(r'$(2x/(3\sqrt{3}r_{\rm s}))$')
                        else:
                            ax.set_xlabel(r'$(x/R_{\rm eq})\sqrt{1-r_{\rm s}/R_{\rm eq}}$')

                    if j % panel_layout[1] == 0:
                        if ref.R < 1.5 * ref.r_s:
                            ax.set_ylabel(r'$(2y/(3\sqrt{3}r_{\rm s}))$')
                        else:
                            ax.set_ylabel(r'$(y/R_{\rm eq})\sqrt{1-r_{\rm s}/R_{\rm eq}}$')

                    _veneer(tick_spacing, tick_spacing, ax,
                            length = tick_length)
                    if with_pulse_profile_and_spectrum:
                        ax.set_facecolor(_cmap(0.0))
                    else:
                        ax.set_facecolor('white' if invert else 'black')

                    if not time_is_space:
                        lvls = levels if isinstance(levels, _np.ndarray) else levels[idx]
                    else:
                        lvls = levels if isinstance(levels, _np.ndarray) else levels[i]

                    ax.tricontourf(X,
                                   Y,
                                   images[i,idx,:],
                                   cmap = _cmap,
                                   levels = lvls)

                    # correct the aspect ratio
                    x_view = ax.xaxis.get_view_interval()
                    diff = x_view[1] - x_view[0]
                    ax.xaxis.set_view_interval(x_view[0] - diff * 0.025,
                                               x_view[1] + diff * 0.025)
                    y_view = ax.yaxis.get_view_interval()
                    ax.yaxis.set_view_interval(y_view[1] - diff * 1.025,
                                               y_view[1] + diff * 0.025)

                    if not time_is_space and annotate_energies:
                        ax.text(annotate_location[0], annotate_location[1],
                           s=energy_annotation_format % energies[_c_idxs[idx]],
                           fontdict={'color': 'black' if invert else 'white'},
                           transform=ax.transAxes)

                    if time_is_space and annotate_phases:
                        ax.text(annotate_location[0], annotate_location[1],
                           s=phase_annotation_format % (phases[_c_pidxs[idx]]/_2pi),
                           fontdict={'color': 'black' if invert else 'white'},
                           transform=ax.transAxes)

                if with_pulse_profile_and_spectrum: # plot summaries
                    _upper_view_lim = _np.max(flux) * 100.0
                    _lower_view_lim = _np.min(flux)
                    _view_lim_diff = _np.log10(_upper_view_lim)
                    _view_lim_diff -= _np.log10(_lower_view_lim)
                    for j, idx in enumerate(panel_indices):
                        _idx = _c_idxs[idx]
                        _diff = _np.log10(flux[_idx,i])
                        _diff -= _np.log10(_lower_view_lim)
                        spec_ax.axvline(energies[_idx],
                                 0.0,
                                 _diff/_view_lim_diff,
                                 color=_line_colors[j],
                                 ls=line_styles[j], lw=1.0)

                    spec_ax.set_xscale('log')
                    spec_ax.set_yscale('log')
                    spec_ax.set_xlim(energies[0], energies[-1])
                    spec_ax.set_ylim(_lower_view_lim, _upper_view_lim)
                    _veneer(None, None, spec_ax, length = tick_length,
                            log=(True, True))
                    spec_ax.set_xlabel('Photon energy [keV]')

                    if not time_is_space:
                        spec_ax.plot(energies, flux[:,i], 'k-', lw=1.0)
                    else:
                        for j, idx in enumerate(panel_indices):
                            _idx = _c_pidxs[idx]
                            spec_ax.plot(energies, flux[_idx,:i],
                                         color=_line_colors[j],
                                         ls=line_styles[j], lw=1.0,
                                         label=phase_annotation_format % phases[_idx])

                    if not time_is_space:
                        for _cycle in range(cycles): # plot pulse-profiles
                            _ext_phases = []
                            for _i in range(_cycle):
                                _ext_phases += list(phases[1 if _i > 0  else 0:] + _i * _2pi)
                            _ext_phases += list(phases[1 if _cycle > 0 else 0:i+1] + _cycle * _2pi)
                            _ext_phases = _np.array(_ext_phases)
                            for j, idx in enumerate(panel_indices):
                                _idx = _c_idxs[idx]
                                _max = _np.max(flux[_idx,:])
                                _ext_flux = []
                                for _i in range(_cycle):
                                    _ext_flux += list(flux[_idx, 1 if _i > 0 else 0:])
                                _ext_flux += list(flux[_idx, 1 if _cycle > 0 else 0:i+1])
                                _ext_flux = _np.array(_ext_flux)
                                pp_ax.plot(_ext_phases/_2pi,
                                       _ext_flux/_max,
                                       color=_line_colors[j],
                                       ls=line_styles[j], lw=1.0,
                                       label=energy_annotation_format % energies[_idx])

                            pp_ax.set_xlim(0.0, float(cycles))
                            pp_ax.set_ylim(0.0,1.2)
                            _veneer((0.1,0.5), (0.05,0.2), pp_ax, length = tick_length)
                            pp_ax.legend(loc='upper center', ncol=3, mode='expand',
                                         handlelength=4.0,
                                         frameon=False, fancybox=False)
                            pp_ax.set_xlabel(r'Phase [$2\pi$ radians]')
                            pp_ax.set_ylabel(r'photons/cm$^2$/s/keV')

                            fig.savefig(file_root + '_%i.png' % (len(_ext_phases) - 1),
                                        dpi=dpi)
                            pp_ax.clear()
                        spec_ax.clear()
                    else:
                        pp_ax.plot(phases/_2pi,
                                 flux[i,:]/_np.max(flux[i,:]), 'k-', lw=1.0)

                        pp_ax.set_xlim(0.0, 1.0)
                        pp_ax.set_ylim(0.0,1.2)
                        _veneer((0.1,0.5), (0.05,0.2), pp_ax, length = tick_length)
                        pp_ax.legend(loc='upper center', ncol=3, mode='expand',
                                     handlelength=4.0,
                                     frameon=False, fancybox=False)
                        pp_ax.set_xlabel(r'Phase [$2\pi$ radians]')
                        pp_ax.set_ylabel(r'photons/cm$^2$/s/keV')

                        fig.savefig(file_root + '_%i.png' % i, dpi=dpi)
                else:
                    fig.savefig(file_root + '_%i.png' % i, dpi=dpi)

                for ax in axes:
                    ax.clear()

            for ax in axes:
                ax.cla()
            plt.close(fig)

        yield figsize, dpi, num_frames

    def _styled_sky_maps(self, file_root, phases, energies, c_idxs, c_pidxs,
                         redraw, threads=1,
                         with_pulse_profile_and_spectrum=False,
                         time_is_space=False, panel_layout=None,
                         panel_indices=None, phase_average=False,
                         bolometric=False, energy_bounds=None,
                         phase_bounds=None, normalise_each_panel=True,
                         energy_annotation_format='[%.1f keV]',
                         phase_annotation_format='[%.1f cycles]',
                         colormap=None, usetex=False,
                         fontsize_scale=1.0, dpi_scale=1.0, style='dark',
                         transparent=False, colour_by='temperature',
                         log_intensity=True, intensity_decades=2.0,
                         show_grid=True, grid_step=15.0,
                         show_projection_2D=False, temperature_range=None,
                         raster_resolution=None, show_pulse_profile=False,
                         show_spectrum=False):
        """ Sky maps in the style of the 2D projection tool (generator; the
        last item yielded is ``(figsize, dpi, num_frames)``). See
        :meth:`_generate_sky_maps` for the arguments. """
        from xpsi.utilities.SkyMapRenderer import (SkyMapRenderer,
                                                   OrthographicRenderer,
                                                   surface_log_temperature,
                                                   temperature_norm,
                                                   figure_background,
                                                   style_colours,
                                                   INFERNO_DARK_CMAP)
        from matplotlib.colors import Normalize, LogNorm
        from matplotlib.cm import ScalarMappable

        st = style_colours(style)
        cmap = colormap if colormap is not None else INFERNO_DARK_CMAP
        if isinstance(cmap, str):
            cmap = plt.get_cmap(cmap)
        elif isinstance(cmap, (list, tuple)):
            cmap = cmap[0]

        kinds = [colour_by] if isinstance(colour_by, str) else list(colour_by)
        for kind in kinds:
            if kind not in ('temperature', 'intensity'):
                raise ValueError("colour_by must be 'temperature', 'intensity', "
                                 "or a list of these.")

        images = self.images[-1]
        if images is None:
            raise ValueError('You need to cache intensity sky maps in the image '
                             'function if you want to plot them.')
        images = _np.asarray(images, dtype=_np.double)
        if time_is_space:  # frames over energies, panels over phases
            images = _np.transpose(images, (1, 0, 2))

        # ---- panel intensities: energy bands, phase averaging, etc.
        phase_integrated = False  # panels/frames not at a single phase
        band_labels = None
        if not time_is_space and energy_bounds:
            images = _integrate_energy_bands(images, energies, energy_bounds,
                                             threads)
            band_labels = ['%.2f-%.2f keV' % tuple(b) for b in energy_bounds]
        if not time_is_space and phase_average:
            if phases[0] != 0.0 or phases[-1] != _2pi:
                raise ValueError('Minimum and maximum phases at which star is '
                                 'imaged must be zero and unity if you are '
                                 'phase averaging.')
            images = _average_over_phase(images, phases)
            phase_integrated = True
        if time_is_space and phase_bounds:
            images = _integrate_phase_intervals(images, phases, phase_bounds)
            phase_integrated = True
        if time_is_space and bolometric:
            images = _np.transpose(
                _integrate_energy_bands(_np.transpose(images, (1, 0, 2)),
                                        energies,
                                        [(energies[0], energies[-1])],
                                        threads), (1, 0, 2))

        panel_indices_given = panel_indices is not None
        if panel_indices is None:
            panel_indices = list(range(images.shape[1]))
        panel_indices = list(panel_indices)

        # ---- what can be drawn
        gv = getattr(self, '_imaged_global_variables', None)
        default_surface = getattr(self, '_imaged_default_surface', False)
        pattern = None
        if gv is not None and default_surface:
            pattern = lambda th, az: surface_log_temperature(th, az, gv)

        if 'temperature' in kinds and (pattern is None or phase_integrated):
            kinds.remove('temperature')
            if pattern is None:
                yield ('Warning: temperature colouring needs the default '
                       'surface radiation field (hot regions); colouring by '
                       'intensity instead.')
            else:
                yield ('Warning: temperature colouring is not meaningful for '
                       'phase-averaged or phase-integrated sky maps; colouring '
                       'by intensity instead.')
            if 'intensity' not in kinds:
                kinds.append('intensity')
        if show_projection_2D and (pattern is None or time_is_space
                                   or phase_integrated):
            show_projection_2D = False
            yield ('Warning: the 2D projection panel needs the default surface '
                   'radiation field and a single phase per frame; omitted.')

        def frame_phase(i, idx):
            if phase_integrated:
                return 0.0
            return phases[c_pidxs[idx]] if time_is_space else phases[c_pidxs[i]]

        def intensity_title(i, idx):
            if time_is_space:
                return (phase_annotation_format % (phases[c_pidxs[idx]] / _2pi)
                        if not phase_integrated else
                        'Phases %.2f-%.2f' % tuple(phase_bounds[idx]))
            if band_labels is not None:
                return band_labels[idx]
            return energy_annotation_format % energies[c_idxs[idx]]

        # panels: (kind, index into the panel axis of images)
        panels = []
        if time_is_space:
            for idx in panel_indices:
                for kind in kinds:
                    panels.append((kind, idx))
        else:
            if 'temperature' in kinds:
                panels.append(('temperature', None))
            if 'intensity' in kinds:
                panels.extend(('intensity', idx) for idx in panel_indices)
        if show_projection_2D:
            panels.append(('projection', None))

        num_frames = images.shape[0]

        # ---- layout (inches)
        n = len(panels)
        if panel_layout is None:
            ncol = min(n, 4)
            nrow = int(_m.ceil(n / float(ncol)))
        else:
            nrow, ncol = panel_layout
            if nrow * ncol < n:
                raise ValueError('There are too few panels for the requested '
                                 'number of sky maps.')
        panel_in = 4.0
        pad_in = 0.25 * panel_in
        title_in = 0.95
        cbar_kinds = []
        if any(k in ('temperature', 'projection') for k, _ in panels):
            cbar_kinds.append('temperature')
        if any(k == 'intensity' for k, _ in panels):
            cbar_kinds.append('intensity')
        # the temperature colour bar sits left of the panels (next to the
        # temperature map), the intensity colour bar on the right
        left_cb_in = 1.1 if 'temperature' in cbar_kinds else 0.0
        right_cb_in = 0.95 if 'intensity' in cbar_kinds else 0.0
        summaries = [name for name, on in (('pulse_profile', show_pulse_profile),
                                           ('spectrum', show_spectrum)) if on]
        pp_in = 0.75 * panel_in if summaries else 0.0
        content_width = (left_cb_in + ncol * panel_in + (ncol - 1) * pad_in * 0.4
                         + right_cb_in + 0.4)
        # the pulse profile and spectrum need some width; centre the sky maps
        width = max(content_width, {0: 0.0, 1: 7.0, 2: 10.0}[len(summaries)])
        x_left = 0.2 + left_cb_in + 0.5 * (width - content_width)
        height = (title_in + nrow * panel_in + (nrow - 1) * pad_in
                  + (pp_in + pad_in if pp_in else 0.0) + 0.3)
        figsize = (width, height)
        dpi = 100.0 * dpi_scale

        if not redraw:
            yield figsize, dpi, num_frames
            return

        rcParams['text.usetex'] = usetex
        rcParams['font.size'] = 11.0 * fontsize_scale * panel_in / 4.0

        # ---- renderers and colour scales
        X, Y = self.images[1], self.images[2]
        if raster_resolution is None:
            raster_resolution = int(min(max(panel_in * dpi, 300), 1200))
        renderer = SkyMapRenderer(X, Y, self.images[3], self.images[4],
                                  self.images[6], self.images[5],
                                  resolution=raster_resolution)
        ortho = None
        if show_projection_2D:
            ref = self.photosphere._spacetime
            radius = (_np.sqrt(1.0 - ref.r_s / ref.R) if ref.R > 1.5 * ref.r_s
                      else ref.R / (_np.sqrt(3.0) * 1.5 * ref.r_s))
            ortho = OrthographicRenderer(getattr(self, '_ray_map_inclination',
                                                 ref.i),
                                         radius, renderer.L,
                                         resolution=raster_resolution)

        T_norm = (Normalize(*temperature_range) if temperature_range is not None
                  else (temperature_norm(gv) if gv is not None else None))
        I_norm = (LogNorm(10.0 ** (-float(intensity_decades)), 1.0)
                  if log_intensity else Normalize(0.0, 1.0))

        def intensity_scale(i, idx):
            if not normalise_each_panel:
                return _np.max(images)
            if time_is_space:  # per energy (frame), over phases
                return _np.max(images[i])
            return _np.max(images[:, idx, :])  # per energy, over phases

        # ---- figure
        fig = Figure(figsize=figsize)
        FigureCanvas(fig)
        figure_background(fig, style, transparent)

        def box(x_in, y_in, w_in, h_in):
            return [x_in / width, y_in / height, w_in / width, h_in / height]

        y_top = height - title_in
        axes = []
        for k in range(n):
            r, c = divmod(k, ncol)
            x0 = x_left + c * (panel_in + pad_in * 0.4)
            y0 = y_top - (r + 1) * panel_in - r * pad_in
            axes.append(fig.add_axes(box(x0, y0, panel_in, panel_in)))
        x_cb = x_left + ncol * panel_in + (ncol - 1) * pad_in * 0.4 + 0.25
        y_cb0 = y_top - nrow * panel_in - (nrow - 1) * pad_in
        h_cb = nrow * panel_in + (nrow - 1) * pad_in
        for ckind in cbar_kinds:
            if ckind == 'temperature':
                _add_colour_bar(fig, box(x_left - 0.4, y_cb0 + 0.15 * h_cb, 0.13,
                                         0.7 * h_cb), T_norm, cmap,
                                r'$\log_{10}(T\;[\mathrm{K}])$', st, side='left')
            else:
                _add_colour_bar(fig, box(x_cb, y_cb0 + 0.15 * h_cb, 0.13,
                                         0.7 * h_cb), I_norm, cmap,
                                'Intensity / max' + (' (per energy)'
                                                     if normalise_each_panel
                                                     else ''), st)

        pp_ax = spec_ax = None
        if summaries:
            flux = _np.asarray(self.images[0], dtype=_np.double)  # E x phase
            y_pp, h_pp = 0.55, pp_in - 0.35
            if len(summaries) == 2:
                w_pp = 0.62 * (width - 0.6)
                pp_ax = fig.add_axes(box(0.75, y_pp, w_pp - 0.55, h_pp))
                spec_ax = fig.add_axes(box(0.75 + w_pp + 0.45, y_pp,
                                           width - w_pp - 1.6, h_pp))
            else:
                ax1 = fig.add_axes(box(0.9, y_pp, width - 1.3, h_pp))
                if summaries[0] == 'pulse_profile':
                    pp_ax = ax1
                else:
                    spec_ax = ax1
            line_colors = ['#ffb000', '#fe6100', '#dc267f', '#785ef0',
                           '#648fff', '#a0d468']
            # energies of the pulse profiles (and markers on the spectrum):
            # those of the intensity panels or the given panel_indices,
            # otherwise three spread over all imaged energies (the flux is
            # computed at every energy, even if intensities are cached at
            # only some)
            curve_idx = []
            if not time_is_space and band_labels is None and (
                    'intensity' in kinds or panel_indices_given):
                curve_idx = [c_idxs[idx] for idx in panel_indices]
            if not time_is_space and not curve_idx:
                n_E = flux.shape[0]
                curve_idx = sorted(set([0, n_E // 2, n_E - 1]))

        # ---- frames
        for i in range(num_frames):
            if i == 0:
                yield 'Rendering %i frame%s' % (num_frames,
                                                's' if num_frames > 1 else '')
            for ax in axes:
                ax.clear()
            for ax, (kind, idx) in zip(axes, panels):
                p = frame_phase(i, idx if idx is not None else 0)
                if kind == 'temperature':
                    T = renderer.temperature_raster(p, pattern)
                    renderer.draw(ax, T_norm, cmap, raster_values=T, phase=p,
                                  style=style, show_grid=show_grid,
                                  grid_step=grid_step,
                                  title='Surface temperature'
                                  + (' ' + intensity_title(i, idx)
                                     if time_is_space else ''))
                elif kind == 'intensity':
                    scale = intensity_scale(i, idx)
                    vals = images[i, idx, :] / scale if scale > 0.0 else images[i, idx, :]
                    renderer.draw(ax, I_norm, cmap, values=vals, phase=p,
                                  pattern=pattern if not phase_integrated else None,
                                  style=style, show_grid=show_grid,
                                  show_longitudes=not phase_integrated,
                                  grid_step=grid_step,
                                  title='Intensity ' + intensity_title(i, idx))
                else:
                    ortho.draw(ax, T_norm, cmap, phase=p, pattern=pattern,
                               style=style, show_grid=show_grid,
                               grid_step=grid_step,
                               title='Geometric')

            if time_is_space:
                label = ('Bolometric' if bolometric else
                         energy_annotation_format % energies[c_idxs[i]])
            elif phase_integrated:
                label = 'Phase-averaged'
            else:
                label = 'Phase %.3f cycles' % (phases[c_pidxs[i]] / _2pi)
            if getattr(self, '_ray_map_inclination', None) is not None:
                label += r'    $i = %.1f^\circ$' % _np.degrees(
                                                   self._ray_map_inclination)
            for t in list(fig.texts):
                t.remove()
            fig.text(0.5, 1.0 - 0.28 / height, label, color=st['text'],
                     ha='center', va='center', fontsize=rcParams['font.size'] * 1.2)

            if summaries:
                _draw_summaries(pp_ax, spec_ax, flux, energies, phases,
                                curve_idx, i, time_is_space, line_colors, st,
                                energy_annotation_format,
                                phase_integrated=phase_integrated)

            fig.savefig(file_root + '_%i.png' % i, dpi=dpi,
                        facecolor=fig.get_facecolor(), transparent=transparent)

        plt.close(fig)
        yield figsize, dpi, num_frames

    @staticmethod
    @make_verbose('Animating intensity sky maps', 'Intensity sky maps animated')
    def _animate(_file_root, _num_frames, _figsize, _dpi,
                 cycles = 1, fps = None, seconds_per_cycle = 4.0, **kwargs):
        """ Helper method to animate the intensity sky maps.

        :param str _file_root:
            Reserved for internal use.

        :param int _num_frames:
            Reserved for internal use.

        :param int _figsize:
            Reserved for internal use.

        :param int _dpi:
            Reserved for internal use.

        :param int cycles:
            Number of explicit cycles to generate frames for. The frames from
            the principal cycle are reused, so the images are periodic in
            their phase evolution. There is no delay between cycles in this
            type of repitition.

        :param int fps:
            Frames per second. If ``None`` (default), it is set so that one
            rotation (assuming images have been computed for a complete cycle)
            takes ``seconds_per_cycle`` seconds.

        :param float seconds_per_cycle:
            Duration of one rotation in the movie when ``fps`` is ``None``
            (default 4 seconds).

        :param bool repeat:
            Inform *ffmpeg* to enter a loop when video play back commences.
            Deprecated.

        :param repeat_delay:
            Delay between repeats in milliseconds. Deprecated.

        :param str ffmpeg_path:
            Absolute path to *ffmpeg* executable. If ``None``, defaults
            to matplotlib rcParams settings, but no guarantee that the package
            will be found even if installed on system. Deprecated.

        """
        file_root = _file_root
        num_frames = _num_frames
        figsize = _figsize
        dpi = _dpi

        # dark backing, so that transparent frames do not end up on white
        fig = plt.figure(figsize = figsize,
                         facecolor = kwargs.get('facecolor', 'black'))
        ax = plt.subplot(111)
        plt.axis('off')
        fig.subplots_adjust(left=0, bottom=0, right=1, top=1,
                            wspace=None, hspace=None)

        # animation code based on:
        # http://jakevdp.github.io/blog/2012/08/18/matplotlib-animation-tutorial/
        filename = file_root + '_0.png'
        img = mgimg.imread(filename)
        imgplot = ax.imshow(img, aspect='auto')

        cycles = int(cycles)

        if cycles < 1:
            cycles = 1
        elif cycles > 1:
            num_frames += (cycles - 1) * (_num_frames - 1)

        class _context: # mutable nonlocal namespace in closure
            _cycle_idx = 0 # track cycle
            _j = -1        # track image index
            _last = -1

        def _update(i): # load phase-ordered set of images
            if _context._last == i:
                return imgplot,

            if _context._cycle_idx == 0 and i == _num_frames:
                _context._j = 1
                _context._cycle_idx = 1
            elif i == _num_frames + _context._cycle_idx * (_num_frames - 1):
                _context._j = 1
                _context._cycle_idx += 1
            else:
                _context._j += 1

            _context._last = i

            filename = file_root + '_%i.png' % _context._j
            img = mgimg.imread(filename)
            imgplot.set_data(img)
            return imgplot,

        ani = animation.FuncAnimation(fig, _update, frames=num_frames, blit=True)

        if fps is None: # one rotation (_num_frames - 1 steps) per seconds_per_cycle
            fps = max(1, int(round(max(_num_frames - 1, 1)
                                   / float(seconds_per_cycle))))

        # secret keyword argument; not clear whether should be exposed to user
        bitrate = kwargs.get('bitrate', -1) # default is let _mpl choose

        filename = file_root + '_animated.mp4'
        yield 'Writing to disk: %s' % filename
        ani.save(filename,
                 dpi = dpi, fps = fps, bitrate = bitrate,
                 )

        fig.clf() # this or ax.cla() needed to free memory
        plt.close(fig)

        yield None

    def _prepare_sky_map_data(self):
        """Extracting and preparing azimuth, photon intensities, and contour
        levels plotting sky maps.
        """
        # information for vertical lines mesh grid
        phi = _np.copy(self.images[4][...]) #  azimuth mapped to point (x,y) on image plane (1D array)

        for i in range(len(phi)):
        # rays that scatter have negative constant values <-100
        # for quantities such as the azimuth
            if phi[i] > -100.0:
                if phi[i] > _m.pi:
                    while phi[i] > _m.pi:
                        phi[i] -= 2.0 * _m.pi
                elif phi[i] < -_m.pi:
                    while phi[i] < -_m.pi:
                        phi[i] += 2.0 * _m.pi

        phi_lvls = _np.linspace(_np.min(phi[phi > -100.0]),
                        _np.max(phi[phi > -100.0]), 25)

        # photon intensities for hotspots
        if self.images[-1] is None:
            raise ValueError('You need to cache intensity sky maps in the image '
                        'function if you want to plot them.')
        intensity = self.images[-1][0,0,:]
        min_intensity = _np.min(intensity[intensity > 0.0])
        max_intensity = _np.max(intensity)
        intensity_lvls = _np.linspace(min_intensity,
                        max_intensity, 200)

        return phi, phi_lvls, intensity, intensity_lvls

    def plot_sky_map(self, phase_index=0, energy_index=0,
                     colour_by='temperature', style='dark', transparent=False,
                     colormap=None, log_intensity=True, intensity_decades=2.0,
                     show_grid=True, grid_step=15.0, show_projection_2D=False,
                     temperature_range=None, figsize=None, resolution=800,
                     energy_annotation_format='[%.1f keV]'):
        """ Plot a single sky map from the cached images.

        :param int phase_index: Index into the cached phases.
        :param int energy_index: Index into the cached energies (for
            intensity colouring).
        :param colour_by: ``'temperature'`` (default; the default surface
            radiation field only), ``'intensity'`` (observed photon specific
            intensity, normalised to its maximum over the cached phases), or a
            list of both.
        :param str style: ``'dark'`` (default), ``'light'``, or ``'classic'``
            for contours of the intensity at the first cached phase and
            energy, with an orange colour map.
        :param bool transparent: Transparent figure background.
        :param colormap: Any matplotlib colour map (default: inferno-based).
        :param bool log_intensity: Logarithmic intensity scale spanning
            ``intensity_decades`` decades (default), or linear.
        :param bool show_projection_2D: Add a "Geometric" panel: the same
            star without light bending, for comparison (temperature
            colouring).
        :param temperature_range: (min, max) of log10 T for the colour scale.
        :param tuple figsize: The figure is scaled to the width
            ``figsize[0]`` [inches]; the height follows from the panels.
            Ignored for ``style='classic'``.
        :param str energy_annotation_format: Format of the energy [keV] in
            the title of the intensity panel, as for the movie frames.

        :returns: The figure.
        """
        if style == 'classic':
            return self._plot_sky_map_classic()

        from xpsi.utilities.SkyMapRenderer import (SkyMapRenderer,
                                                   OrthographicRenderer,
                                                   surface_log_temperature,
                                                   temperature_norm,
                                                   figure_background,
                                                   style_colours,
                                                   INFERNO_DARK_CMAP)
        from matplotlib.colors import Normalize, LogNorm
        from matplotlib.cm import ScalarMappable

        if self.images[-1] is None:
            raise ValueError('You need to cache intensity sky maps in the image '
                             'function if you want to plot them.')
        st = style_colours(style)
        cmap = colormap if colormap is not None else INFERNO_DARK_CMAP
        if isinstance(cmap, str):
            cmap = plt.get_cmap(cmap)
        kinds = [colour_by] if isinstance(colour_by, str) else list(colour_by)

        gv = getattr(self, '_imaged_global_variables', None)
        pattern = None
        if gv is not None and getattr(self, '_imaged_default_surface', False):
            pattern = lambda th, az: surface_log_temperature(th, az, gv)
        if pattern is None and 'temperature' in kinds:
            _warning('Temperature colouring needs the default surface '
                     'radiation field; colouring by intensity instead.')
            kinds = ['intensity']
        if pattern is None:
            show_projection_2D = False

        phases = getattr(self, '_imaged_phases', None)
        phase = 0.0 if phases is None else phases[phase_index]

        renderer = SkyMapRenderer(self.images[1], self.images[2],
                                  self.images[3], self.images[4],
                                  self.images[6], self.images[5],
                                  resolution=resolution)
        panels = list(kinds) + (['projection'] if show_projection_2D else [])
        n = len(panels)
        cbars = []
        if 'temperature' in panels or 'projection' in panels:
            cbars.append('temperature')
        if 'intensity' in panels:
            cbars.append('intensity')
        panel_in, top_in = 5.0, 0.6
        # temperature colour bar left of the panels, intensity on the right
        left_cb_in = 1.2 if 'temperature' in cbars else 0.0
        right_cb_in = 1.15 if 'intensity' in cbars else 0.0
        width = (0.2 + left_cb_in + n * panel_in + 0.15 * (n - 1)
                 + right_cb_in + 0.3)
        height = panel_in + top_in + 0.2
        if figsize is not None:
            scale = figsize[0] / width
            width, height = figsize[0], height * scale
            panel_in, top_in = panel_in * scale, top_in * scale
            left_cb_in, right_cb_in = left_cb_in * scale, right_cb_in * scale
        fig = plt.figure(figsize=(width, height))
        figure_background(fig, style, transparent)

        def box(x, y, w, h):
            return [x / width, y / height, w / width, h / height]

        x0 = 0.2 + left_cb_in
        axes = [fig.add_axes(box(x0 + k * (panel_in + 0.15), 0.2, panel_in,
                                 panel_in)) for k in range(n)]
        x_cb = x0 + n * panel_in + 0.15 * (n - 1) + 0.3

        T_norm = (Normalize(*temperature_range) if temperature_range is not None
                  else (temperature_norm(gv) if gv is not None else None))
        I_norm = (LogNorm(10.0 ** (-float(intensity_decades)), 1.0)
                  if log_intensity else Normalize(0.0, 1.0))
        cube = _np.asarray(self.images[-1], dtype=_np.double)

        for ax, kind in zip(axes, panels):
            if kind == 'temperature':
                renderer.draw(ax, T_norm, cmap,
                              raster_values=renderer.temperature_raster(phase,
                                                                        pattern),
                              phase=phase, style=style, show_grid=show_grid,
                              grid_step=grid_step, title='Surface temperature')
            elif kind == 'intensity':
                scale = _np.max(cube[:, energy_index, :])
                vals = cube[phase_index, energy_index, :] / scale
                cached_energies = getattr(self, '_imaged_energies', None)
                title = ('Intensity ' + energy_annotation_format
                         % cached_energies[energy_index]
                         if cached_energies is not None else 'Intensity')
                renderer.draw(ax, I_norm, cmap, values=vals, phase=phase,
                              pattern=pattern, style=style, show_grid=show_grid,
                              grid_step=grid_step, title=title)
            else:
                ref = self.photosphere._spacetime
                radius = (_np.sqrt(1.0 - ref.r_s / ref.R)
                          if ref.R > 1.5 * ref.r_s
                          else ref.R / (_np.sqrt(3.0) * 1.5 * ref.r_s))
                OrthographicRenderer(getattr(self, '_ray_map_inclination', ref.i),
                                     radius, renderer.L,
                                     resolution=resolution).draw(
                    ax, T_norm, cmap, phase=phase, pattern=pattern, style=style,
                    show_grid=show_grid, grid_step=grid_step,
                    title='Geometric')

        for ckind in cbars:
            if ckind == 'temperature':
                _add_colour_bar(fig, box(x0 - 0.45, 0.2 + 0.15 * panel_in, 0.15,
                                         0.7 * panel_in), T_norm, cmap,
                                r'$\log_{10}(T\;[\mathrm{K}])$', st, side='left')
            else:
                _add_colour_bar(fig, box(x_cb, 0.2 + 0.15 * panel_in, 0.15,
                                         0.7 * panel_in), I_norm, cmap,
                                'Intensity / max', st)
        return fig

    def _plot_sky_map_classic(self):
        """ Single sky map in the classic style: contours of the intensity
        at the first cached phase and energy, with an orange colour map. """

        phi, phi_lvls, intensity, intensity_lvls = self._prepare_sky_map_data()

        fig = plt.figure(figsize=(12,10))
        ax = plt.gca()

        # plot vertical lines of the mesh grid
        ax.tricontour(self.images[1], # x-coordinate on image plane (1D array)
                    self.images[2], # y-coordinate on image plane (1D array)
                    phi,
                    levels=phi_lvls,
                    linestyles='solid',
                    linewidths=0.5,
                    colors='#0a0f2c')

        # plot horizontal lines of the mesh grid
        ax.tricontour(self.images[1],
                    self.images[2],
                    self.images[3], # colatitude mapped to point (x,y) on image plane (1D array)
                    levels=_np.linspace(0.1, _m.pi-0.1, 25),
                    colors='#0a0f2c',
                    linestyles='solid',
                    linewidths=0.5)

        # plot hotspots
        orange_to_red = LinearSegmentedColormap.from_list(
                "orange_red", ["darkorange", "#990000"]
        )

        hotspots = ax.tricontourf(self.images[1],
                    self.images[2],
                    intensity,
                    levels=intensity_lvls,
                    cmap=orange_to_red)

        # set background and axis appearance
        for spine in ax.spines.values():
            spine.set_edgecolor('white')
        ax.set_xlim([-1.025, 1.025])
        ax.set_ylim([-1.025, 1.025])
        ax.get_xaxis().set_visible(False)
        ax.get_yaxis().set_visible(False)

        # make shared normalized colorbar
        fractions = _np.linspace(0, 1, 6)
        ticks = intensity_lvls[0] + fractions * (intensity_lvls[-1] - intensity_lvls[0])
        cbar = fig.colorbar(hotspots, ticks=ticks)
        cbar.ax.set_yticklabels(['0','0.2', '0.4', '0.6', '0.8', '1'])
        return fig



def image_best_fit(likelihood, samples_path=None, point='maxL',
                   cos_inclination=None,
                   energies=None, phases=None, num_phases=65,
                   sqrt_num_rays=400, threads=1, atm_ext=None,
                   root_dir='./', file_root='best_fit',
                   sky_map=True, sky_map_phase=0.0, movie=True,
                   sky_map_kwargs=None, animate_kwargs=None,
                   projection_2D_model=None, projection_2D_kwargs=None,
                   image_kwargs=None,
                   verbose=True):
    r""" Images and movies of a model at its best-fit (or any) parameter vector.

    One call from a finished run to sky maps: read the point from the run's
    MultiNest summary file, set the model to it, ray-trace the star with
    :class:`PhotospherePlotter` and write a sky map figure and a movie.
    Optionally also the 2D projection tool's image and movie
    (:mod:`xpsi.utilities.ProjectionToolFilled`), for the same point.

    :param likelihood:
        The model, an instance of :class:`~.Likelihood.Likelihood` (as built
        by the run's model script).

    :param str samples_path:
        Path to the run's output files without the extension (as for
        :func:`xpsi.utilities.BackgroundTools.readSummary`), needed for
        ``point='maxL'`` or ``'MAP'``.

    :param point:
        ``'maxL'`` (default): the maximum-likelihood sample, from the
        MultiNest summary file (``<samples_path>summary.txt``) or, if there
        is none, from the samples file (``<samples_path>.txt``);
        ``'MAP'``: the maximum-posterior sample, from the summary file; or a
        parameter vector (in the order of ``likelihood.names``) or a
        dictionary of parameter values (by name; missing free parameters keep
        their current values).

    :param float cos_inclination:
        Image from a different viewing angle (the model is not changed); see
        :meth:`PhotospherePlotter.image`.

    :param energies:
        Energies [keV] at which to image (default: 20 logarithmically spaced
        from 0.3 to 3 keV, enough for energy bands and spectra). Intensity
        sky maps are cached at every energy only if intensity colouring is
        requested (memory: phases x energies x rays x 4 bytes, limit 1 GB by
        default); temperature maps need just one.

    :param phases:
        Rotational phases [radians] (default: ``num_phases`` from 0 to
        :math:`2\pi`).

    :param int sqrt_num_rays:
        Image-plane resolution (rays per side); 400 gives smooth images.

    :param int threads:
        Number of OpenMP threads for the ray tracing.

    :param str atm_ext:
        Atmosphere extension for imaging (``'BB'``, ``'Num4D'``, ``'user'``);
        by default that of the model's hot regions (or of ``everywhere``),
        as in :meth:`PhotospherePlotter.image`. A numerical
        atmosphere must already be loaded in the photosphere (as in the
        model script).

    :param str root_dir:
        Directory for the output files (created if needed).

    :param str file_root:
        Root of the output file names.

    :param bool sky_map:
        Write a single sky map (:meth:`PhotospherePlotter.plot_sky_map`) to
        ``<root_dir>/<file_root>_sky_map.png``.

    :param float sky_map_phase:
        Rotational phase [cycles] of the single sky map (the nearest imaged
        phase is used).

    :param bool movie:
        Write the sky-map frames and movie
        (``<root_dir>/<file_root>_animated.mp4``; needs ffmpeg).

    :param dict sky_map_kwargs:
        Options for the sky maps and movie frames (see
        :meth:`PhotospherePlotter._generate_sky_maps`), e.g.
        ``dict(colour_by=['temperature', 'intensity'], show_spectrum=True)``.

    :param dict animate_kwargs:
        Options for the movie, e.g. ``dict(cycles=2, seconds_per_cycle=4)``.

    :param str projection_2D_model:
        Model string for the 2D projection tool (e.g. ``'ST'``, ``'PDT-U'``,
        or ``'Everywhere'``; emission elsewhere is included automatically);
        if given, its image (``<file_root>_2D.png``) and, with ``movie``, its
        movie (``<file_root>_2D.mp4``) are written as well.

    :param dict projection_2D_kwargs:
        Extra options for
        :func:`~xpsi.utilities.ProjectionToolFilled.plot_projection_filled`
        and :func:`~xpsi.utilities.ProjectionToolFilled.animate_projection_filled`
        (e.g. ``antiphase=True``).

    :param dict image_kwargs:
        Extra options for :meth:`PhotospherePlotter.image`.

    :returns: A dictionary with the ``plotter`` (for further plots, e.g.
        :meth:`PhotospherePlotter.plot_sky_map`), the parameter ``vector``
        used, its ``log_likelihood``, and the paths of the ``files`` written.

    Example::

        from xpsi.PhotospherePlotter import image_best_fit
        out = image_best_fit(likelihood, 'Outputs/run1', point='MAP',
                             threads=4, projection_2D_model='PDT-U',
                             sky_map_kwargs=dict(show_spectrum=True))
    """
    import os

    # ---- the parameter vector
    names = list(likelihood.names)
    if isinstance(point, str):
        if samples_path is None:
            raise ValueError("samples_path is needed for point='maxL' or "
                             "'MAP'.")
        if point.lower() in ('maxl', 'max_l', 'ml', 'best_fit', 'bestfit'):
            vector = _read_best_fit(samples_path, 'maxL', len(names))
        elif point.lower() in ('map', 'max_posterior'):
            vector = _read_best_fit(samples_path, 'MAP', len(names))
        else:
            raise ValueError("point must be 'maxL', 'MAP', a parameter "
                             "vector or a dictionary.")
    elif isinstance(point, dict):
        unknown = [k for k in point if k not in names]
        if unknown:
            raise KeyError('Unknown parameter(s): %s' % ', '.join(unknown))
        vector = [point.get(n, likelihood[n]) for n in names]
    else:
        vector = point
    vector = [float(v) for v in vector]
    if len(vector) != len(names):
        raise ValueError('The parameter vector has %i entries but the model '
                         'has %i free parameters.' % (len(vector), len(names)))

    log_likelihood = likelihood(vector, reinitialise=True)
    if verbose:
        print('Imaging at %s (log-likelihood %.6g):' % (
              point if isinstance(point, str) else 'the given point',
              log_likelihood))
        for n, v in zip(names, vector):
            print('    %s = %.6g' % (n, v))

    # ---- the photosphere and its atmosphere
    photosphere = likelihood.star.photospheres[0]
    atm_ext = _image_plane_atm_ext(photosphere, atm_ext)

    if energies is None:
        energies = _np.logspace(_np.log10(0.3), _np.log10(3.0), 20)
    if phases is None:
        phases = _np.linspace(0.0, 1.0, int(num_phases)) * _2pi

    if not os.path.isdir(root_dir):
        os.makedirs(root_dir)
    files = {}

    plotter = PhotospherePlotter(photosphere)
    sky_kw = dict(sky_map_kwargs or {})
    sky_kw.setdefault('file_root', file_root)
    sky_kw['root_dir'] = root_dir
    kw = dict(image_kwargs or {})
    kw.setdefault('deactivate_verbosity', not verbose)
    # keep the images after the movie if the single sky map is wanted too
    kw.setdefault('free_memory', not sky_map)
    # Intensity sky maps dominate memory (phases x energies x rays). Cache
    # them at every energy only if intensity maps are drawn; temperature maps
    # need just one (pulse profiles and spectra use the flux, which is
    # always computed at every energy).
    colour_by = sky_kw.get('colour_by', 'temperature')
    kinds = [colour_by] if isinstance(colour_by, str) else list(colour_by)
    needs_intensity = ('intensity' in kinds or sky_kw.get('energy_bounds')
                       or sky_kw.get('bolometric')
                       or sky_kw.get('time_is_space')
                       or sky_kw.get('phase_average')
                       or sky_kw.get('style') == 'classic')
    if not needs_intensity and 'cache_energy_indices' not in kw:
        kw['cache_energy_indices'] = _np.array([0], dtype=_np.int32)
    plotter.image(reimage=True, energies=energies, phases=phases,
                  sqrt_num_rays=sqrt_num_rays, threads=threads,
                  cache_intensities=kw.pop('cache_intensities', 1.0),
                  single_precision_intensities=kw.pop(
                      'single_precision_intensities', True),
                  atm_ext=atm_ext, cos_inclination=cos_inclination,
                  generate_sky_maps=movie, animate_sky_maps=movie,
                  sky_map_kwargs=dict(sky_kw) if movie else None,
                  animate_kwargs=dict(animate_kwargs or {}), **kw)
    if movie:
        files['movie'] = os.path.join(root_dir,
                                      sky_kw['file_root'] + '_animated.mp4')
        files['frames'] = os.path.join(root_dir,
                                       sky_kw['file_root'] + '_<i>.png')

    if sky_map:
        options = {k: v for k, v in sky_kw.items()
                   if k in ('colour_by', 'style', 'transparent', 'colormap',
                            'log_intensity', 'intensity_decades',
                            'show_grid', 'grid_step', 'show_projection_2D',
                            'temperature_range')}
        cyc = _np.asarray(phases, dtype=_np.double) / _2pi
        target = float(sky_map_phase) % 1.0
        distance = _np.abs(cyc - target)
        distance = _np.minimum(distance, 1.0 - distance)
        phase_index = int(_np.argmin(distance))
        fig = plotter.plot_sky_map(phase_index=phase_index, **options)
        files['sky_map'] = os.path.join(root_dir, file_root + '_sky_map.png')
        fig.savefig(files['sky_map'], dpi=150, facecolor=fig.get_facecolor(),
                    transparent=options.get('transparent', False))
        plt.close(fig)

    if projection_2D_model is not None:
        from xpsi.utilities import ProjectionToolFilled as _ptf
        # free parameters, plus each hot region's geometry (fixed or derived
        # values included) and the inclination
        params = {n: likelihood[n] for n in names}
        hot = photosphere.hot
        for region in ([] if hot is None else list(hot.objects)):
            prefix = getattr(region, 'prefix', None)
            for key in ('phase_shift', 'super_colatitude', 'super_radius',
                        'super_temperature', 'cede_colatitude', 'cede_radius',
                        'cede_azimuth', 'cede_temperature', 'omit_colatitude',
                        'omit_radius', 'omit_azimuth'):
                try:
                    value = float(region[key])
                except Exception:
                    continue
                if key == 'phase_shift' and region.is_antiphased:
                    # X-PSI rotates an antiphased region (primary or
                    # secondary) by half a cycle; the 2D tool's own
                    # antiphase option only applies to a secondary, so pass
                    # the rotated phase and switch that option off
                    value += 0.5
                params[prefix + '__' + key if prefix else key] = value
        # the rest of the surface (fixed values included)
        for surface, key in ((photosphere.elsewhere, 'elsewhere_temperature'),
                             (photosphere.everywhere, 'temperature')):
            if surface is not None:
                try:
                    params[key] = float(surface[key])
                except Exception:
                    pass
        params['cos_inclination'] = (
            _m.cos(plotter._ray_map_inclination) if cos_inclination is not None
            else float(likelihood.star.spacetime['cos_inclination']))
        p2 = dict(projection_2D_kwargs or {})
        p2['antiphase'] = False
        style = sky_kw.get('style', 'dark')
        if style == 'classic':
            style = 'dark'
        p2.setdefault('style', style)
        fig, ax = plt.subplots(figsize=(6.5, 6.5))
        _ptf.plot_projection_filled(params, projection_2D_model, 'I', ax=ax,
                                    **p2)
        files['projection_2D'] = os.path.join(root_dir, file_root + '_2D.png')
        fig.savefig(files['projection_2D'], dpi=150,
                    facecolor=fig.get_facecolor())
        plt.close(fig)
        if movie:
            files['projection_2D_movie'] = os.path.join(root_dir,
                                                        file_root + '_2D.mp4')
            seconds = float((animate_kwargs or {}).get('seconds_per_cycle',
                                                       4.0))
            p2.pop('POV', None)
            _ptf.animate_projection_filled(params, projection_2D_model,
                                           filename=files['projection_2D_movie'],
                                           n_frames=72,
                                           fps=max(1, int(round(72 / seconds))),
                                           **p2)

    if verbose:
        for k, v in files.items():
            print('Wrote %s: %s' % (k, v))
    return dict(plotter=plotter, vector=vector, log_likelihood=log_likelihood,
                files=files)


def _image_plane_atm_ext(photosphere, atm_ext=None):
    """ The atmosphere extension for imaging the hot regions, or
    ``everywhere`` if the photosphere has no hot regions.

    :param photosphere: An instance of :class:`~.Photosphere.Photosphere`.
    :param str atm_ext: ``"BB"``, ``"Num4D"``, ``"user"``, or ``None`` for
        the atmosphere of the hot regions (or of ``everywhere``).

    :returns: The extension, as a string.

    :raises ValueError: If :obj:`atm_ext` is ``None`` and the hot regions
        use different atmospheres or one that the image-plane code does not
        support, or if :obj:`atm_ext` differs from the atmosphere of the hot
        regions (or of ``everywhere``).
    """
    names = {1: 'BB', 2: 'Num4D', 5: 'user'}
    hot = getattr(photosphere, 'hot', None)
    regions = [] if hot is None else list(getattr(hot, 'objects', [hot]))
    codes = sorted({r.atm_ext for r in regions})
    if not codes:
        everywhere = getattr(photosphere, 'everywhere', None)
        if everywhere is None:
            return 'BB' if atm_ext is None else atm_ext
        model_atm = {1: 'BB', 2: 'Num4D', 3: 'user'}[everywhere.atm_ext]
        source = 'everywhere'
    else:
        if len(codes) > 1 or codes[0] not in names:
            if atm_ext is None:
                raise ValueError('The hot regions use an atmosphere that the '
                                 'image-plane code does not support, or '
                                 'different atmospheres; pass atm_ext '
                                 'explicitly.')
            return atm_ext
        model_atm = names[codes[0]]
        source = 'the hot regions'
    if atm_ext is None:
        return model_atm
    if atm_ext != model_atm:
        raise ValueError('atm_ext="%s" differs from the atmosphere of %s '
                         '("%s"). Leave atm_ext as None to use the atmosphere '
                         'of %s.' % (atm_ext, source, model_atm, source))
    return atm_ext



def _image_plane_atmospheres(photosphere, atm_ext, default_surface=True):
    """ Atmospheres for the image-plane integrator.

    :param photosphere: An instance of :class:`~.Photosphere.Photosphere`.
    :param str atm_ext: ``"BB"``, ``"Num4D"`` or ``"user"``, from
        :func:`_image_plane_atm_ext`.
    :param bool default_surface: Whether the global variables are those of
        the default surface radiation field module, which flags the points
        outside the hot regions so that they can use their own atmosphere.

    :returns: ``(hot_extension, hot_atmosphere, elsewhere_extension,
        elsewhere_atmosphere)``, the extension codes of
        ``surface_radiation_field.hot_wrapper`` and ``elsewhere_wrapper``
        (``elsewhere_extension`` 0: no separate elsewhere atmosphere).

    :raises ValueError: If a numerical atmosphere is needed but not loaded.
    """
    hot_codes = {'BB': 1, 'Num4D': 2, 'user': 5}
    else_codes = {'BB': 1, 'Num4D': 2, 'user': 3}
    hot_extension, hot_atmosphere = hot_codes[atm_ext], photosphere._hot_atmosphere
    elsewhere_extension, elsewhere_atmosphere = 0, None
    source = None
    if default_surface:
        if photosphere.hot is None and photosphere.everywhere is not None:
            # the whole surface is "elsewhere", with the everywhere atmosphere
            hot_extension, hot_atmosphere = 1, None
            elsewhere_extension = else_codes[atm_ext]
            elsewhere_atmosphere = photosphere._everywhere_atmosphere
            source = 'everywhere'
        elif photosphere.hot is not None and photosphere.elsewhere is not None:
            elsewhere_extension = photosphere.elsewhere.atm_ext
            elsewhere_atmosphere = photosphere._elsewhere_atmosphere
            source = 'elsewhere'
    elif photosphere.hot is None and photosphere.everywhere is not None:
        hot_atmosphere = photosphere._everywhere_atmosphere
    if elsewhere_extension == 2 and not elsewhere_atmosphere:
        raise ValueError('The numerical atmosphere of %s is not loaded: set '
                         'the photosphere\'s %s_atmosphere first.'
                         % (source, source))
    return (hot_extension, hot_atmosphere or None,
            elsewhere_extension, elsewhere_atmosphere or None)


def _read_best_fit(samples_path, point, num_params):
    """ The maximum-likelihood (``point='maxL'``) or maximum-posterior
    (``'MAP'``) parameter vector of a MultiNest run: from the summary file if
    there is one; otherwise, for the maximum likelihood, the sample with the
    largest likelihood in the samples file ``<samples_path>.txt`` (columns:
    weight, -2 ln(likelihood), then the parameters). """
    import os
    if os.path.isfile(samples_path + 'summary.txt'):
        best_fit, map_point = _read_multinest_summary(samples_path)
        return best_fit if point == 'maxL' else map_point
    if point == 'MAP':
        raise IOError("point='MAP' needs the run's summary file (%s), which "
                      "does not exist; use point='maxL' (read from the "
                      "samples file) or pass a parameter vector."
                      % (samples_path + 'summary.txt'))
    if not os.path.isfile(samples_path + '.txt'):
        raise IOError('Neither %s nor %s exists.'
                      % (samples_path + 'summary.txt', samples_path + '.txt'))
    samples = _np.atleast_2d(_np.loadtxt(samples_path + '.txt'))
    if samples.shape[1] < 2 + num_params:
        raise ValueError('The samples file has %i parameter columns but the '
                         'model has %i free parameters.'
                         % (samples.shape[1] - 2, num_params))
    return samples[_np.argmin(samples[:, 1]), 2:2 + num_params]


def _read_multinest_summary(samples_path):
    """ Maximum-likelihood and maximum-posterior parameter vectors from a
    MultiNest summary file (``<samples_path>summary.txt``; the first line is
    the whole run). Each line holds the means, standard deviations,
    maximum-likelihood and maximum-posterior values of the parameters, then
    two more columns. (As :func:`xpsi.utilities.BackgroundTools.readSummary`,
    without its extra dependencies.) """
    summary = _np.atleast_2d(_np.loadtxt(samples_path + 'summary.txt'))
    row = summary[0, :-2]
    n = len(row) // 4
    return row[2 * n:3 * n], row[3 * n:4 * n]


def _integrate_energy_bands(images, energies, energy_bounds, threads=1):
    """ Integrate sky-map intensities [frame, energy, ray] over energy bands
    (keV); returns [frame, band, ray]. """
    if len(energies) < 5:
        raise ValueError('Integrating sky maps over energy needs intensities '
                         'cached at five or more energies (the default '
                         'interpolant needs at least five points).')
    for bounds in energy_bounds:
        if bounds[0] > bounds[1]:
            raise ValueError('Energy bounds in a tuple must be ordered.')
        for bound in bounds:
            if not energies[0] <= bound <= energies[-1]:
                raise ValueError('Extrapolation would be required.')
    out = _np.zeros((images.shape[0], len(energy_bounds), images.shape[2]),
                    dtype=_np.double)
    log_E = _np.log10(energies)
    for i in range(images.shape[0]):
        intensities = _np.ascontiguousarray(images[i], dtype=_np.double)
        for k, bounds in enumerate(energy_bounds):
            out[i, k, :] = energy_integrator(threads, intensities, log_E,
                                             _np.log10(_np.array(bounds)))[0, :]
    return out


def _phase_average_min_phases(num_rays):
    """ Number of phases from which a phase-averaged sky map is smooth.

    Averaging over discrete phases superposes discrete images of each hot
    region, whose edges are shifted by up to the phase step times the stellar
    radius. The edges blend when that shift is at most about 2.5 times the
    spacing of the rays (about ``sqrt(num_rays)`` across the image), i.e. for
    at least ``1 + pi * sqrt(num_rays) / 2.5`` phases from 0 to 1 cycle: about
    250 for 200 x 200 rays. The edge shift does not depend on the size of the
    hot region (but a small hot region also needs enough rays across it). """
    return int(_np.ceil(1.0 + _np.pi * _np.sqrt(num_rays) / 2.5))


def _average_over_phase(images, phases):
    """ Average sky-map intensities [phase, energy, ray] over one rotation
    (phases in radians, from 0 to 2 pi); returns [1, energy, ray]. """
    if len(phases) < 5:
        raise ValueError('Integrating sky maps over phase needs intensities '
                         'cached at five or more phases (the default '
                         'interpolant needs at least five points).')
    out = _np.zeros((1,) + images.shape[1:], dtype=_np.double)
    for e in range(images.shape[1]):
        intensities = _np.ascontiguousarray(images[:, e, :].T, dtype=_np.double)
        out[0, e, :] = phase_integrator(1.0, _np.array([0.0, 1.0]), intensities,
                                        phases / _2pi, 0.0)[:, 0]
    return out


def _integrate_phase_intervals(images, phases, phase_bounds):
    """ Integrate sky-map intensities [energy, phase, ray] over phase intervals
    (radians); returns [energy, interval, ray]. """
    if len(phases) < 5:
        raise ValueError('Integrating sky maps over phase needs intensities '
                         'cached at five or more phases (the default '
                         'interpolant needs at least five points).')
    for bounds in phase_bounds:
        if bounds[0] > bounds[1]:
            raise ValueError('Phase bounds in a tuple must be ordered.')
        for bound in bounds:
            if not phases[0] <= bound <= phases[-1]:
                raise ValueError('Extrapolation would be required.')
    out = _np.zeros((images.shape[0], len(phase_bounds), images.shape[2]),
                    dtype=_np.double)
    for e in range(images.shape[0]):
        intensities = _np.ascontiguousarray(images[e].T, dtype=_np.double)
        for k, bounds in enumerate(phase_bounds):
            out[e, k, :] = phase_integrator(1.0, _np.array(bounds) / _2pi,
                                            intensities, phases / _2pi,
                                            0.0)[:, 0]
    return out


def _style_summary_axes(ax, st):
    ax.patch.set_alpha(0.0)
    for spine in ax.spines.values():
        spine.set_edgecolor(st['text'])
        spine.set_alpha(0.6)
    ax.tick_params(colors=st['text'], which='both')
    ax.xaxis.label.set_color(st['text'])
    ax.yaxis.label.set_color(st['text'])


def _draw_summaries(pp_ax, spec_ax, flux, energies, phases, curve_idx, i,
                    time_is_space, colors, st, energy_format,
                    phase_integrated=False):
    """ Pulse profile(s) and spectrum beside a styled sky-map frame.

    ``flux`` is the photon specific flux [energy, phase] (before interstellar
    absorption and instrument response). Not ``time_is_space``: pulse profiles
    at the energies ``curve_idx`` with a marker at the frame's phase ``i``, and
    the spectrum at that phase (solid) with the phase average (dashed).
    If ``phase_integrated`` (a phase-averaged frame), the whole pulse
    profiles without a marker and only the phase-averaged spectrum.
    ``time_is_space``: the pulse profile at the frame's energy and the
    phase-averaged spectrum with a marker at that energy.
    """
    from matplotlib.figure import Figure as _Figure
    # an off-screen stand-in for a panel that is not shown
    if pp_ax is None:
        pp_ax = _Figure().add_subplot(111)
    if spec_ax is None:
        spec_ax = _Figure().add_subplot(111)
    pp_ax.clear()
    spec_ax.clear()
    cyc = phases / _2pi
    mean_spectrum = _np.mean(flux[:, :-1] if cyc[-1] == 1.0 and cyc[0] == 0.0
                             else flux, axis=1)
    if not time_is_space:
        for j, e in enumerate(curve_idx):
            c = colors[j % len(colors)]
            prof = flux[e] / _np.max(flux[e])
            if phase_integrated:
                pp_ax.plot(cyc, prof, color=c, lw=1.6,
                           label=energy_format % energies[e])
            else:
                pp_ax.plot(cyc, prof, color=c, lw=1.0, alpha=0.35)
                pp_ax.plot(cyc[:i + 1], prof[:i + 1], color=c, lw=1.6,
                           label=energy_format % energies[e])
                pp_ax.plot(cyc[i], prof[i], 'o', color=c, ms=5)
            spec_ax.axvline(energies[e], color=c, lw=1.0, alpha=0.8)
        if phase_integrated:
            spec_ax.plot(energies, mean_spectrum, color=st['text'], lw=1.4,
                         label='Phase average')
        else:
            spec_ax.plot(energies, flux[:, i], color=st['text'], lw=1.4,
                         label='This phase')
            spec_ax.plot(energies, mean_spectrum, color=st['text'], lw=1.0,
                         ls='--', alpha=0.6, label='Phase average')
    else:
        e = i
        prof = flux[e] / _np.max(flux[e])
        pp_ax.plot(cyc, prof, color=colors[0], lw=1.6,
                   label=energy_format % energies[e])
        spec_ax.plot(energies, mean_spectrum, color=st['text'], lw=1.4,
                     label='Phase average')
        spec_ax.axvline(energies[e], color=colors[0], lw=1.0)
    pp_ax.set_xlim(0.0, 1.0)
    pp_ax.set_ylim(0.0, 1.15)
    pp_ax.set_xlabel('Phase [cycles]')
    pp_ax.set_ylabel('Flux / max')
    leg = pp_ax.legend(loc='lower center', ncol=max(1, len(curve_idx)),
                       frameon=False, fontsize='small')
    for t in leg.get_texts():
        t.set_color(st['text'])
    spec_ax.set_xscale('log')
    spec_ax.set_yscale('log')
    spec_ax.set_xlim(energies[0], energies[-1])
    positive = flux[flux > 0.0]
    if positive.size:
        spec_ax.set_ylim(_np.max(positive) * 1.0e-4, _np.max(positive) * 3.0)
    from matplotlib.ticker import FuncFormatter
    plain = FuncFormatter(lambda v, _: '%g' % v)
    spec_ax.xaxis.set_major_formatter(plain)
    spec_ax.xaxis.set_minor_formatter(FuncFormatter(lambda v, _: ''))
    spec_ax.set_xlabel('Energy [keV]')
    spec_ax.set_ylabel(r'Photons/cm$^2$/s/keV')
    leg = spec_ax.legend(loc='lower left', frameon=False, fontsize='small')
    for t in leg.get_texts():
        t.set_color(st['text'])
    _style_summary_axes(pp_ax, st)
    _style_summary_axes(spec_ax, st)


def _add_colour_bar(fig, rect, norm, cmap, label, st, side='right'):
    """ A colour bar in the sky-map style at ``rect`` (figure fraction), with
    its ticks and label on ``side`` ('left' or 'right'). """
    from matplotlib.cm import ScalarMappable
    cax = fig.add_axes(rect)
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    if side == 'left':
        cax.yaxis.set_ticks_position('left')
        cax.yaxis.set_label_position('left')
    cb.set_label(label, color=st['text'])
    cb.ax.tick_params(colors=st['text'], which='both')
    cb.outline.set_edgecolor(st['text'])
    return cb


def _intensity_levels(intensities, num_levels, add_zero_intensity_level):
    """ Contour levels for sky-map intensities: ``num_levels`` levels from the
    smallest positive to the largest intensity, optionally preceded by
    ``[0, 0.001 * min]`` so that zero intensity gets its own level.

    The extremes are converted to Python floats (double precision) first.
    With single-precision intensities (the default cache) and NumPy >= 2,
    ``0.001 * min`` would otherwise stay in single precision and can underflow
    to zero, giving the non-increasing levels ``[0, 0, ...]`` that matplotlib
    rejects. (NumPy 1 promoted ``0.001 * float32`` to double precision.)

    """
    MIN = float(_np.min(intensities[intensities > 0.0]))
    MAX = float(_np.max(intensities))
    levels = _np.linspace(MIN, MAX, num_levels)
    if add_zero_intensity_level:
        levels = _np.concatenate(([0.0, 0.001 * MIN], levels))
    return levels

def hot_region_global_variables(photosphere):
    r""" Global variables for imaging the hot regions (and elsewhere) of a
    photosphere.

    Builds the 17 numbers read by the surface radiation field module that X-PSI
    compiles by default (``xpsi/surface_radiation_field/local_variables.pyx``,
    which extends ``archive/local_variables/PDT_U.pyx`` with emission
    elsewhere), directly from the photosphere's :class:`~.HotRegion.HotRegion`
    objects and its :class:`~.Elsewhere.Elsewhere` object, so that no model
    string or antiphase flag is needed.

    That module describes a primary (``p``) and a secondary (``s``) hot region,
    each made of a superseding and a ceding circle, and the rest of the
    surface:

    ======  ======================================================
    index   meaning
    ======  ======================================================
    0-2     primary superseding circle: colatitude, azimuth, radius
    3-5     primary ceding circle: colatitude, azimuth, radius
    6-8     secondary superseding circle
    9-11    secondary ceding circle
    12, 13  primary superseding and ceding log10(T [K])
    14, 15  secondary superseding and ceding log10(T [K])
    16      elsewhere log10(T [K]); -1 if there is no ``elsewhere``
    ======  ======================================================

    Angles are in radians. A point inside a superseding circle emits at its
    temperature if that temperature is non-negative; a point inside a ceding
    circle but outside its superseding circle emits at the ceding temperature.
    Every other point, including the inside of an omission circle, emits at
    the elsewhere temperature if that is non-negative, with the atmosphere of
    the ``elsewhere`` object. This matches the ordinary pulse calculation,
    which subtracts the elsewhere emission only where a hot region emits.
    A circle of zero radius is empty.

    Mapping of the X-PSI hot-region types (the same conventions as
    :class:`~.HotRegion.HotRegion`; checked by comparing image-plane pulse
    profiles with the ordinary pulse calculation in
    ``xpsi/tests/test_skymap_global_variables.py``):

    * ``ST``: superseding circle only.
    * ``CDT``, ``EDT``, ``PDT`` (``cede=True``): superseding and ceding
      circles; the ceding centre is at azimuth
      :math:`2\pi\,\mathrm{phase\_shift} + \mathrm{cede\_azimuth}`.
    * ``CST``, ``EST``, ``PST`` (``omit=True``): the omission circle is put in
      the superseding slot with temperature :math:`-1`, so that it does not
      emit, and the emitting circle in the ceding slot. The omission centre is
      at azimuth :math:`2\pi\,\mathrm{phase\_shift}`, the emitting centre at
      :math:`2\pi\,\mathrm{phase\_shift} - \mathrm{omit\_azimuth}`.
    * An antiphased region (``is_antiphased=True``) is rotated by :math:`\pi`.

    Derived secondaries (e.g. ``ST-S`` or ``ST-Ua``) need no special
    treatment, since their parameters are evaluated from the region objects.

    :param photosphere: An instance of :class:`~.Photosphere.Photosphere` with
        one or two hot regions.

    :returns: An *ndarray[16]*.

    .. note::

        The prior of a model normally keeps the two hot regions apart. If they
        do overlap (for example, for a parameter vector chosen by hand), the
        image-plane code uses the secondary's temperature where they overlap,
        whereas the ordinary pulse calculation adds the signals of the two
        regions.

        An ``elsewhere`` object needs an ``elsewhere_temperature``
        parameter; a custom elsewhere radiation field is not supported at present.

    """
    regions = list(photosphere.hot.objects)
    if len(regions) > 2:
        raise NotImplementedError('The compiled image-plane surface radiation '
                                  'field supports at most two hot regions.')

    gv = _np.zeros(17)
    gv[16] = -1.0
    elsewhere = photosphere.elsewhere
    if elsewhere is not None:
        try:
            gv[16] = elsewhere['elsewhere_temperature']
        except KeyError:
            raise NotImplementedError('The elsewhere object has no '
                                      'elsewhere_temperature parameter: '
                                      'subclass PhotospherePlotter and provide '
                                      'global_variables for this model.')
    for k, region in enumerate(regions):
        try:
            T_super = region['super_temperature']
            T_cede = region['cede_temperature'] if region.cede else 0.0
        except KeyError:
            raise NotImplementedError('Hot region %d has no super_temperature '
                                      '(or cede_temperature) parameter: '
                                      'subclass PhotospherePlotter and provide '
                                      'global_variables for this model.' % k)

        phi0 = _2pi * region['phase_shift']
        if region.is_antiphased:
            phi0 += _pi

        b, t = 6 * k, 12 + 2 * k
        if region.cede:
            gv[b:b+3] = (region['super_colatitude'], phi0,
                         region['super_radius'])
            gv[b+3:b+6] = (region['cede_colatitude'],
                           phi0 + region['cede_azimuth'],
                           region['cede_radius'])
            gv[t], gv[t+1] = T_super, T_cede
        elif region.omit and region['omit_radius'] > 0.0:
            gv[b:b+3] = (region['omit_colatitude'], phi0,
                         region['omit_radius'])
            gv[b+3:b+6] = (region['super_colatitude'],
                           phi0 - region['omit_azimuth'],
                           region['super_radius'])
            gv[t], gv[t+1] = -1.0, T_super
        else:
            gv[b:b+3] = (region['super_colatitude'], phi0,
                         region['super_radius'])
            gv[t] = T_super
    return gv

def _veneer(x, y, axes, lw=1.0, length=8, log=(False, False)):
    """ Make the plots a little more aesthetically pleasing. """
    if x is not None:
        if x[1] is not None:
            axes.xaxis.set_major_locator(MultipleLocator(x[1]))
        if x[0] is not None:
            axes.xaxis.set_minor_locator(MultipleLocator(x[0]))
    elif not log[0]:
        axes.xaxis.set_major_locator(AutoLocator())
        axes.xaxis.set_minor_locator(AutoMinorLocator())

    if y is not None:
        if y[1] is not None:
            axes.yaxis.set_major_locator(MultipleLocator(y[1]))
        if y[0] is not None:
            axes.yaxis.set_minor_locator(MultipleLocator(y[0]))
    elif not log[1]:
        axes.yaxis.set_major_locator(AutoLocator())
        axes.yaxis.set_minor_locator(AutoMinorLocator())

    axes.tick_params(which='major', colors='black', length=length, width=lw)
    axes.tick_params(which='minor', colors='black', length=int(length/2), width=lw)
    plt.setp(list(axes.spines.values()), linewidth=lw, color='black')
