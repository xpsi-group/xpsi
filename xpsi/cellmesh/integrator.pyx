#cython: cdivision=True
#cython: boundscheck=False
#cython: nonecheck=False
#cython: wraparound=False
#cython: embedsignature=True

""" Integrate over the image of a star on a distant observer's sky. """

import numpy as np
cimport numpy as np
from cython.parallel cimport *
from libc.math cimport M_PI, sqrt, sin, cos, acos, log10, pow, exp, fabs, ceil, log
from libc.stdlib cimport malloc, free
from libc.stdio cimport printf
import xpsi

cdef double _pi = M_PI
cdef double _hlfpi = M_PI / 2.0
cdef double _2pi = 2.0 * M_PI
cdef double keV = xpsi.global_imports._keV
cdef double c = xpsi.global_imports._c

cdef int SUCCESS = 0
cdef int ERROR = 1

cdef int VERBOSE = 1
cdef int QUIET = 0

from xpsi.surface_radiation_field.preload cimport (_preloaded,
                                                   init_preload,
                                                   free_preload)

from xpsi.surface_radiation_field.hot_wrapper cimport (init_hot,
                                               eval_hot_I,
                                               eval_hot_norm,
                                               free_hot)

from xpsi.surface_radiation_field.elsewhere_wrapper cimport (init_elsewhere,
                                                     free_elsewhere,
                                                     eval_elsewhere,
                                                     eval_elsewhere_norm)

from .rays cimport eval_image_deflection
from ..tools.core cimport are_equal

from ..tools.core cimport _get_phase_interpolant, gsl_interp_type

def integrate(size_t numThreads,
              double R,
              double omega,
              double r_s,
              double inclination,
              double[:,::1] cellArea,
              double[::1] radialCoords_of_parallels,
              double[::1] r_s_over_r,
              double[:,::1] theta,
              double[:,::1] phi,
              double[:,:,::1] srcCellParams,
              int[:,::1] CELL_RADIATES,
              correction_srcCellParams,
              int numRays,
              double[:,::1] deflection,
              double[:,::1] cos_alpha,
              double[:,::1] lag,
              double[::1] maxDeflection,
              double[::1] cos_gammaArray,
              double[::1] energies,
              double[::1] leaves,
              double[::1] phases,
              hot_atmosphere,
              elsewhere_atmosphere,
              hot_atm_ext,
              else_atm_ext,
              beam_opt,
              image_order_limit = None,
              double R_in = 1e6):

    cdef const gsl_interp_type *_interpolant

    _interpolant = _get_phase_interpolant()

    #----------------------------------------------------------------------->>>
    # >>> General memory allocation.
    # >>>
    #----------------------------------------------------------------------->>>
    cdef:
        signed int ii
        size_t i, j, k, ks, _kdx, m, p # Array indexing
        size_t T, twoT # Used globally to represent thread index
        size_t N_T = numThreads # shared
        size_t N_R = numRays # shared
        size_t N_E = energies.shape[0] # shared
        size_t N_L = leaves.shape[0] # shared
        size_t leaf_lim
        size_t N_P = phases.shape[0] # shared
        double sin_i = sin(inclination) # shared
        double cos_i = cos(inclination) # shared
        double Grav_z # Gravitational redshift; thread private (hereafter TP)
        double radius # Radial coordinate of pixel; TP
        double psi # Colatitude relative to star-observer direction; TP
        double cos_psi, sin_psi, _cos_i, _sin_i, _i
        double deriv # $\frac{d\cos\alpha}{d\cos\psi}$; TP
        double beta # Surface velocity in the local NRF; TP
        double _cos_alpha # Emission angle w.r.t outward radial direction in CRF; TP
        double sin_alpha
        double cos_delta # Unit sphere trigonometric identity; TP
        double cos_gamma # Surface normal tilt w.r.t outward radial direction; TP
        double cos_xi # Emission angle relative to the NRF surface velocity; TP
        double eta # Doppler boost factor in the NRF; TP
        double mu # NRF and then CRF emission angle w.r.t surface normal; TP
        double E_prime # Photon energy in the CRF, given an energy at infinity; TP
        double I_E # Radiant and or spectral intensity in the CRF; TP
        double __PHASE, __PHASE_plusShift, __GEOM, __Z, __ABB # TP
        double phi_shift # TP
        double superlum # TP
        double cos_gamma_sq, sin_gamma
        double cos_theta_i, sin_theta_i
        double theta_i_over_pi
        double beta_sq
        double Lorentz
        double correction_I_E
        int I, image_order, _IO
        double _phase_lag
        size_t _InvisPhase
        size_t _beam_opt = beam_opt

        double[:,:,::1] privateFlux = np.zeros((N_T, N_P, N_E), dtype = np.double)
        double[:,::1] flux = np.zeros((N_E, N_P), dtype = np.double)

        int *terminate = <int*> malloc(N_T * sizeof(int))

        int *InvisFlag = <int*> malloc(N_T * sizeof(int))
        double *InvisStep = <double*> malloc(N_T * sizeof(double))
        double _Z_step, _ABB_step

        accel **accel_alpha = <accel**> malloc(N_T * sizeof(accel*))
        accel **accel_lag = <accel**> malloc(N_T * sizeof(accel*))
        interp **interp_alpha = <interp**> malloc(N_T * sizeof(interp*))
        interp **interp_lag = <interp**> malloc(N_T * sizeof(interp*))
        accel **accel_alpha_alt = NULL
        interp **interp_alpha_alt = NULL

        # Geometric quantity memory allocation
        double **_GEOM = <double**> malloc(N_T * sizeof(double*))
        double **_PHASE = <double**> malloc(N_T * sizeof(double*))
        double **_Z = <double**> malloc(N_T * sizeof(double*))
        double **_ABB = <double**> malloc(N_T * sizeof(double*))

        # Splines for geometric quantites
        accel **accel_GEOM = <accel**> malloc(N_T * sizeof(accel*))
        interp **interp_GEOM = <interp**> malloc(N_T * sizeof(interp*))
        accel **accel_Z = <accel**> malloc(N_T * sizeof(accel*))
        interp **interp_Z = <interp**> malloc(N_T * sizeof(interp*))
        accel **accel_ABB = <accel**> malloc(N_T * sizeof(accel*))
        interp **interp_ABB = <interp**> malloc(N_T * sizeof(interp*))

        double *defl_ptr
        double *defl_alt_ptr
        double *alpha_ptr
        double *alpha_alt_ptr
        double *lag_ptr
        double *GEOM_ptr
        double *Z_ptr
        double *ABB_ptr
        double *phase_ptr

    accel_alpha_alt = <accel**> malloc(N_T * sizeof(accel*))
    interp_alpha_alt = <interp**> malloc(N_T * sizeof(interp*))

    for T in range(N_T):
        terminate[T] = 0
        accel_alpha[T] = gsl_interp_accel_alloc()
        interp_alpha[T] = gsl_interp_alloc(gsl_interp_steffen, N_R)
        accel_lag[T] = gsl_interp_accel_alloc()
        interp_lag[T] = gsl_interp_alloc(gsl_interp_steffen, N_R)

        accel_alpha_alt[T] = gsl_interp_accel_alloc()

        _GEOM[T] = <double*> malloc(N_L * sizeof(double))
        _PHASE[T] = <double*> malloc(N_L * sizeof(double))
        _Z[T] = <double*> malloc(N_L * sizeof(double))
        _ABB[T] = <double*> malloc(N_L * sizeof(double))

        accel_Z[T] = gsl_interp_accel_alloc()
        interp_Z[T] = gsl_interp_alloc(gsl_interp_steffen, N_L)
        accel_ABB[T] = gsl_interp_accel_alloc()
        interp_ABB[T] = gsl_interp_alloc(gsl_interp_steffen, N_L)
        accel_GEOM[T] = gsl_interp_accel_alloc()
        interp_GEOM[T] = gsl_interp_alloc(_interpolant, N_L)

    cdef double[:,::1] cos_alpha_alt
    cdef double[:,::1] cos_deflection

    cos_deflection = np.zeros((deflection.shape[0],
                               deflection.shape[1]),
                               dtype = np.double)
    for i in range(<size_t>deflection.shape[0]):
        for j in range(<size_t>deflection.shape[1]):
            cos_deflection[i,j] = cos(deflection[i, N_R - j - 1])

    cos_alpha_alt = np.zeros((cos_alpha.shape[0],
                              cos_alpha.shape[1]),
                              dtype = np.double)

    for i in range(<size_t>cos_alpha.shape[0]):
        for j in range(<size_t>cos_alpha.shape[1]):
            cos_alpha_alt[i,j] = cos_alpha[i, N_R - j - 1]

    if image_order_limit is not None:
        image_order = image_order_limit
    else:
        image_order = 0

    if N_L%2 == 0:
        leaf_lim = N_L / 2
    else:
        leaf_lim = (N_L + 1)/2

    # initialise the source radiation field
    cdef _preloaded *hot_preloaded = NULL
    cdef _preloaded *ext_preloaded = NULL
    cdef void *hot_data = NULL
    cdef void *ext_data = NULL

    if hot_atmosphere:
        hot_preloaded = init_preload(hot_atmosphere)
        hot_data = init_hot(N_T, hot_preloaded, hot_atm_ext)
    else:
        hot_data = init_hot(N_T, NULL, hot_atm_ext)

    cdef double[:,:,::1] correction
    cdef int perform_correction

    if correction_srcCellParams is not None:
        perform_correction = 1
        correction = correction_srcCellParams
    else:
        perform_correction = 0

    if perform_correction == 1:
        if elsewhere_atmosphere:
            ext_preloaded = init_preload(elsewhere_atmosphere)
            ext_data = init_elsewhere(N_T, ext_preloaded, else_atm_ext)
        else:
            ext_data = init_elsewhere(N_T, NULL, else_atm_ext)

    #----------------------------------------------------------------------->>>
    # >>> Integrate.
    # >>>
    #----------------------------------------------------------------------->>>
    for ii in prange(<signed int>cellArea.shape[0],
                     nogil = True,
                     schedule = 'static',
                     num_threads = N_T,
                     chunksize = 1):

        # Thread index
        T = threadid(); twoT = 2*T
        i = <size_t> ii

        j = 0
        # use this to decide whether or not to compute parallel:
        # does the local vicinity of the parallel contain radiating material?
        while j < <size_t>cellArea.shape[1]:
            if CELL_RADIATES[i,j] == 1:
                break
            j = j + 1

        if j == <size_t>cellArea.shape[1]:
            continue

        gsl_interp_accel_reset(accel_alpha[T])
        gsl_interp_accel_reset(accel_lag[T])

        j = 0
        while deflection[i,j] <= _hlfpi:
            j = j + 1

        defl_alt_ptr = &(cos_deflection[i, N_R - j - 1])
        alpha_alt_ptr = &(cos_alpha_alt[i, N_R - j - 1])
        interp_alpha_alt[T] = gsl_interp_alloc(gsl_interp_steffen, j + 1)
        gsl_interp_init(interp_alpha_alt[T], defl_alt_ptr, alpha_alt_ptr, j + 1)
        gsl_interp_accel_reset(accel_alpha_alt[T])

        defl_ptr = &(deflection[i,0])
        alpha_ptr = &(cos_alpha[i,0])
        gsl_interp_init(interp_alpha[T], defl_ptr, alpha_ptr, N_R)

        lag_ptr = &(lag[i,0])
        gsl_interp_init(interp_lag[T], defl_ptr, lag_ptr, N_R)

        # Oblate Schwarzschild + Doppler (OS+D) approximation. Equation
        # numbers below refer to Morsink et al. (2007, ApJ 663, 1244;
        # hereafter M07) unless stated otherwise. See the documentation page
        # docs/source/spacetime_models.rst for an overview, and for where the
        # symbols differ from M07 (e.g. delta in cos_delta below is the
        # triangle angle of M07, not the Doppler factor).
        #
        # Quantities for this parallel (ring of constant colatitude theta_i,
        # radius R(theta_i)):
        #   Grav_z    = sqrt(1 - r_s/R) = 1/(1+z), the gravitational redshift
        #               factor (z as defined below M07 Eq. 3).
        #   cos_gamma = cosine of the angle between the surface normal and the
        #               radial direction (M07 Eq. 13), from the mesh.
        #   sin_gamma is taken positive here; the hemisphere-dependent sign
        #               of the tilt is applied where cos(sigma) is computed.
        radius = radialCoords_of_parallels[i]
        Grav_z = sqrt(1.0 - r_s_over_r[i])
        cos_gamma = cos_gammaArray[i]
        cos_gamma_sq = cos_gamma * cos_gamma
        sin_gamma = sqrt(1.0 - cos_gamma_sq)

        cos_theta_i = cos(theta[i,0])
        sin_theta_i = sin(theta[i,0])
        theta_i_over_pi = theta[i,0] / _pi
        # Surface speed in units of c, as measured by a static observer at
        # the surface (M07 Eq. 34).
        beta = radius * omega * sin_theta_i / (c * Grav_z)
        beta_sq = beta * beta
        # NB: Lorentz = sqrt(1 - beta^2) is the INVERSE Lorentz factor, 1/gamma.
        Lorentz = sqrt(1.0 - beta_sq)
        _cos_alpha = -1.0 # lastprivate
        deriv = -1.0 # lastprivate

        if image_order == 0: # infer maximum possible image order
            _IO = <int>ceil(maxDeflection[i] / _pi)
            # explanation: image_order = 1 means primary image only
        else:
            _IO = image_order
        for I in range(_IO):
            InvisFlag[T] = 2
            correction_I_E = 0.0

            for k in range(N_L):
                # Light-bending angle psi between the radial direction and
                # the line of sight, at rotational phase leaves[k] (M07
                # Eq. 15). For image order I > 0 (photons bent by more than
                # pi) eval_image_deflection maps psi to the larger deflection.
                cos_psi = cos_i * cos_theta_i + sin_i * sin_theta_i * cos(leaves[k])
                psi = eval_image_deflection(I, acos(cos_psi))
                sin_psi = sin(psi)

                if not are_equal(psi, 0.0) and are_equal(sin_psi, 0.0): # singularity at poles
                    # hack bypass by slight change of viewing angle
                    if cos_i >= 0.0:
                        _i = inclination + inclination * 1.0e-6 # arbitrary small
                        _cos_i = cos(_i)
                        _sin_i = sin(_i)
                    else:
                        _i = inclination - inclination * 1.0e-6
                        _cos_i = cos(_i)
                        _sin_i = sin(_i)

                    cos_psi =  _cos_i * cos_theta_i + _sin_i * sin_theta_i * cos(leaves[k])
                    psi = eval_image_deflection(I, acos(cos_psi))
                    sin_psi = sin(psi)

                if psi <= maxDeflection[i]:
                    if (psi < interp_alpha[T].xmin or psi > interp_alpha[T].xmax):
                        # some crude diagnostic output
                        printf("Interpolation error: deflection = %.16e\n", psi)
                        printf("Out of bounds: min = %.16e\n", interp_alpha[T].xmin)
                        printf("Out of bounds: max = %.16e\n", interp_alpha[T].xmax)
                        terminate[T] = 1
                        break # out of phase loop
                    else:
                        # Emission angle alpha from the radial direction,
                        # interpolated from the Schwarzschild ray table
                        # (M07 Eqs. 19-20; see rays.pyx).
                        if psi <= _hlfpi and cos_psi >= interp_alpha_alt[T].xmin:
                            _cos_alpha = gsl_interp_eval(interp_alpha_alt[T], defl_alt_ptr, alpha_alt_ptr, cos_psi, accel_alpha_alt[T])
                        else:
                            _cos_alpha = gsl_interp_eval(interp_alpha[T], defl_ptr, alpha_ptr, psi, accel_alpha[T])

                    # mu = cos(sigma): cosine of the angle between the photon
                    # and the surface NORMAL, as seen by a static observer
                    # (M07 Eq. 17):
                    #   cos(sigma) = cos(alpha) cos(gamma)
                    #                + sin(alpha) sin(gamma) cos(delta_M07),
                    # where delta_M07 is the angle of the spherical triangle in
                    # M07 Fig. 1, given by
                    #   cos(i) = cos(theta) cos(psi) + sin(theta) sin(psi) cos(delta_M07).
                    # The normal tilts towards the nearer pole, so sin(gamma)
                    # changes sign at the equator; since sin_gamma >= 0 here,
                    # the sign is applied explicitly per hemisphere.
                    # For a sphere (gamma = 0), mu reduces to cos(alpha).
                    sin_alpha = sqrt(1.0 - _cos_alpha * _cos_alpha)
                    mu = _cos_alpha * cos_gamma

                    if not are_equal(psi, 0.0):
                        cos_delta = (cos_i - cos_theta_i * cos_psi) / (sin_theta_i * sin_psi)
                        if theta_i_over_pi < 0.5:
                            mu = mu + sin_alpha * sin_gamma * cos_delta
                        else:
                            mu = mu - sin_alpha * sin_gamma * cos_delta

                    # Visibility condition: cos(sigma) > 0 (M07 Sect. 3;
                    # equivalent to cos(sigma_em) > 0 since delta > 0).
                    if mu > 0.0:
                        # deriv = |d cos(alpha) / d cos(psi)|, the lensing
                        # factor in the solid angle (M07 Eq. 30).
                        if psi <= _hlfpi and cos_psi >= interp_alpha_alt[T].xmin:
                            deriv = gsl_interp_eval_deriv(interp_alpha_alt[T], defl_alt_ptr, alpha_alt_ptr, cos_psi, accel_alpha_alt[T])
                        else:
                            deriv = gsl_interp_eval_deriv(interp_alpha[T], defl_ptr, alpha_ptr, psi, accel_alpha[T])
                            deriv = exp( log(fabs(deriv)) - log(fabs(sin_psi)) ) # singularity hack above

                        if (psi < interp_lag[T].xmin or psi > interp_lag[T].xmax):
                            printf("Interpolation error: deflection = %.16e\n", psi)
                            printf("Out of bounds: min = %.16e\n", interp_lag[T].xmin)
                            printf("Out of bounds: max = %.16e\n", interp_lag[T].xmax)
                            terminate[T] = 1
                            break # out of phase loop
                        else:
                            # Arrival-time delay (M07 Eq. 38), already
                            # converted to a phase and referred to a radial
                            # photon from the equator (see the lag
                            # calibration in HotRegion.py).
                            _phase_lag = gsl_interp_eval(interp_lag[T], defl_ptr, lag_ptr, psi, accel_lag[T])

                        for ks in range(2): # phase asymmetric now
                            if (0 < k < leaf_lim - 1
                                    or (k == 0 and ks == 0)
                                    or (k == leaf_lim - 1 and N_L%2 == 1 and ks == 0)
                                    or (k == leaf_lim - 1 and N_L%2 == 0)):

                                if ks == 0:
                                    _kdx = k
                                else:
                                    _kdx = N_L - 1 - k # switch due to symmetry

                                # Doppler factor eta = delta (M07 Eq. 33):
                                #   delta = sqrt(1 - v^2) / (1 - v cos(xi)).
                                # SIGN CONVENTION: cos_xi here is MINUS the
                                # cos(xi) of M07 Eq. 35 (which has a leading
                                # minus sign), so superlum = 1 + beta*cos_xi
                                # equals M07's 1 - v cos(xi). The result for
                                # delta is identical.
                                if not are_equal(psi, 0.0):
                                    cos_xi = sin_alpha * sin_i * sin(leaves[_kdx]) / sin_psi
                                    superlum = (1.0 + beta * cos_xi)
                                    eta = Lorentz / superlum
                                else:
                                    cos_xi = 0.0
                                    superlum = 1.0
                                    eta = Lorentz

                                # Observed / emitted photon energy,
                                # delta / (1 + z) (M07 Eq. 32).
                                _Z[T][_kdx] = eta * Grav_z
                                # cos(sigma_em) = delta cos(sigma): emission
                                # angle from the normal in the comoving frame
                                # (aberration, M07 Eq. 36).
                                _ABB[T][_kdx] = mu * eta
                                # Flux weight per unit (static-frame) area,
                                # without the 1/D^2 and area factors applied
                                # elsewhere. Bogdanov et al. (2019, ApJL 887,
                                # L26, Eq. 31):
                                #   dF = (1 - r_s/R)^(1/2) delta^3 I'
                                #        * cos(sigma_em) |d cos(alpha)/d cos(psi)|
                                #        * dS' / D^2,
                                # with cos(sigma_em) = delta cos(sigma) =
                                # mu*eta, and the comoving area dS' = gamma dS
                                # (Lo et al. 2018, ApJ 854, 187; Nattila &
                                # Pihajoki 2018, A&A 615, A50, Eqs. 55-59).
                                # Since eta = Lorentz/superlum and
                                # Lorentz = 1/gamma, the gamma from dS'
                                # cancels the 1/gamma in one Doppler factor:
                                #   gamma * mu * eta = mu / superlum.
                                # Hence the weight below is
                                #   Grav_z * eta^3 * (mu / superlum) * |deriv|
                                # = (1+z)^-1 delta^4 gamma cos(sigma) |deriv|,
                                # i.e. M07 Eqs. 30 and 39 plus the factor gamma
                                # that M07 omitted.
                                _GEOM[T][_kdx] = mu * fabs(deriv) * Grav_z * eta * eta * eta / superlum
                                _PHASE[T][_kdx] = leaves[_kdx] + _phase_lag

                        if k == 0: # if initially visible at first/last phase steps
                            # periodic
                            _PHASE[T][N_L - 1] = _PHASE[T][0] + _2pi
                            _Z[T][N_L - 1] = _Z[T][0]
                            _ABB[T][N_L - 1] = _ABB[T][0]
                            _GEOM[T][N_L - 1] = _GEOM[T][0]
                        elif k > 0 and InvisFlag[T] == 2: # initially not visible
                            # calculate the appropriate phase increment for
                            # phase steps through non-visible fraction of cycle
                            InvisStep[T] = leaves[k] / <double>k
                            _Z_step = (_Z[T][k] - _Z[T][N_L - k - 1]) / (2.0*<double>k)
                            _ABB_step =(_ABB[T][k] - _ABB[T][N_L - k - 1]) / (2.0*<double>k)

                            # increment phase from start to end of non-visible
                            # interval
                            # first up to the periodic boundary
                            for m in range(N_L - k, N_L):
                                _PHASE[T][m] = _PHASE[T][m - 1] + InvisStep[T]
                                _Z[T][m] = _Z[T][m - 1] + _Z_step
                                _ABB[T][m] = _ABB[T][m - 1] + _ABB_step
                                _GEOM[T][m] = 0.0

                            # handle the duplicate points at the periodic
                            # boundary which are needed for interpolation
                            _PHASE[T][0] = _PHASE[T][N_L - 1] - _2pi

                            _Z[T][0] =  _Z[T][N_L - 1]
                            _ABB[T][0] = _ABB[T][N_L - 1]
                            _GEOM[T][0] = _GEOM[T][N_L - 1]

                            # now after the periodic boundary up to the step
                            # where image becomes visible
                            for m in range(1, k):
                                _PHASE[T][m] = _PHASE[T][m - 1] + InvisStep[T]
                                _Z[T][m] = _Z[T][m - 1] + _Z_step
                                _ABB[T][m] = _ABB[T][m - 1] + _ABB_step
                                _GEOM[T][m] = 0.0
                        elif InvisFlag[T] == 1: # handle linearly spaced phases
                            InvisStep[T] = _PHASE[T][k] - _PHASE[T][_InvisPhase - 1]
                            InvisStep[T] = InvisStep[T] / <double>(k - _InvisPhase + 1)

                            _Z_step = (_Z[T][k] - _Z[T][_InvisPhase - 1])
                            _Z_step = _Z_step / <double>(k - _InvisPhase + 1)

                            _ABB_step = (_ABB[T][k] - _ABB[T][_InvisPhase - 1])
                            _ABB_step = _ABB_step / <double>(k - _InvisPhase + 1)

                            # step in phase between the phases at which image
                            # is visible
                            for m in range(_InvisPhase, k):
                                _PHASE[T][m] = _PHASE[T][m - 1] + InvisStep[T]
                                _Z[T][m] = _Z[T][m - 1] + _Z_step
                                _ABB[T][m] = _ABB[T][m - 1] + _ABB_step

                            InvisStep[T] = _PHASE[T][N_L - _InvisPhase] - _PHASE[T][N_L - 1 - k]
                            InvisStep[T] = InvisStep[T] / <double>(k - _InvisPhase + 1)

                            _Z_step = (_Z[T][N_L - _InvisPhase] - _Z[T][N_L - 1 - k])
                            _Z_step = _Z_step / <double>(k - _InvisPhase + 1)

                            _ABB_step = (_ABB[T][N_L - _InvisPhase] - _ABB[T][N_L - 1 - k])
                            _ABB_step = _ABB_step / <double>(k - _InvisPhase + 1)

                            for m in range(N_L - k, N_L - _InvisPhase):
                                _PHASE[T][m] = _PHASE[T][m - 1] + InvisStep[T]
                                _Z[T][m] = _Z[T][m - 1] + _Z_step
                                _ABB[T][m] = _ABB[T][m - 1] + _ABB_step

                        # reset visibility flag
                        InvisFlag[T] = 0

                    else:
                        # check whether cell was visible at previous phase step
                        if InvisFlag[T] == 0:
                            # if image was visible, calculate the appropriate
                            # phase step for the fraction of the cycle when
                            # image is not visible
                            InvisStep[T] = _PHASE[T][N_L - k] - _PHASE[T][k - 1]
                            InvisStep[T] = InvisStep[T] / <double>(N_L - 2*k + 1)

                            _Z_step = (_Z[T][N_L - k] - _Z[T][k - 1])
                            _Z_step = _Z_step / <double>(N_L - 2*k + 1)

                            _ABB_step = (_ABB[T][N_L - k] - _ABB[T][k - 1])
                            _ABB_step = _ABB_step / <double>(N_L - 2*k + 1)

                            # step in phase between the phases at which image
                            # is visible
                            for m in range(k, N_L - k):
                                _PHASE[T][m] = _PHASE[T][m - 1] + InvisStep[T]
                                _Z[T][m] = _Z[T][m - 1] + _Z_step
                                _ABB[T][m] = _ABB[T][m - 1] + _ABB_step
                                _GEOM[T][m] = 0.0

                            InvisFlag[T] = 1 # declare not visible
                            _InvisPhase = k
                else:
                    if InvisFlag[T] == 0:
                        InvisStep[T] = _PHASE[T][N_L - k] - _PHASE[T][k - 1]
                        InvisStep[T] = InvisStep[T] / <double>(N_L - 2*k + 1)

                        _Z_step = (_Z[T][N_L - k] - _Z[T][k - 1])
                        _Z_step = _Z_step / <double>(N_L - 2*k + 1)

                        _ABB_step = (_ABB[T][N_L - k] - _ABB[T][k - 1])
                        _ABB_step = _ABB_step / <double>(N_L - 2*k + 1)

                        for m in range(k, N_L - k):
                            _PHASE[T][m] = _PHASE[T][m - 1] + InvisStep[T]
                            _Z[T][m] = _Z[T][m - 1] + _Z_step
                            _ABB[T][m] = _ABB[T][m - 1] + _ABB_step
                            _GEOM[T][m] = 0.0

                        InvisFlag[T] = 1
                        _InvisPhase = k

            if terminate[T] == 1:
                break # out of image loop
            elif InvisFlag[T] == 2: # no visibility detected
                break # ignore higher order images, assume no visiblity
            else: # proceed to sum over images
                for m in range(1, N_L):
                    if _PHASE[T][m] <= _PHASE[T][m - 1]:
                        printf("Interpolation error: phases are not strictly increasing.")
                        printf('%.8e -> %.8e\n', _PHASE[T][m - 1], _PHASE[T][m])
                        terminate[T] = 1
                        break # out of phase loop
                if terminate[T] == 1:
                    break # out of image loop
                else:
                    # initialise geometric interps
                    phase_ptr = _PHASE[T]
                    GEOM_ptr = _GEOM[T]
                    Z_ptr = _Z[T]
                    ABB_ptr = _ABB[T]

                    gsl_interp_accel_reset(accel_Z[T])
                    gsl_interp_init(interp_Z[T], phase_ptr, Z_ptr, N_L)
                    gsl_interp_accel_reset(accel_ABB[T])
                    gsl_interp_init(interp_ABB[T], phase_ptr, ABB_ptr, N_L)
                    gsl_interp_accel_reset(accel_GEOM[T])
                    gsl_interp_init(interp_GEOM[T], phase_ptr, GEOM_ptr, N_L)

                    j = 0
                    while j < <size_t>cellArea.shape[1] and terminate[T] == 0:
                        if CELL_RADIATES[i,j] == 1:
                            phi_shift = phi[i,j]
                            for k in range(N_P):
                                __PHASE = phases[k]
                                __PHASE_plusShift = __PHASE + phi_shift
                                if __PHASE_plusShift > _PHASE[T][N_L - 1]:
                                    while __PHASE_plusShift > _PHASE[T][N_L - 1]:
                                        __PHASE_plusShift = __PHASE_plusShift - _2pi
                                elif __PHASE_plusShift < _PHASE[T][0]:
                                    while __PHASE_plusShift < _PHASE[T][0]:
                                        __PHASE_plusShift = __PHASE_plusShift + _2pi

                                if (__PHASE_plusShift < interp_GEOM[T].xmin or __PHASE_plusShift > interp_GEOM[T].xmax):
                                    printf("Interpolation error: phase = %.16e\n", __PHASE_plusShift)
                                    printf("Out of bounds: min = %.16e\n", interp_GEOM[T].xmin)
                                    printf("Out of bounds: max = %.16e\n", interp_GEOM[T].xmax)
                                    terminate[T] = 1
                                    break # out of phase loop

                                __GEOM = gsl_interp_eval(interp_GEOM[T], phase_ptr, GEOM_ptr, __PHASE_plusShift, accel_GEOM[T])

                                if __GEOM > 0.0:
                                    __Z = gsl_interp_eval(interp_Z[T], phase_ptr, Z_ptr, __PHASE_plusShift, accel_Z[T])
                                    __ABB = gsl_interp_eval(interp_ABB[T], phase_ptr, ABB_ptr, __PHASE_plusShift, accel_ABB[T])

                                    for p in range(N_E):
                                        E_prime = energies[p] / __Z
                                        I_E = eval_hot_I(T,
                                                       E_prime,
                                                       __ABB,
                                                       &(srcCellParams[i,j,0]),
                                                       hot_data,
                                                       _beam_opt)

                                        I_E = I_E * eval_hot_norm()

                                        if perform_correction == 1:
                                            correction_I_E = eval_elsewhere(T,
                                                                   E_prime,
                                                                   __ABB,
                                                                   &(correction[i,j,0]),
                                                                   ext_data,
                                                                   0)

                                            correction_I_E = correction_I_E * eval_elsewhere_norm()

                                        privateFlux[T,k,p] += cellArea[i,j] * (I_E - correction_I_E) * __GEOM
                        j = j + 1
            if terminate[T] == 1:
                break # out of image loop

        gsl_interp_free(interp_alpha_alt[T])
        if terminate[T] == 1:
           break # out of colatitude loop

    for i in range(N_E):
        for T in range(N_T):
            for k in range(N_P):
                flux[i,k] += privateFlux[T,k,i]

    for p in range(N_E):
        for k in range(N_P):
            flux[p,k] /= (energies[p] * keV)

    for T in range(N_T):
        gsl_interp_free(interp_alpha[T])
        gsl_interp_accel_free(accel_alpha[T])
        gsl_interp_accel_free(accel_alpha_alt[T])
        gsl_interp_free(interp_lag[T])
        gsl_interp_accel_free(accel_lag[T])

        free(_GEOM[T])
        free(_PHASE[T])
        free(_Z[T])
        free(_ABB[T])

        gsl_interp_free(interp_GEOM[T])
        gsl_interp_accel_free(accel_GEOM[T])
        gsl_interp_free(interp_Z[T])
        gsl_interp_accel_free(accel_Z[T])
        gsl_interp_free(interp_ABB[T])
        gsl_interp_accel_free(accel_ABB[T])

    free(interp_alpha)
    free(accel_alpha)
    free(interp_alpha_alt)
    free(accel_alpha_alt)
    free(interp_lag)
    free(accel_lag)

    free(_GEOM)
    free(_PHASE)
    free(_Z)
    free(_ABB)

    free(interp_GEOM)
    free(accel_GEOM)
    free(interp_Z)
    free(accel_Z)
    free(interp_ABB)
    free(accel_ABB)

    free(InvisFlag)
    free(InvisStep)

    if hot_atmosphere:
        free_preload(hot_preloaded)

    free_hot(N_T, hot_data)

    if perform_correction == 1:
        if elsewhere_atmosphere:
            free_preload(ext_preloaded)

        free_elsewhere(N_T, ext_data)

    for T in range(N_T):
        if terminate[T] == 1:
            free(terminate)
            return (ERROR, None)

    return (SUCCESS, np.asarray(flux, dtype = np.double, order = 'C'))
