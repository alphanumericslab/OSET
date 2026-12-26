"""
doppler_gen_cw - Generate the baseband signal of a continuous-wave Doppler ultrasound device
observing a moving reflector.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def doppler_gen_cw(velocity, fs, f_carrier, depth, attenuation, reflectivity=1.0, theta=0.0, leakage=0.0,
                   c=1540.0):
    """Baseband signal of a continuous-wave (CW) Doppler ultrasound device observing a moving reflector.

    The transmitter emits cos(2 pi f0 t). A reflector at the distance d(t) = depth - r(t), where
    r(t) is the integral of velocity cos(theta), returns the wave after the round trip
    2 d(t) / c. After quadrature demodulation by the carrier, the received signal is

        x(t) = leakage + reflectivity exp(-2 attenuation d(t)) exp(-1j 4 pi f0 d(t) / c),

    whose instantaneous frequency is the Doppler shift f_doppler(t) = 2 f0 v(t) cos(theta) / c.
    Working in the baseband avoids sampling the carrier (MHz); any velocity waveform can be
    given, for example that of a cardiac wall or valve in fetal heart monitoring. The direct
    transmitter-to-receiver coupling (leakage) does not travel through the tissue: it is
    neither attenuated nor phase-shifted, and appears as a constant (DC) term.

    Parameters
    ----------
    velocity : array_like
        Velocity of the reflector (m/s): a vector in any orientation, positive toward the
        transducer for theta = 0.
    fs : float
        Sampling frequency of velocity and of the output (Hz), more than twice the largest
        Doppler shift.
    f_carrier : float
        Ultrasound carrier frequency f0 (Hz).
    depth : float
        Distance of the reflector from the transducer at the first sample (m).
    attenuation : float
        Amplitude attenuation coefficient of the tissue at f0, one way (Np/m): the value in
        dB/m divided by 8.686.
    reflectivity : float, optional
        Amplitude reflection coefficient of the reflector (unitless, 0 to 1). Default 1.
    theta : float, optional
        Angle between the motion of the reflector and the beam (rad). Default 0.
    leakage : float, optional
        Direct transmitter-to-receiver coupling, as an amplitude relative to the transmitted
        wave (unitless). Default 0.
    c : float, optional
        Speed of sound (m/s). Default 1540, the conventional soft-tissue average.

    Returns
    -------
    x : ndarray of complex
        Complex baseband signal (1-D, the length of velocity; amplitude relative to the
        transmitted wave, unitless): in-phase (real) and quadrature (imaginary) components.
        The audio output of a non-directional device is its real part.
    f_doppler : ndarray
        Doppler shift at each sample (1-D; Hz), positive for a motion toward the transducer.

    Raises
    ------
    ValueError
        If the largest Doppler shift is not below fs / 2 (the baseband signal would alias), the
        reflector reaches the transducer (d(t) <= 0), or fs, f_carrier, depth or c is not
        positive.

    Notes
    -----
    The model is that of a single specular reflector in a homogeneous medium, for velocities
    far below c (the shift is the first-order approximation 2 f0 v / c). The distance is the
    trapezoidal integral of the velocity along the beam; geometric spreading is not modeled
    (include it in reflectivity if needed).

    The MATLAB doppler_gen_cw gives the same results.

    References
    ----------
    D. H. Evans and W. N. McDicken, Doppler Ultrasound: Physics, Instrumentation and Signal
    Processing, 2nd ed. Chichester: Wiley, 2000.

    Examples
    --------
    A reflector moving at 0.1 m/s toward a 2 MHz transducer gives a shift of
    2 x 2e6 x 0.1 / 1540 = 259.74 Hz:

    >>> import numpy as np
    >>> x, f_doppler = doppler_gen_cw(np.full(8000, 0.1), 4000.0, 2e6, 0.5, 5.0)
    >>> round(float(f_doppler[0]), 2)
    259.74
    """
    if not (fs > 0 and f_carrier > 0 and depth > 0 and c > 0):
        raise ValueError("fs, f_carrier, depth and c must be positive.")

    # Only the velocity along the beam changes the path length
    v = np.asarray(velocity, dtype=float).ravel() * np.cos(theta)

    # The factor 2 is for the round trip
    f_doppler = 2 * f_carrier * v / c

    # The baseband signal is sampled at fs: a larger shift would alias
    if v.size and np.max(np.abs(f_doppler)) >= fs / 2:
        raise ValueError("The Doppler shift exceeds fs/2: increase fs.")

    # Distance of the reflector (m), decreasing for a motion toward the transducer
    d = depth - np.concatenate([[0.0], np.cumsum((v[1:] + v[:-1]) / 2)])[:v.size] / fs  # trapezoidal rule
    if v.size and np.min(d) <= 0:
        raise ValueError("The reflector reaches the transducer: increase depth.")

    # Attenuation and phase delay accumulate over the round trip 2 d; the leakage is a direct path
    echo = reflectivity * np.exp(-2 * attenuation * d) * np.exp(-4j * np.pi * f_carrier * d / c)
    return leakage + echo, f_doppler
