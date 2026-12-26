r"""A continuous-wave Doppler ultrasound signal of a moving cardiac wall, and the wall velocity recovered from
its instantaneous frequency.

A continuous-wave (CW) Doppler device, such as a fetal heart monitor, emits a tone of frequency $f_0$ and
demodulates the echo by the same tone. A reflector moving at the velocity $v(t)$ along the beam shifts the
frequency of the echo by

$$f_d(t) = \frac{2 f_0 v(t)}{c},$$

where $c$ is the speed of sound. `doppler_gen_cw` generates the demodulated (baseband) signal of one reflector
for any velocity waveform: a complex signal whose phase follows the distance of the reflector and whose
amplitude follows the attenuation of the tissue over the round trip, plus a constant when a part of the
transmitted wave leaks directly into the receiver.

What to look for: the velocity is recovered from the instantaneous frequency of the baseband signal; the direct
leakage, a constant much larger than the echo, hides it until it is removed.

Reference: D. H. Evans and W. N. McDicken (2000), Doppler Ultrasound: Physics, Instrumentation and Signal
Processing, 2nd ed., Wiley.

Python twin of matlab/examples/modeling/example_doppler_gen_cw.m.
"""
import matplotlib.pyplot as plt
import numpy as np

from oset.acoustic import doppler_gen_cw

# %% [markdown]
# ## Wall velocity
# A synthetic velocity of a fetal cardiac wall: at each beat (140 beats per minute) the wall moves toward the
# transducer (a pulse of 5 cm/s) and returns more slowly (a pulse of -2.5 cm/s, twice as long), so that it is back
# at its position at the end of the beat. The device parameters are those of a fetal monitor: a 2 MHz carrier, a
# wall at 8 cm, and a tissue attenuation of 1 dB/cm at 2 MHz (100 dB/m, divided by 8.686 to give Np/m).
# %%
fs = 4000.0  # Hz, sampling frequency of the baseband signal
T = 3.0  # s
t = np.arange(round(T * fs)) / fs  # s
heart_rate = 140 / 60  # Hz
beat_time = np.mod(t, 1 / heart_rate)  # s, time from the start of the beat
v_peak = 0.05  # m/s
velocity = (v_peak * np.exp(-0.5 * ((beat_time - 0.10) / 0.015) ** 2)
            - v_peak / 2 * np.exp(-0.5 * ((beat_time - 0.25) / 0.030) ** 2))  # m/s

f_carrier = 2e6  # Hz
depth = 0.08  # m
attenuation = 100 / 8.686  # Np/m
reflectivity = 0.1  # unitless
c = 1540.0  # m/s

# %% [markdown]
# ## Baseband signal, without and with leakage
# `x` is the echo alone; `x_leak` has a direct transmitter-to-receiver leakage of 5 % of the transmitted
# amplitude, about three times the attenuated echo.
# %%
x, f_doppler = doppler_gen_cw(velocity, fs, f_carrier, depth, attenuation, reflectivity, 0.0, 0.0, c)
leakage = 0.05
x_leak, _ = doppler_gen_cw(velocity, fs, f_carrier, depth, attenuation, reflectivity, 0.0, leakage, c)
print(f"largest Doppler shift: {np.max(np.abs(f_doppler)):.1f} Hz (2 f0 v / c = {2 * f_carrier * v_peak / c:.1f} Hz)")
print(f"echo amplitude: {np.mean(np.abs(x)):.4f} of the transmitted amplitude; leakage: {leakage:.4f}")

# %% [markdown]
# ## Velocity from the instantaneous frequency
# The instantaneous frequency is the phase increment between successive samples, times $f_s / 2\pi$; the
# velocity follows by inverting the Doppler equation. The echo has an almost constant amplitude, so it draws a
# circle in the complex plane, and the leakage moves the center of this circle away from the origin. The center
# $z_0$ is estimated by the least-squares fit of a circle, $|z|^2 = 2\,\mathrm{Re}(\bar{z}_0 z) + k$, which is
# linear in the real and imaginary parts of $z_0$ and in $k$, and is subtracted from the signal.
# %%


def velocity_from_baseband(z):
    """Velocity (m/s) from the phase increments of the complex baseband signal z."""
    f_inst = np.angle(z[1:] * np.conj(z[:-1])) * fs / (2 * np.pi)  # Hz
    return f_inst * c / (2 * f_carrier)


v_est = velocity_from_baseband(x)
v_est_leak = velocity_from_baseband(x_leak)
H = np.column_stack([2 * x_leak.real, 2 * x_leak.imag, np.ones(x_leak.size)])
center = np.linalg.lstsq(H, np.abs(x_leak) ** 2, rcond=None)[0]
z0 = center[0] + 1j * center[1]
print(f"estimated leakage: {z0.real:.4f} {z0.imag:+.4f}j (true: {leakage:.4f})")
x_clean = x_leak - z0
v_est_clean = velocity_from_baseband(x_clean)
v_mid = (velocity[1:] + velocity[:-1]) / 2  # the phase increment follows the mean velocity of the two samples
for name, v in (("no leakage", v_est), ("leakage", v_est_leak), ("leakage removed", v_est_clean)):
    print(f"{name}: RMS velocity error {1e3 * np.sqrt(np.mean((v - v_mid) ** 2)):.3f} mm/s")

# %% [markdown]
# ## The wall velocity and its Doppler shift
# One second of the wall velocity (cm/s, left axis) and the Doppler shift it gives at 2 MHz (Hz, right axis):
# the two are proportional. What to look for: a wall velocity of 5 cm/s gives a shift of 130 Hz only, an
# audible frequency, which is why these devices have an audio output.
# %%
win = t < 1.0
fig, ax = plt.subplots(figsize=(10, 3.5))
ax.plot(t[win], 100 * velocity[win], "b", label="wall velocity")
ax.set_xlabel("time (s)")
ax.set_ylabel("velocity (cm/s)")
ax.grid(True)
ax2 = ax.twinx()
ax2.set_ylim(np.array(ax.get_ylim()) / 100 * 2 * f_carrier / c)
ax2.set_ylabel("Doppler shift (Hz)")
ax.legend(loc="upper right")
ax.set_title("Wall velocity and Doppler shift (toward the transducer: positive)")

# %% [markdown]
# ## The baseband signal
# The in-phase (real) part of the baseband signal over the same second, without leakage (amplitude relative
# to the transmitted wave, unitless). What to look for: the signal oscillates only while the wall moves, faster
# when the wall is faster, and holds its value while the wall rests; the forward and backward motions of each
# beat give two bursts.
# %%
plt.figure(figsize=(10, 3.5))
plt.plot(t[win], x.real[win], "b", label="in-phase component, real(x)")
plt.xlabel("time (s)")
plt.ylabel("amplitude (relative, unitless)")
plt.grid(True)
plt.legend(loc="upper right")
plt.title("CW Doppler baseband signal of the moving wall")

# %% [markdown]
# ## Recovered velocity
# The velocity recovered from the instantaneous frequency (cm/s) over one beat, against the true velocity:
# without leakage, with leakage, and after removing the leakage. What to look for: without leakage the velocity
# is recovered exactly; with the leakage the phase of the signal no longer turns around the origin (the constant
# dominates) and the velocity is lost; subtracting the fitted center restores it.
# %%
win = t[1:] < 0.45
fig, ax = plt.subplots(3, 1, figsize=(10, 7), sharex=True, sharey=True, layout="constrained")
for a, v, name in zip(ax, (v_est, v_est_leak, v_est_clean),
                      ("no leakage", "leakage of 5 % of the transmitted amplitude", "leakage removed (circle fit)")):
    a.plot(t[1:][win], 100 * v_mid[win], "k", linewidth=3, alpha=0.4, label="true velocity")
    a.plot(t[1:][win], 100 * v[win], "r", label="from the instantaneous frequency")
    a.set_ylabel("velocity (cm/s)")
    a.set_title(name)
    a.grid(True)
ax[0].legend(loc="upper right")
ax[-1].set_xlabel("time (s)")
fig.suptitle("Wall velocity recovered from the Doppler signal")
plt.show()
