r"""Limit cycles of a modified van der Pol oscillator (the damping changes sign at |y| = a, b, c).

The van der Pol oscillator $\ddot{y} + \alpha (y^2 - 1)\dot{y} + \omega_0^2 y = 0$ has a stable limit
cycle: its damping is negative for small amplitudes (the oscillation grows) and positive for large
ones (it decays). In this modified version, the damping
$d(y) = \alpha (|y| - a)(|y| - b)(|y| - c)$ changes sign at three amplitudes ($a = 0.1$, $b = 0.5$,
$c = 0.9$, $\alpha = 0.75$, $\omega_0 = 1$ rad per time unit; the equation is dimensionless), which
creates several limit cycles: two stable ones and an unstable one between them. Van der Pol and
van der Mark proposed such relaxation oscillators as electrical models of the heartbeat: B. van der
Pol and J. van der Mark, "The heartbeat considered as a relaxation oscillation, and an electrical
model of the heart," Philosophical Magazine 6(38):763-775, 1928,
[doi:10.1080/14786441108564652](https://doi.org/10.1080/14786441108564652).

The equation is integrated by a fixed-step fourth-order Runge-Kutta scheme ($dt = 0.01$, 800 time
units) from four initial conditions $y(0) = 0.02, 0.6, 0.95, 2$ with $\dot{y}(0) = 0$.

What to look for: where the damping changes sign; the amplitudes at which the energy injected over
one cycle balances the energy dissipated (the limit cycles); the four trajectories in the phase
plane, which end on the small cycle (amplitude about 0.29) or on the large one (about 0.97), or stay
on the unstable cycle (about 0.95) from which they start; and the slow convergence of the amplitude
(hundreds of time units: the damping is weak). Try other initial conditions `y0_list` and other
values of alpha (the cycle amplitudes barely change, the convergence time does).

Python twin of matlab/examples/generic/example_modified_van_der_pol.m.
"""
import matplotlib.pyplot as plt
import numpy as np

w0, alpha, a, b, c = 1.0, 0.75, 0.1, 0.5, 0.9  # rad per time unit, then dimensionless


def modified_van_der_pol(x):
    """dx/dt of the modified van der Pol equation."""
    A = np.array([[0.0, 1.0], [-w0 ** 2, -alpha * (abs(x[0]) - a) * (abs(x[0]) - b) * (abs(x[0]) - c)]])
    return A @ x


def rk4(y0, dt, n):
    """n fixed-step fourth-order Runge-Kutta steps of the modified van der Pol equation from y0."""
    y = np.zeros((n + 1, 2))
    y[0] = y0
    for k in range(n):
        yk = y[k]
        k1 = modified_van_der_pol(yk)
        k2 = modified_van_der_pol(yk + dt / 2 * k1)
        k3 = modified_van_der_pol(yk + dt / 2 * k2)
        k4 = modified_van_der_pol(yk + dt * k3)
        y[k + 1] = yk + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y


# %% [markdown]
# ## Where the damping changes sign, and where the cycles are
# Left: the damping $d(y)$. Where it is negative (|y| < a and b < |y| < c) the oscillator gains energy,
# where it is positive it loses energy. Right: for a near-sinusoidal oscillation
# $y = A\cos\theta$ (valid since the damping is weak), the energy balance over one cycle is
# proportional to the mean of $d(A\cos\theta)\sin^2\theta$ over $\theta$; it is zero at the limit cycle
# amplitudes. A cycle is stable when the balance goes from negative (growth) to positive (decay) as A
# increases.
#
# What to look for: three zero crossings of the balance, near A = 0.29 (stable), 0.95 (unstable) and
# 0.97 (stable): the two outer cycles are very close to each other (inset: the balance dips just below
# zero between them).
# %%
yy = np.linspace(-1.2, 1.2, 1201)
damp = alpha * (np.abs(yy) - a) * (np.abs(yy) - b) * (np.abs(yy) - c)
theta = np.linspace(0, 2 * np.pi, 2001)[:-1]
amp = np.linspace(0.005, 1.2, 2391)
balance = np.array([np.mean(alpha * (np.abs(A * np.cos(theta)) - a) * (np.abs(A * np.cos(theta)) - b)
                            * (np.abs(A * np.cos(theta)) - c) * np.sin(theta) ** 2) for A in amp])
ix = np.nonzero(np.diff(np.sign(balance)))[0]
amp_cycles = amp[ix] - balance[ix] * (amp[ix + 1] - amp[ix]) / (balance[ix + 1] - balance[ix])  # linear interpolation
stable = balance[ix + 1] > 0
print("limit cycle amplitudes:", ", ".join(f"{A_:.3f} ({'stable' if s_ else 'unstable'})"
                                          for A_, s_ in zip(amp_cycles, stable)))
fig, ax = plt.subplots(1, 2, figsize=(14, 4.8), layout="constrained")
ax[0].plot(yy, damp, "k")
ax[0].fill_between(yy, damp, 0, where=damp < 0, color="C3", alpha=0.3, label="d < 0: energy gained")
ax[0].fill_between(yy, damp, 0, where=damp > 0, color="C0", alpha=0.3, label="d > 0: energy lost")
for v in (a, b, c):
    ax[0].axvline(v, color="0.5", ls=":")
    ax[0].axvline(-v, color="0.5", ls=":")
ax[0].set_xlabel("y")
ax[0].set_ylabel("damping d(y)")
ax[0].set_title("The damping changes sign at |y| = a, b, c (dotted)", fontsize=10)
ax[0].legend(loc="upper center", fontsize=8)
ax[0].grid(True)
ax[1].plot(amp, balance, "k")
ax[1].axhline(0, color="0.5")
for A_, s_ in zip(amp_cycles, stable):
    ax[1].plot(A_, 0, "o", ms=9, color="C2" if s_ else "w", mec="C2", mew=2)
ax[1].plot([], [], "o", color="C2", label="stable cycle")
ax[1].plot([], [], "o", color="w", mec="C2", mew=2, label="unstable cycle")
ax[1].set_xlabel("amplitude A")
ax[1].set_ylabel(r"mean of $d(A\cos\theta)\sin^2\theta$")
ax[1].set_title("Energy balance over one cycle: zero at the limit cycles", fontsize=10)
ax[1].legend(loc="upper left", fontsize=8)
ax[1].grid(True)
axin = ax[1].inset_axes([0.42, 0.08, 0.36, 0.42])  # zoom on the two outer cycles
zoom = (amp >= 0.93) & (amp <= 0.99)
axin.plot(amp[zoom], balance[zoom], "k")
axin.axhline(0, color="0.5")
for A_, s_ in zip(amp_cycles[1:], stable[1:]):
    axin.plot(A_, 0, "o", ms=7, color="C2" if s_ else "w", mec="C2", mew=2)
axin.set_title("zoom: 0.93 < A < 0.99", fontsize=8)
axin.tick_params(labelsize=7)
axin.grid(True)
plt.show()

# %% [markdown]
# ## Runge-Kutta integration from four initial conditions
# %%
dt = 0.01
t = np.arange(80001) * dt
y = rk4([2.0, 0.0], dt, len(t) - 1)  # the trajectory from y(0) = 2
y0_list = [0.02, 0.6, 0.95]  # the other initial amplitudes
trajectories = [rk4([y0, 0.0], dt, len(t) - 1) for y0 in y0_list] + [y]
labels = [f"y(0) = {y0:g}" for y0 in y0_list + [2.0]]

# %% [markdown]
# ## The phase plane
# What to look for: each trajectory (thin) and its last 2 cycles (thick), with the circles |y| = a, b, c
# (dotted). y(0) = 0.02 spirals out and y(0) = 0.6 spirals in to the same small cycle (their last cycles
# overlap); y(0) = 2 spirals in to
# the large cycle; y(0) = 0.95 starts on the unstable cycle and stays near it over the 800 time units.
# %%
fig, ax = plt.subplots(figsize=(7, 7))
phi = np.linspace(0, 2 * np.pi, 400)
for v in (a, b, c):
    ax.plot(v * np.cos(phi), v * w0 * np.sin(phi), color="0.5", ls=":", lw=1)
n_last = round(2 * 2 * np.pi / w0 / dt)  # samples of the last 2 cycles
for k, (yk, lbl) in enumerate(zip(trajectories, labels)):
    ax.plot(yk[:, 0], yk[:, 1], color=f"C{k}", lw=0.3, alpha=0.5)
    ax.plot(yk[-n_last:, 0], yk[-n_last:, 1], color=f"C{k}", lw=2.5, label=lbl)
    ax.plot(yk[0, 0], yk[0, 1], "o", color=f"C{k}")
ax.set_aspect("equal")
ax.set_xlabel("y")
ax.set_ylabel("dy/dt")
ax.set_title("Two stable cycles; y(0) = 0.95 stays on the unstable one", fontsize=10)
ax.legend(loc="upper right", fontsize=8)
ax.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The amplitude over time
# The amplitude envelope is the maximum of |y| over each period ($2\pi/\omega_0$, 628 samples).
#
# What to look for: the envelopes converge to the stable amplitudes (dashed) and the one that starts on
# the unstable amplitude (dotted) stays there; the convergence takes hundreds of time units.
# %%
n_per = round(2 * np.pi / w0 / dt)
n_env = len(t) // n_per
t_env = (np.arange(n_env) + 0.5) * n_per * dt
plt.figure(figsize=(14, 4.6))
for k, (yk, lbl) in enumerate(zip(trajectories, labels)):
    env = np.abs(yk[:n_env * n_per, 0]).reshape(n_env, n_per).max(axis=1)
    plt.plot(t_env, env, color=f"C{k}", lw=1.8, label=lbl)
for A_, s_ in zip(amp_cycles, stable):
    plt.axhline(A_, color="k", ls="--" if s_ else ":", lw=1)
plt.ylim(0, 1.3)
plt.xlabel("time (dimensionless)")
plt.ylabel("max |y| per period")
plt.title("The amplitude converges slowly to a stable cycle (dashed), or stays on the unstable one (dotted)")
plt.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0))
plt.grid(True)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The first and last 30 time units from y(0) = 2
# What to look for: the oscillation is nearly sinusoidal (period $2\pi$); its amplitude drops from 2 to
# about 1.2 within the first 30 time units, then creeps towards 0.97.
# %%
fig, ax = plt.subplots(1, 2, figsize=(14, 4.2), sharey=True, layout="constrained")
for a_, (t0, t1) in zip(ax, ((0, 30), (t[-1] - 30, t[-1]))):
    w = (t >= t0) & (t <= t1)
    a_.plot(t[w], y[w, 0], "C3")
    a_.set_xlim(t0, t1)
    a_.set_xlabel("time (dimensionless)")
    a_.grid(True)
ax[0].set_ylabel("y")
ax[0].set_title("First 30 time units", fontsize=10)
ax[1].set_title("Last 30 time units: amplitude about 0.99, still decreasing", fontsize=10)
plt.show()
