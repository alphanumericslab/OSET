"""
Interactive Gaussian-kernel ECG beat fitter (matplotlib), used by ecg_beat_fitter_gmm_gui.

Holds the kernel state of the phase-domain Gaussian mixture model of an ECG beat, the
undoable editing actions, the least-squares fit and the matplotlib window with its mouse and
keyboard handlers. The window and the actions match the MATLAB ecg_beat_fitter_gmm_gui.

Revision History:
    2026: First release (Python counterpart of the window of the MATLAB ecg_beat_fitter_gmm_gui).

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import Button

from oset.ecg.modeling.ecg_beat_fitter_gmm import ecg_beat_fitter_gmm
from oset.ecg.modeling.ecg_beat_fitter_gmm_auto_segments import ecg_beat_fitter_gmm_auto_segments
from oset.ecg.modeling.ecg_gen_from_phase import ecg_gen_from_phase

HELP = ("Left click: add a kernel    Drag a marker: move it\n"
        "Scroll over a marker: width  Right click: delete\n"
        "O optimize  U undo  R reset  Enter export  Esc cancel")


class EcgBeatFitterGui:
    """State and window of the ECG beat fitter.

    The kernels are an L x 3 array K of rows [alpha, b, theta] (amplitude, width in rad, center
    in rad). The beat, its SD and the phase are stored sorted by phase (``order`` maps them back
    to the input samples). Every editing action first pushes K on ``history`` so that it can be
    undone. The window is optional: every action is also a method (add_kernel, move_kernel,
    scale_width, remove_kernel, auto, optimize, undo, reset, export, cancel), so the fitter can
    be scripted, e.g. in notebooks without an interactive backend.

    Parameters
    ----------
    ecg_mean : array_like
        Mean ECG beat (vector).
    ecg_sd : array_like or None
        Standard deviation of the beat (same length), or None/empty for none.
    phase : array_like
        Cardiac phase (rad) of each sample of the beat.
    title : str, optional
        Title of the plot. Default 'Mean ECG beat'.
    """

    def __init__(self, ecg_mean, ecg_sd, phase, title=None):
        beat = np.asarray(ecg_mean, dtype=float).ravel()
        ph = np.asarray(phase, dtype=float).ravel()
        sd = np.zeros_like(beat) if ecg_sd is None or np.size(ecg_sd) == 0 else np.asarray(ecg_sd, dtype=float).ravel()
        self.order = np.argsort(ph, kind="stable")
        self.beat, self.ph, self.sd = beat[self.order], ph[self.order], sd[self.order]
        self._beat_original = beat
        self.title = title or "Mean ECG beat"
        self.K = np.zeros((0, 3))
        self.history = []
        self.fit_info = ""
        self.exported = False
        self.closed = False
        self.fig = None
        self._drag = None

    # Model: kernels, parameters and fit
    @property
    def params(self):
        """Current parameters [alpha_1..L, b_1..L, theta_1..L]."""
        return np.concatenate([self.K[:, 0], self.K[:, 1], self.K[:, 2]])

    def result(self):
        """(params, model, error_pct) of the current kernels, in the original sample order."""
        p = self.params
        m_sorted = ecg_gen_from_phase(p, self.ph) if len(self.K) else np.zeros_like(self.ph)
        m = np.empty_like(m_sorted)
        m[self.order] = m_sorted
        e = 100 * np.mean((self._beat_original - m) ** 2) / np.mean(self._beat_original ** 2)
        return p, m, e

    def _push(self):
        """Save the kernel state for undo."""
        self.history.append(self.K.copy())

    def _set_params(self, p):
        """Set the kernels from a parameter vector [alpha_1..L, b_1..L, theta_1..L] (not undoable)."""
        p = np.asarray(p, dtype=float).ravel()
        L = len(p) // 3
        self.K = np.column_stack([p[:L], p[L:2 * L], p[2 * L:]])

    def add_kernel(self, theta, alpha=None, b=0.04):
        """Add a kernel centered at theta (amplitude: the beat at theta by default)."""
        self._push()
        if alpha is None:
            ph, beat = np.asarray(self.ph, dtype=float), np.asarray(self.beat, dtype=float)
            if theta < ph[0]:  # linear extrapolation, as MATLAB interp1(..., 'linear', 'extrap')
                alpha = beat[0] + (theta - ph[0]) * (beat[1] - beat[0]) / (ph[1] - ph[0])
            elif theta > ph[-1]:
                alpha = beat[-1] + (theta - ph[-1]) * (beat[-1] - beat[-2]) / (ph[-1] - ph[-2])
            else:
                alpha = float(np.interp(theta, ph, beat))
        self.K = np.vstack([self.K, [alpha, b, theta]])
        self.fit_info = ""
        self.redraw()

    def move_kernel(self, i, theta, alpha):
        """Move kernel i to center theta and amplitude alpha (the drag start pushed the undo state)."""
        self.K[i, 2], self.K[i, 0] = theta, alpha
        self.fit_info = ""
        self.redraw()

    def scale_width(self, i, factor):
        """Multiply the width of kernel i by factor, keeping at least 1e-3 rad."""
        self._push()
        self.K[i, 1] = max(self.K[i, 1] * factor, 1e-3)
        self.fit_info = ""
        self.redraw()

    def remove_kernel(self, i):
        """Delete kernel i."""
        self._push()
        self.K = np.delete(self.K, i, axis=0)
        self.fit_info = ""
        self.redraw()

    def optimize(self):
        """Least-squares fit of all kernels.

        Widths in [1e-3, pi] rad keep every kernel finite and narrower than the beat; centers
        in [-pi, pi]; amplitudes free.
        """
        if len(self.K) == 0:
            return
        self._push()
        L = len(self.K)
        options = {"lb": np.concatenate([np.full(L, -np.inf), np.full(L, 1e-3), np.full(L, -np.pi)]),
                   "ub": np.concatenate([np.full(L, np.inf), np.full(L, np.pi), np.full(L, np.pi)])}
        p, _, _, info = ecg_beat_fitter_gmm(self.beat, self.ph, self.params, options)
        self._set_params(p)
        self.fit_info = f"fitted ({info['iterations']} iterations)"
        self.redraw()

    def auto(self):
        """Automatic kernel placement and fit (ecg_beat_fitter_gmm_auto_segments)."""
        self._push()
        self._set_params(ecg_beat_fitter_gmm_auto_segments(self.beat, self.ph)[0])
        self.fit_info = "automatic placement"
        self.redraw()

    def undo(self):
        """Restore the kernel state before the last action (no effect when there is none)."""
        if self.history:
            self.K = self.history.pop()
            self.fit_info = ""
            self.redraw()

    def reset(self):
        """Remove all kernels."""
        self._push()
        self.K = np.zeros((0, 3))
        self.fit_info = ""
        self.redraw()

    def export(self):
        """Accept the current kernels and close the window."""
        self.exported = True
        self._close()

    def cancel(self):
        """Discard the result and close the window."""
        self.exported = False
        self._close()

    def _close(self):
        self.closed = True
        if self.fig is not None:
            plt.close(self.fig)

    # Window: axes for the beat and the residual, buttons and the report panel
    def show(self, interactive=True):
        """Create the window (with the buttons and mouse/keyboard handlers when interactive)."""
        self.fig = plt.figure(figsize=(13, 7.5))
        if getattr(self.fig.canvas, "manager", None) is not None:
            self.fig.canvas.manager.set_window_title("ECG beat fitter (sum of Gaussians)")
        self.ax = self.fig.add_axes([0.06, 0.36, 0.66, 0.58])
        self.ax_res = self.fig.add_axes([0.06, 0.08, 0.66, 0.2], sharex=self.ax)
        self.report = self.fig.text(0.76, 0.62, "", family="monospace", fontsize=9, va="top")
        self.fig.text(0.76, 0.08, HELP, family="monospace", fontsize=8, va="bottom", color="0.35")
        self.buttons = []
        if interactive:
            actions = [("Auto", self.auto), ("Optimize", self.optimize), ("Undo", self.undo),
                       ("Reset", self.reset), ("Export", self.export), ("Cancel", self.cancel)]
            for i, (label, fn) in enumerate(actions):
                bax = self.fig.add_axes([0.76 + 0.11 * (i % 2), 0.88 - 0.065 * (i // 2), 0.1, 0.05])
                btn = Button(bax, label)
                btn.on_clicked(lambda _event, fn=fn: fn())
                self.buttons.append(btn)
            canvas = self.fig.canvas
            canvas.mpl_connect("button_press_event", self._on_press)
            canvas.mpl_connect("motion_notify_event", self._on_motion)
            canvas.mpl_connect("button_release_event", self._on_release)
            canvas.mpl_connect("scroll_event", self._on_scroll)
            canvas.mpl_connect("key_press_event", self._on_key)
            canvas.mpl_connect("close_event", lambda _event: setattr(self, "closed", True))
        self.redraw()
        return self.fig

    def redraw(self):
        """Draw the beat with its SD band, each kernel (dashed) with its marker at (center,
        amplitude), the model, the residual and the parameter report (no-op without a window)."""
        if self.fig is None or self.closed:
            return
        _, m, e = self.result()
        m = m[self.order]
        ax, ph, beat, sd = self.ax, self.ph, self.beat, self.sd
        ax.clear()
        if np.any(sd > 0):
            ax.fill_between(ph, beat - sd, beat + sd, color=(0.85, 0.9, 1.0), lw=0)
        ax.plot(ph, beat, "k", lw=1.5, label="beat")
        colors = plt.cm.tab10(np.arange(max(len(self.K), 1)) % 10)
        for i, k in enumerate(self.K):
            ax.plot(ph, ecg_gen_from_phase(k, ph), "--", color=colors[i], lw=1)
            ax.plot(k[2], k[0], "o", ms=9, mfc=colors[i], mec="k", mew=1.5)
        if len(self.K):
            ax.plot(ph, m, "r", lw=2, label="model")
        ax.set_xlim(ph.min(), ph.max())
        lo, hi = np.min(beat - sd), np.max(beat + sd)
        pad = 0.1 * max(hi - lo, np.finfo(float).eps)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_ylabel("Amplitude")
        ax.set_title(self.title)
        ax.grid(True)
        ax.legend(loc="upper left")
        self.ax_res.clear()
        self.ax_res.plot(ph, beat - m, color="0.4")
        self.ax_res.grid(True)
        self.ax_res.set_xlabel("Cardiac phase (rad)")
        self.ax_res.set_ylabel("Residual")
        lines = [f"Kernels: {len(self.K)}", f"Model error: {e:.2f} %", self.fit_info, "",
                 "   alpha      b    theta"]
        lines += [f"{k[0]:8.3f} {k[1]:6.3f} {k[2]:8.3f}" for k in self.K]
        self.report.set_text("\n".join(lines))
        self.fig.canvas.draw_idle()

    # Mouse and keyboard
    def _nearest(self, event):
        """Kernel whose marker is within 3% of the axes range of the pointer, or None."""
        if len(self.K) == 0:
            return None
        xl, yl = self.ax.get_xlim(), self.ax.get_ylim()
        d = np.hypot((self.K[:, 2] - event.xdata) / (xl[1] - xl[0]), (self.K[:, 0] - event.ydata) / (yl[1] - yl[0]))
        i = int(np.argmin(d))
        return i if d[i] < 0.03 else None

    def _toolbar_busy(self):
        """True while a toolbar mode (zoom, pan) owns the mouse clicks."""
        tb = getattr(self.fig.canvas, "toolbar", None)
        return bool(tb is not None and getattr(tb, "mode", ""))

    def _on_press(self, event):
        # Left click: drag the kernel under the pointer or add a new one; right click: delete it
        if event.inaxes is not self.ax or event.xdata is None or self._toolbar_busy():
            return
        i = self._nearest(event)
        if event.button == 1:
            if i is None:
                self.add_kernel(event.xdata)
            else:
                self._push()
                self._drag = i
        elif event.button == 3 and i is not None:
            self.remove_kernel(i)

    def _on_motion(self, event):
        if self._drag is not None and event.inaxes is self.ax and event.xdata is not None:
            self.move_kernel(self._drag, event.xdata, event.ydata)

    def _on_release(self, _event):
        self._drag = None

    def _on_scroll(self, event):
        if event.inaxes is not self.ax or event.xdata is None:
            return
        i = self._nearest(event)
        if i is not None:
            # as MATLAB 1.1^VerticalScrollCount: scrolling down widens, up narrows
            self.scale_width(i, 1.1 if event.button == "down" else 1 / 1.1)

    def _on_key(self, event):
        key = (event.key or "").lower()
        if key == "o":
            self.optimize()
        elif key in ("u", "backspace"):
            self.undo()
        elif key == "r":
            self.reset()
        elif key == "enter":
            self.export()
        elif key == "escape":
            self.cancel()
