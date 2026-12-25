"""Shared dipole model settings of the modeling examples (noisy, twa1, twa2, inv_t_wave, vcg_gen_stochastic)."""
import numpy as np

HEART = np.array([-25, 7, 20])  # heart location relative to the navel
ELEC_POS = np.array([[-10, 5, 15], [-10, 11, 24], [-10, 0, 23], [-5, 7, -7], [-5, -1, -5],
                     [-10, 10, 18], [-10, 0, 15], [-10, 10, 15]], dtype=float)
ELEC_NEG = np.array([[-10, 5, 24], [-35, 10, 25], [-10, 10, 24], [0, 0, 0], [0, 0, 0],
                     [-35, 10, 18], [-10, 10, 15], [-10, 10, 24]], dtype=float)

THETA = {"x": [-1.09, -0.83, -0.19, -.07, 0, .06, 0.22, 1.2, 1.42, 1.68, 2.9],
         "y": [-1.1, -0.9, -0.76, -0.11, -.01, 0.065, 0.8, 1.58, 2.9],
         "z": [-1.1, -0.93, -0.7, -.4, -0.15, .095, 1.05, 1.25, 1.55, 2.8]}
ALPHA = {"x": [0.03, .08, -0.13, .85, 1.11, .75, 0.06, 0.1, 0.17, 0.39, .03],
         "y": [0.035, 0.015, -0.019, 0.32, .51, -0.32, 0.04, 0.08, .014],
         "z": [-0.03, -0.14, -0.035, .045, -0.4, .46, -.12, -.2, -.35, -.035]}
B = {"x": [0.0906, 0.1057, 0.0453, 0.0378, 0.0332, 0.0302, 0.0378, 0.6040, 0.3020, 0.1812, .5],
     "y": [0.07, .07, 0.04, 0.055, 0.037, 0.0604, 0.450, 0.3, .5],
     "z": [.03, .12, .04, .4, .045, .05, .8, .4, .2, .4]}

# Dower transform from the Frank XYZ leads to the 12 standard leads (Dower et al., 1980, Table I):
# lead = DOWER @ [x; y; z]; rows I, II, III, aVR, aVL, aVF, V1-V6
LEADS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
DOWER = np.array([[0.632, -0.235, 0.059], [0.235, 1.066, -0.132], [-0.397, 1.301, -0.191],
                  [-0.434, -0.415, 0.037], [0.515, -0.768, 0.125], [-0.081, 1.184, -0.162],
                  [-0.515, 0.157, -0.917], [0.044, 0.164, -1.387], [0.882, 0.098, -1.277],
                  [1.213, 0.127, -0.601], [1.125, 0.127, -0.086], [0.831, 0.076, 0.230]])


def lead_field(k=1.0):
    """Dipole-to-electrode lead field matrix H (channels x 3)."""
    def term(e):
        d = e - HEART
        return (e - HEART) / np.sqrt(np.sum(d ** 2)) ** 3
    return k * np.array([term(p) - term(n) for p, n in zip(ELEC_POS, ELEC_NEG)])


def add_noise(s0, noise, snr):
    """s0 + noise scaled per channel to the given SNR (dB)."""
    g = np.sqrt(np.sum(s0 ** 2, axis=1)) / np.sqrt(np.sum(noise ** 2, axis=1)) / np.sqrt(10 ** (snr / 10))
    return s0 + g[:, None] * noise
