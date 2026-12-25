"""Symmetric 2 x 2 Schur decomposition (Golub & Van Loan) used by the Jacobi examples."""
import numpy as np


def sym_schur2(App, Aqq, Apq):
    """(c, s) of the Jacobi rotation zeroing Apq."""
    if Apq == 0:
        return 1.0, 0.0
    tau = (Aqq - App) / (2 * Apq)
    t = 1 / (tau + np.sqrt(1 + tau ** 2)) if tau >= 0 else -1 / (-tau + np.sqrt(1 + tau ** 2))
    c = 1 / np.sqrt(1 + t ** 2)
    return c, t * c


def rotation(N, i, j, c, s):
    Uk = np.eye(N)
    Uk[i, i], Uk[i, j], Uk[j, i], Uk[j, j] = c, s, -s, c
    return Uk


A = np.array([[6, 5, -1, 4], [5, 22, 3, 2], [-1, 3, 37, 5], [4, 2, 5, 10]], dtype=float)
