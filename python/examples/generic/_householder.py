"""Householder reflection used by the triangularization examples."""
import numpy as np


def householder(a, v):
    """Reflection H = I - 2 u u' mapping a onto the direction v (unit vector)."""
    alpha = np.sqrt(a @ a)                    # first square root
    mu = np.sqrt(2 * alpha * (alpha - v @ a))  # second square root
    u = (a - alpha * v) / mu
    return np.eye(len(a)) - 2 * np.outer(u, u)


A = np.array([[6, 5, -1, 4], [5, 22, 3, 2], [-1, 3, 37, 5], [4, 2, 5, 10]], dtype=float)
