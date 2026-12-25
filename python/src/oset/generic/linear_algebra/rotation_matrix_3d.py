"""
rotation_matrix_3d - 3D rotation matrix from rotation angles around the x, y and z axes.

Revision History:
    2006: First release.
    2023: Documented and renamed from deprecated version Rotate3D.
    2026: Python port.

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def rotation_matrix_3d(theta_x, theta_y, theta_z):
    """3D rotation matrix from rotation angles around the x, y and z axes.

    Returns the composite rotation R = Rx @ Ry @ Rz, with the elementary
    rotations::

        Rx = [[1, 0, 0], [0, cx, sx], [0, -sx, cx]]
        Ry = [[cy, 0, -sy], [0, 1, 0], [sy, 0, cy]]
        Rz = [[cz, sz, 0], [-sz, cz, 0], [0, 0, 1]]

    (c = cos, s = sin of the corresponding angle). Each elementary matrix is
    the coordinate (passive) rotation: Rx @ v gives the coordinates of a fixed
    vector v in axes rotated by theta_x around x (counterclockwise seen from
    +x), which is the same as rotating v by -theta_x. Its transpose is the
    active rotation of v by +theta_x. R is orthogonal with det(R) = +1. A
    typical use is rotating the dipole or vectorcardiogram axes of an ECG
    model relative to the body (torso) axes.

    Parameters
    ----------
    theta_x : float
        Rotation angle around the x axis, i.e. in the y-z plane (radians).
    theta_y : float
        Rotation angle around the y axis, i.e. in the x-z plane (radians).
    theta_z : float
        Rotation angle around the z axis, i.e. in the x-y plane (radians).

    Returns
    -------
    R : ndarray
        3 x 3 rotation matrix Rx @ Ry @ Rz (applied to a column vector v as
        R @ v, the z rotation acts first).
    """
    # Elementary coordinate (passive) rotations around the x, y and z axes
    cx, sx = np.cos(theta_x), np.sin(theta_x)
    cy, sy = np.cos(theta_y), np.sin(theta_y)
    cz, sz = np.cos(theta_z), np.sin(theta_z)
    Rx = np.array([[1, 0, 0], [0, cx, sx], [0, -sx, cx]])
    Ry = np.array([[cy, 0, -sy], [0, 1, 0], [sy, 0, cy]])
    Rz = np.array([[cz, sz, 0], [-sz, cz, 0], [0, 0, 1]])
    # Composite rotation: z first, then y, then x
    return Rx @ Ry @ Rz
