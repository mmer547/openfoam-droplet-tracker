"""Frictionless elastic reflection from a stationary wall."""
import numpy as np


def reflect_outward(vectors, normals):
    """Reverse outward normal components. Normals need not be normalized."""
    projection = np.sum(vectors * normals, axis=1) / np.sum(normals * normals, axis=1)
    return vectors - (2 * np.maximum(projection, 0))[:, None] * normals
