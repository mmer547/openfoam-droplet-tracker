"""Normal restitution and tangential damping at a stationary boundary."""
import numpy as np


def reflect_outward(vectors, normals, restitution=1., tangential_damping=0.):
    """Apply OpenFOAM localInteraction's rebound rule for a stationary patch."""
    projection = np.sum(vectors * normals, axis=1) / np.sum(normals * normals, axis=1)
    result = vectors - ((1 + restitution) * np.maximum(projection, 0))[:, None] * normals
    if tangential_damping:
        result -= tangential_damping * (vectors - projection[:, None]*normals)
    return result
