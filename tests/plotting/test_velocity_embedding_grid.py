import numpy as np

from scvelo.plotting.velocity_embedding_grid import compute_velocity_on_grid


def test_float32_stream_grid_spacing():
    x = np.linspace(100, 101, 100, dtype=np.float32).reshape(50, 2)
    grid, _ = compute_velocity_on_grid(
        x, np.ones_like(x), n_neighbors=3, adjust_for_stream=True
    )
    for axis in grid:
        step = (axis[-1] - axis[0]) / (len(axis) - 1)
        assert np.allclose(np.diff(axis), step)
