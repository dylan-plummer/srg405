"""verify() extracted verbatim from spread_delete.py (construction_frontier_20261117), the only part five_fibres405.py uses."""

import numpy as np


def verify(adjacency, parameters):
    v, k, lam, mu = parameters
    identity = np.eye(v, dtype=np.int64)
    assert adjacency.shape == (v, v)
    assert not adjacency.diagonal().any()
    assert np.array_equal(adjacency, adjacency.T)
    assert np.isin(adjacency, [0, 1]).all()
    assert (adjacency.sum(1) == k).all()
    assert np.array_equal(adjacency @ adjacency, (k - mu) * identity + (lam - mu) * adjacency + mu)
