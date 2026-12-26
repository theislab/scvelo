import warnings

import numpy as np
from scipy.sparse import csr_matrix

from scvelo.tools.optimization import leastsq_generalized


def test_generalized_fit_without_offsets():
    x = np.array([[1.0, 2.0], [2.0, 3.0], [3.0, 5.0]])
    x2 = np.array([[1.0, 1.0], [2.0, 2.0], [4.0, 3.0]])
    slopes = np.array([1.5, 0.75])
    for convert in (np.asarray, csr_matrix):
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "error", message="Conversion of an array with ndim.*"
            )
            first, second, gamma = leastsq_generalized(
                convert(x), convert(x * slopes), x2, x2 * slopes
            )
        np.testing.assert_allclose(gamma, slopes)
        np.testing.assert_array_equal(first, np.zeros(2))
        np.testing.assert_array_equal(second, np.zeros(2))
