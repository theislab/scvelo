import numpy as np
from scipy.sparse import csr_matrix

from scvelo.core import prod_sum


def test_product_reductions():
    a = np.array([[0.0, 2.0], [3.0, 4.0]])
    b = np.array([[5.0, 1.0], [0.0, 2.0]])
    for left in (a, csr_matrix(a)):
        for right in (b, csr_matrix(b)):
            assert prod_sum(left, right) == 10
            for axis in (None, 0, 1):
                result = prod_sum(left, right, axis=axis)
                np.testing.assert_array_equal(result, (a * b).sum(axis=axis))
