"""Tests for the values of the Lovasz theta and the SVM theta kernel."""
# License: BSD 3 clause
from itertools import product

import numpy as np
import numpy.testing as npt

from grakel.kernels.svm_theta import _calculate_svm_theta_
from grakel.tools import sample_subsets

try:
    import cvxopt
except ImportError:
    cvxopt = None


def random_graphs(sizes):
    """Draw a sparse, a medium and a dense graph of each size."""
    rng = np.random.RandomState(0)
    for n, p in product(sizes, (.2, .5, .8)):
        A = np.triu(rng.rand(n, n) < p, 1).astype(float)
        yield A + A.T


def test_svm_theta_alphas():
    """The alphas maximize 2*sum(a) - a'Ka."""
    for A in random_graphs([2, 3, 4, 5, 6, 7, 8, 9, 10, 60]):
        n = len(A)
        K = A/max(-np.linalg.eigvalsh(A)[0], 1e-5) + np.eye(n)
        a = _calculate_svm_theta_(A)

        # K has no negative eigenvalues, so these conditions are sufficient
        gradient = K.dot(a) - 1
        assert a.min() >= 0 and gradient.min() > -1e-4
        npt.assert_allclose(a*gradient, 0, atol=1e-4)

        if cvxopt is not None:
            # Minimizes a'Ka/2 - sum(a), where -a <= 0
            solution = cvxopt.solvers.qp(cvxopt.matrix(K), cvxopt.matrix(-1., (n, 1)),
                                         cvxopt.matrix(-np.eye(n)), cvxopt.matrix(0., (n, 1)))
            npt.assert_allclose(np.sum(a), -2*solution['primal objective'], rtol=1e-4)

        # Another numbering of the vertices gives the same alphas
        order = np.random.RandomState(0).permutation(n)
        npt.assert_allclose(_calculate_svm_theta_(A[np.ix_(order, order)]), a[order], atol=1e-8)


def test_sample_subsets():
    """All sizes get the same number of subsets, or all that there are."""
    rng = np.random.RandomState(0)
    subsets = sample_subsets(30, (2, 8), 50, rng)
    assert [level.shape for level in subsets] == [(8, 2), (7, 3), (7, 4), (7, 5), (7, 6), (7, 7), (7, 8)]
    for level in subsets:
        assert all(len(set(subset)) == len(subset) for subset in level)
        assert level.min() >= 0 and level.max() < 30

    # Fewer samples than sizes
    assert [len(level) for level in sample_subsets(30, (2, 8), 3, rng)] == [1, 1, 1, 0, 0, 0, 0]

    # There are 4 subsets of 3 elements, 1 of 4 elements and none of 5
    subsets = sample_subsets(4, (3, 5), 50, rng)
    npt.assert_array_equal(subsets[0], [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
    npt.assert_array_equal(subsets[1], [[0, 1, 2, 3]])
    assert subsets[2].shape == (0, 5)
