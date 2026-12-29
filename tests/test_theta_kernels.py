"""Tests for the values of the Lovasz theta and the SVM theta kernel."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import sys

from itertools import combinations
from itertools import product
from math import comb

import numpy as np
import numpy.testing as npt

from grakel.kernels import LovaszTheta
from grakel.kernels import SvmTheta
from grakel.kernels.lovasz_theta import _calculate_lovasz_embeddings_
from grakel.kernels.lovasz_theta import _calculate_lovasz_labelling_
from grakel.kernels.lovasz_theta import _minimum_cone_
from grakel.kernels.svm_theta import _calculate_svm_theta_
from grakel.tools import distribute_samples
from grakel.tools import sample_subsets

import pytest

try:
    import cvxopt
except ImportError:
    cvxopt = None

needs_cvxopt = pytest.mark.skipif(cvxopt is None, reason="cvxopt is not installed")
fails_on_windows = pytest.mark.xfail(
    condition=sys.platform.startswith("win"),
    reason="See https://github.com/ysig/GraKeL/pull/83#issuecomment-1267069069"
)
both_kernels = pytest.mark.parametrize("kernel", [
    SvmTheta, pytest.param(LovaszTheta, marks=[needs_cvxopt, fails_on_windows])])


def cycle(n):
    """Write the adjacency matrix of a cycle."""
    A = np.eye(n, k=1) + np.eye(n, k=1-n)
    return A + A.T


def random_graphs(sizes):
    """Draw a sparse, a medium and a dense graph of each size."""
    rng = np.random.RandomState(0)
    for n, p in product(sizes, (.2, .5, .8)):
        A = np.triu(rng.rand(n, n) < p, 1).astype(float)
        yield A + A.T


def cosine_of_smallest_cone(U):
    """Find the smallest cone around the columns of U with cvxopt."""
    # The center c of the cone has the largest t for which all c'u >= t. So
    # w = c/t is the shortest vector for which all w'u >= 1, of length 1/t.
    d, n = U.shape
    solution = cvxopt.solvers.qp(cvxopt.matrix(np.eye(d)), cvxopt.matrix(0., (d, 1)),
                                 cvxopt.matrix(-U.T), cvxopt.matrix(-1., (n, 1)))
    return (2*solution['primal objective'])**-.5


@both_kernels
def test_theta_of_known_graphs(kernel):
    """The subset of all vertices has the theta number of the graph."""
    graphs = [np.zeros((5, 5)), 1 - np.eye(5), cycle(5)]
    theta = np.array([5, 1, np.sqrt(5)])
    # LovaszTheta takes the cosine of the cone, which is 1/sqrt(theta)
    values = theta if kernel is SvmTheta else theta**-.5
    K = kernel(subsets_size_range=(5, 5)).fit_transform([[A] for A in graphs])
    npt.assert_allclose(K, np.outer(values, values), rtol=1e-4)


def test_svm_theta_all_sizes_count():
    """Every size of subsets counts, however large the graph is."""
    # Without edges, d vertices have the value d. The sum of d*d is 29 for
    # the sizes 2 to 4 and 203 for the sizes 2 to 8.
    K = SvmTheta().fit_transform([[np.zeros((n, n))] for n in (4, 8, 30)])
    npt.assert_allclose(K, [[29, 29, 29], [29, 203, 203], [29, 203, 203]], rtol=1e-4)


def linear(x, y):
    """Multiply, like the default base kernels."""
    return x*y


def gaussian(x, y):
    """Compare with a gaussian base kernel."""
    return np.exp(-(x - y)**2)


def test_svm_theta_metric():
    """The metric compares each pair of subsets of the same size."""
    graphs = [[np.zeros((3, 3))], [1 - np.eye(4)], [cycle(5)]]
    # The values of the subsets of 1 and of 2 vertices
    values = [([1], [2]), ([1/4], [2/4]), ([1/np.sqrt(5)], [2/np.sqrt(5)])]

    for params, metric in (({}, linear), ({"metric": linear}, linear), ({"metric": gaussian}, gaussian)):
        expected = [[sum(np.mean([metric(a, b) for a in s for b in t]) for s, t in zip(x, y))
                     for y in values] for x in values]
        # These are enough samples to take every subset once
        settings = dict(subsets_size_range=(1, 2), n_samples=20)
        npt.assert_allclose(SvmTheta(**settings, **params).fit_transform(graphs), expected, rtol=1e-4)

        # A fitted kernel can still change its metric
        fitted = SvmTheta(**settings).fit(graphs)
        npt.assert_allclose(fitted.set_params(**params).fit_transform(graphs), expected, rtol=1e-4)


@needs_cvxopt
@fails_on_windows
def test_lovasz_theta_as_in_the_code_of_the_authors():
    """The kernel values are those of `mec_kernel.m`, for the same subsets.

    There are two differences: the cones are the smallest ones, and the set of
    all vertices only counts if its size is in the range.
    """
    graphs = list(random_graphs([1, 2, 5, 8, 9, 14]))
    rng = np.random.RandomState(0)
    values = list()
    for A in graphs:
        n = len(A)
        U = _calculate_lovasz_labelling_(*_calculate_lovasz_embeddings_(A), 15)

        # Each size gets samples for the number of its subsets, starting from 1
        maxd = min(8, n)
        w = [comb(n, d) for d in range(1, maxd + 1)]
        smpls = [50*c//sum(w) for c in w]
        for r in range(50 - sum(smpls)):
            smpls[r % maxd] += 1

        values.append(dict())
        for d in range(2, maxd + 1):
            subsets = [rng.permutation(n)[:d] for _ in range(smpls[d-1])] if d < n else [np.arange(n)]
            if len(subsets) > 0:
                values[-1][d] = [cosine_of_smallest_cone(U[:, subset]) for subset in subsets]

    for params, base_kernel in (({}, linear), ({"base_kernel": gaussian}, gaussian)):
        expected = [[sum(np.mean([base_kernel(a, b) for a in x[d] for b in y[d]]) for d in x if d in y)
                     for y in values] for x in values]
        K = LovaszTheta(random_state=0, **params).fit_transform([[A] for A in graphs])
        npt.assert_allclose(K, expected, rtol=1e-4)

        # A fitted kernel can still change its base kernel
        fitted = LovaszTheta(random_state=1).fit([[A] for A in graphs])
        npt.assert_allclose(fitted.set_params(random_state=0, **params).fit_transform([[A] for A in graphs]), K)


@both_kernels
def test_directed_graphs(kernel):
    """The direction and the weights of edges and self loops are ignored."""
    # A directed cycle of 3 vertices, and an edge to one of them
    A = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [1, 0, 0, 0], [0, 0, 1, 0]])
    graphs = [A + A.T, A, A.T, np.triu(A + A.T), np.tril(A + A.T), A + np.eye(4), .5*A]
    # With the same seed, all of them get the same subsets
    K = [kernel(subsets_size_range=(1, 4), random_state=0).fit_transform([[B]]) for B in graphs]
    npt.assert_allclose(K, np.full((len(graphs), 1, 1), K[0]))


@both_kernels
def test_negative_weights(kernel):
    """The paper has no weights, so negative ones count as in earlier versions."""
    # They are edges in LovaszTheta, but not in SvmTheta
    expected = 25 if kernel is SvmTheta else 1/np.sqrt(5)
    K = kernel(subsets_size_range=(5, 5)).fit_transform([[-cycle(5)]])
    npt.assert_allclose(K, [[expected]], rtol=1e-4)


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


def test_svm_theta_large_graphs():
    """The faster method for large graphs gives the same theta number."""
    for n in (128, 129, 200):
        path = np.eye(n, k=1)
        tree = np.zeros((n, n))
        tree[(np.arange(1, n) - 1)//2, np.arange(1, n)] = 1
        for A in [np.zeros((n, n)), path + path.T, tree + tree.T] + list(random_graphs([n])):
            theta = np.sum(_calculate_svm_theta_(A))
            K = SvmTheta(subsets_size_range=(n, n)).fit_transform([[A]])
            npt.assert_allclose(K, [[theta**2]], rtol=1e-3)


@needs_cvxopt
@fails_on_windows
def test_lovasz_theta_cones():
    """The cones are the smallest that enclose the vectors."""
    rng = np.random.RandomState(0)
    for _ in range(200):
        d, n = rng.randint(2, 10, size=2)
        U = rng.rand(d, n)
        U /= np.linalg.norm(U, axis=0)
        npt.assert_allclose(_minimum_cone_(U), cosine_of_smallest_cone(U), rtol=1e-5)


@needs_cvxopt
@fails_on_windows
def test_lovasz_theta_representation():
    """The vectors of the vertices are an optimal orthonormal representation."""
    for A in random_graphs([3, 4, 5, 6]):
        n = len(A)
        X, theta = _calculate_lovasz_embeddings_(A)
        U = _calculate_lovasz_labelling_(X, theta, n + 1)
        G = U.T.dot(U)
        npt.assert_allclose(G.diagonal(), 1, atol=1e-6)
        npt.assert_allclose(G[A + np.eye(n) == 0], 0, atol=1e-6)

        # Lemma 1 of the paper: 1/t^2 of a subset is between the theta numbers
        # of its subgraph and of the graph
        for size in range(1, n + 1):
            for subset in combinations(range(n), size):
                value = _minimum_cone_(U[:, subset])**-2
                _, theta_subgraph = _calculate_lovasz_embeddings_(A[np.ix_(subset, subset)])
                assert theta_subgraph - 1e-5 < value < theta + 1e-5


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


def test_distribute_samples():
    """Sizes with more subsets get more samples, as in the code of the authors."""
    assert distribute_samples(18, (2, 8), 50) == {2: 1, 3: 1, 4: 1, 5: 4, 6: 8, 7: 14, 8: 20}
    # The 3 that are left over go to the sizes 1, 2 and 3
    assert distribute_samples(18, (5, 8), 50) == {5: 4, 6: 8, 7: 14, 8: 20}
    assert distribute_samples(3, (4, 8), 50) == {}
