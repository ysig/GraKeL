"""The values of the random walk kernels, mainly on directed graphs, and the kernels that need undirected ones."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
from fractions import Fraction
from itertools import product
from math import comb
from math import exp
from math import factorial

import numpy as np
import numpy.testing as npt

from grakel.kernels import CoreFramework
from grakel.kernels import MultiscaleLaplacian
from grakel.kernels import RandomWalk
from grakel.kernels import RandomWalkLabeled

import pytest


def test_random_walk_directed_values():
    """Walks follow the direction of the edges."""
    # A walk of every length starts at each of the 3 vertices of the cycle. The
    # path has 3 walks without a step, 2 with one step and 1 with two steps.
    labels = {0: 'x', 1: 'x', 2: 'x'}
    cycle = [{0: [1], 1: [2], 2: [0]}, labels]
    path = [{0: [1], 1: [2]}, labels]
    a = 0.1
    for params, values in [
            ({}, (9/(1 - a), 9 + 6*a + 3*a**2, 9 + 4*a + a**2)),
            ({'p': 1}, (9 + 9*a, 9 + 6*a, 9 + 4*a)),
            ({'kernel_type': 'exponential'}, (9*exp(a), 9 + 6*a + 3*a**2/2, 9 + 4*a + a**2/2))]:
        cycles, both, paths = values
        for kernel in (RandomWalk, RandomWalkLabeled):
            K = kernel(lamda=a, **params).fit_transform([cycle, path])
            npt.assert_allclose(K, [[cycles, both], [both, paths]], rtol=1e-10)


def sum_over_walks(g, h, labeled, mu):
    """Add up mu[k] times the walks of length k in the product graph of g and h."""
    (A, x), (B, y) = g, h
    W = np.kron(A, B)
    if labeled:
        same = np.array([x[i] == y[j] for i, j in product(range(len(A)), range(len(B)))])
        W = W * np.outer(same, same)
    kernel, walks = 0., np.ones(len(W))
    for m in mu:
        kernel += m*walks.sum()
        walks = W.dot(walks)
    return kernel


@pytest.mark.parametrize('labeled', [False, True])
@pytest.mark.parametrize('kernel_type, p', [('geometric', None), ('geometric', 3),
                                            ('exponential', None), ('exponential', 3)])
def test_random_walk_directed(kernel_type, p, labeled):
    """On directed graphs, all variants are the sum over walks that defines them."""
    rs = np.random.RandomState(0)
    graphs = []
    for n in (3, 4, 5, 6, 7, 5, 6, 4, 6, 7):
        A = (rs.rand(n, n) < 0.4).astype(float)
        np.fill_diagonal(A, 0)
        graphs.append([A, dict(enumerate(rs.choice(['x', 'y'], n).tolist()))])
    graphs[1][0] = np.maximum(graphs[1][0], graphs[1][0].T)  # undirected
    graphs[4][0] *= rs.rand(7, 7)                            # with weights
    graphs[5][0] = np.triu(graphs[5][0])                     # acyclic: all eigenvalues are 0
    train, test = graphs[:7], graphs[7:]

    lamda = 0.1
    mu = [lamda**k / (factorial(k) if kernel_type == 'exponential' else 1)
          for k in range(150 if p is None else p + 1)]
    kernel = RandomWalkLabeled if labeled else RandomWalk
    for method_type in ('fast', 'baseline'):
        rw_kernel = kernel(lamda=lamda, method_type=method_type, kernel_type=kernel_type, p=p)
        for K, rows in [(rw_kernel.fit_transform(train), train), (rw_kernel.transform(test), test)]:
            assert rw_kernel._lamda == lamda
            npt.assert_allclose(K, [[sum_over_walks(g, h, labeled, mu) for h in train] for g in rows],
                                rtol=1e-10)


@pytest.mark.parametrize('kernel_type, p', [('geometric', 3), ('exponential', None), ('exponential', 3)])
def test_random_walk_repeated_eigenvalues(kernel_type, p):
    """The spectral method is right for graphs with many symmetries."""
    # 3 cycles with 5 vertices, and 3 stars with 4 leaves
    cycle = np.roll(np.eye(5), 1, axis=1)
    star = np.zeros((5, 5))
    star[0, 1:] = 1
    rs = np.random.RandomState(0)
    graphs = []
    for A in (np.kron(np.eye(3), cycle + cycle.T), np.kron(np.eye(3), star + star.T)):
        # the numbering of the vertices does not matter
        for order in (rs.permutation(15) for _ in range(5)):
            graphs.append([A[order][:, order], {}])

    lamda = 0.1
    mu = [lamda**k / (factorial(k) if kernel_type == 'exponential' else 1)
          for k in range(100 if p is None else p + 1)]
    K = RandomWalk(lamda=lamda, kernel_type=kernel_type, p=p).fit_transform(graphs)
    npt.assert_allclose(K, [[sum_over_walks(g, h, False, mu) for h in graphs] for g in graphs], rtol=1e-10)


@pytest.mark.parametrize('kernel', [RandomWalk, RandomWalkLabeled])
def test_random_walk_directed_lamda(kernel):
    """Directed graphs for which lamda is large."""
    # In an acyclic graph with an edge between all vertices, a walk with k
    # steps is a choice of k + 1 vertices. The sum is finite for every lamda.
    n = 30
    acyclic = [np.triu(np.ones((n, n)), 1), dict.fromkeys(range(n), 'x')]
    order = np.random.RandomState(0).permutation(n)
    acyclic[0] = acyclic[0][order][:, order]
    npt.assert_allclose(kernel(lamda=1.).fit_transform([acyclic]),
                        n**2 + sum(comb(n, k)**2 for k in range(2, n + 1)), rtol=1e-10)

    # Beyond the limit, where only transform can end up, there is no sum over
    # walks. As for undirected graphs, there is a warning, and both methods
    # still solve the same linear system.
    cycle = [np.roll(np.eye(3), 1, axis=1), dict.fromkeys(range(3), 'x')]
    dense = [np.ones((4, 4)) - np.eye(4), dict.fromkeys(range(4), 'x')]
    dense[0][0, 1] = 0
    K = []
    for method_type in ('fast', 'baseline'):
        rw_kernel = kernel(lamda=0.5, method_type=method_type).fit([cycle])
        with pytest.warns(RuntimeWarning, match='no longer converges'):
            K.append(rw_kernel.transform([dense, cycle]))
    npt.assert_allclose(*K, rtol=1e-6)


def row_of_cycles(cycles):
    """Cycles with 2 vertices, and an edge from each one to the next one."""
    n = 2*cycles
    A = np.zeros((n, n))
    A[range(n), [i ^ 1 for i in range(n)]] = 1
    A[range(0, n - 2, 2), range(2, n, 2)] = 1
    order = np.random.RandomState(0).permutation(n)
    return [A[order][:, order], dict.fromkeys(range(n), 'x')]


@pytest.mark.parametrize('kernel', [RandomWalk, RandomWalkLabeled])
@pytest.mark.parametrize('method_type', ['fast', 'baseline'])
@pytest.mark.parametrize('lamda', [0.9, 0.995, 0.99999])
def test_random_walk_directed_near_limit(kernel, method_type, lamda):
    """Up to the limit of lamda, which is 1 here, the values are right even if very long walks count."""
    graph = row_of_cycles(15)
    walks, x = [], np.ones(30, dtype=object)
    for _ in range(60):
        walks.append(int(x.sum())**2)
        x = graph[0].astype(int).dot(x)

    # The number of pairs of walks with 2m steps, or with 2m + 1, is a
    # polynomial in m. So the exact sum over all m follows from its differences.
    exact, z = 0, Fraction(lamda)**2
    for start in (0, 1):
        differences = walks[start::2]
        for j in range(29):
            exact += Fraction(lamda)**start * differences[0] * z**j / (1 - z)**(j + 1)
            differences = [b - a for a, b in zip(differences, differences[1:])]
        assert differences == [0]

    rw_kernel = kernel(lamda=lamda, method_type=method_type)
    npt.assert_allclose(rw_kernel.fit_transform([graph]), float(exact), rtol=1e-8)
    assert rw_kernel._lamda == lamda


def test_random_walk_near_limit_large():
    """With labels, large graphs are the only ones that cannot be calculated in this case."""
    graph = row_of_cycles(23)
    with pytest.warns(RuntimeWarning, match='not reliable'):
        RandomWalkLabeled(lamda=0.9999).fit_transform([graph])

    # Without labels, there is no limit for the size. But this value is larger
    # than any float.
    assert RandomWalk(lamda=1 - 1e-8).fit_transform([graph]) == np.inf


@pytest.mark.parametrize('kernel', [RandomWalk, RandomWalkLabeled])
@pytest.mark.parametrize('share', [0.9, 0.99, 0.9999])
def test_random_walk_undirected_near_limit(kernel, share):
    """Up to the limit of lamda, the solver takes as many steps as it needs."""
    n = 100
    path = np.eye(n, k=1) + np.eye(n, k=-1)
    w, v = np.linalg.eigh(path)
    lamda, weights = share/w.max()**2, v.sum(axis=0)**2
    exact = weights.dot(1/(1 - lamda*np.outer(w, w))).dot(weights)
    K = kernel(lamda=lamda).fit_transform([[path, dict.fromkeys(range(n), 'x')]])
    npt.assert_allclose(K, exact, rtol=1e-9)


@pytest.mark.parametrize('kernel', [RandomWalk, RandomWalkLabeled])
@pytest.mark.parametrize('steps', [[-5, -4, -3, -2, -1, 1, 2, 3, 4, 5], range(1, 11)], ids=['undirected', 'directed'])
def test_random_walk_lamda_at_limit(kernel, steps):
    """If lamda is exactly at the limit, it is lowered in spite of rounding errors."""
    # A ring with 10 edges from every vertex, so the limit is 1/10^2. The
    # rounding errors depend on the order of the vertices.
    n = 20
    ring = sum(np.roll(np.eye(n), k, axis=1) for k in steps)
    rng = np.random.RandomState(0)
    for _ in range(20):
        order = rng.permutation(n)
        with pytest.warns(RuntimeWarning, match='Using lamda=0.009 instead'):
            K = kernel(lamda=0.01).fit_transform([[ring[order][:, order], dict.fromkeys(range(n), 'x')]])
        npt.assert_allclose(K, n**2/(1 - 0.9), rtol=1e-9)


@pytest.mark.parametrize('kernel', [RandomWalk, RandomWalkLabeled])
def test_random_walk_second_fit(kernel):
    """If a fit has to lower lamda, the next one starts from the original value again."""
    dense = [np.ones((8, 8)) - np.eye(8), dict.fromkeys(range(8), 'x')]
    ring = [np.roll(np.eye(5), 1, axis=1) + np.roll(np.eye(5), -1, axis=1), dict.fromkeys(range(5), 'x')]
    rw_kernel = kernel()
    with pytest.warns(RuntimeWarning, match='Using lamda='):
        rw_kernel.fit([dense])
    # Each vertex of the ring starts 2^k walks with k steps
    npt.assert_allclose(rw_kernel.fit_transform([ring]), 25/(1 - 0.1*2*2))


@pytest.mark.parametrize('kernel, x, y', [(CoreFramework(), 'x', 'y'),
                                          (MultiscaleLaplacian(P=2), [1., 0.], [0., 1.])])
def test_undirected_only(kernel, x, y):
    """Directed graphs raise an error if the paper only defines undirected ones."""
    labels = {0: x, 1: y, 2: y}
    undirected = [{0: [1, 2], 1: [0], 2: [0]}, labels]
    directed = [{0: [1, 2], 1: [0]}, labels]
    with pytest.raises(ValueError, match='undirected graphs, but the graph on index 0 is directed'):
        kernel.fit_transform([directed])
    kernel.fit([undirected])
    with pytest.raises(ValueError, match='undirected graphs, but the graph on index 1 is directed'):
        kernel.transform([undirected, directed])
