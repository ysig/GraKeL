"""Tests for the kernel sub-module."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import os
import sys
import numpy as np

from inspect import signature
from itertools import combinations, permutations, product
from math import comb
from math import exp
from math import factorial
from time import time
from warnings import warn

import numpy.testing as npt
from numpy.testing import assert_array_less

from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigs

from sklearn.model_selection import train_test_split

from grakel.datasets import fetch_dataset
from grakel.datasets import get_dataset_info
from grakel.datasets.base import read_data

from grakel.kernels import GraphletSampling
from grakel.kernels import RandomWalk
from grakel.kernels import RandomWalkLabeled
from grakel.kernels import ShortestPath
from grakel.kernels import ShortestPathAttr
from grakel.kernels import WeisfeilerLehman
from grakel.kernels import WeisfeilerLehmanOptimalAssignment
from grakel.kernels import NeighborhoodHash
from grakel.kernels import PyramidMatch
from grakel.kernels import SubgraphMatching
from grakel.kernels import NeighborhoodSubgraphPairwiseDistance
from grakel.kernels import LovaszTheta
from grakel.kernels import SvmTheta
from grakel.kernels import OddSth
from grakel.kernels import Propagation
from grakel.kernels import PropagationAttr
from grakel.kernels import HadamardCode
from grakel.kernels import MultiscaleLaplacian
from grakel.kernels import VertexHistogram
from grakel.kernels import EdgeHistogram
from grakel.kernels import GraphHopper
from grakel.kernels import CoreFramework
from grakel.kernels._c_functions import ConSubg
from grakel.kernels._isomorphism import Graph as bGraph

import pytest

is_windows = sys.platform.lower().startswith("win")

global verbose, main, development

fdir = os.path.dirname(__file__)

default_eigvalue_precision = float("-1e-5")

# Mark optional dependencies
cvxopt = True
try:
    import cvxopt
except ImportError:
    cvxopt = False



def test_weisfeiler_lehman_sink_node():
    """A node with no outgoing edges must not break relabelling (issue #119)."""
    from grakel import Graph
    from grakel.kernels import WeisfeilerLehman

    # node 2 is a sink, so it is absent from the edge dictionary
    sink = Graph({0: [1, 2], 1: [2], 2: []},
                 node_labels={0: 'A', 1: 'B', 2: 'C'})
    other = Graph({0: [1], 1: [2], 2: []},
                  node_labels={0: 'A', 1: 'B', 2: 'C'})

    wl = WeisfeilerLehman(n_iter=3, normalize=True)
    K = wl.fit_transform([sink, other])
    assert K.shape == (2, 2)
    npt.assert_array_almost_equal(np.diag(K), np.ones(2))

    # and through the transform path as well
    wl = WeisfeilerLehman(n_iter=3, normalize=True).fit([sink])
    assert wl.transform([other]).shape == (1, 1)


def test_weisfeiler_lehman_with_nspd_base_kernel():
    """NSPD has to survive being used as a WL base kernel (issue #120)."""
    from grakel import Graph
    from grakel.kernels import WeisfeilerLehman
    from grakel.kernels import NeighborhoodSubgraphPairwiseDistance

    def graphs(n):
        return [Graph({0: [1], 1: [0, 2], 2: [1]},
                      node_labels={0: 'A', 1: 'B', 2: 'C'},
                      edge_labels={(0, 1): 'x', (1, 0): 'x',
                                   (1, 2): 'y', (2, 1): 'y'})
                for _ in range(n)]

    wl = WeisfeilerLehman(
        n_iter=2, normalize=True,
        base_graph_kernel=NeighborhoodSubgraphPairwiseDistance)

    K = wl.fit_transform(graphs(3))
    assert K.shape == (3, 3)
    npt.assert_array_almost_equal(np.diag(K), np.ones(3))
    assert wl.transform(graphs(2)).shape == (2, 3)

    # the base kernel on its own returns one diagonal entry per graph
    nspd = NeighborhoodSubgraphPairwiseDistance().fit(graphs(4))
    assert np.asarray(nspd.diagonal()).shape == (4,)


if __name__ == '__main__':
    import argparse
    # Create an argument parser for the installer of pynauty
    parser = argparse.ArgumentParser(description='A test file for all kernels')

    parser.add_argument(
        '--verbose',
        help='print kernels with their outputs on stdout',
        action="store_true")
    parser.add_argument(
        '--problematic',
        help='allow execution of problematic test cases in development',
        action="store_true")
    parser.add_argument(
        '--slow',
        help='allow execution of slow test cases in development',
        action="store_true")
    parser.add_argument(
        '--ignore_warnings',
        help='ignore warnings produced by kernel executions',
        action="store_true")

    parser.add_argument(
        '--time',
        help='time the kernel computation (has effect only on verbose)',
        action="store_true")
    parser.add_argument(
        '--dataset',
        help='choose the dataset for tests requiring node/edge labels',
        type=str,
        default="MUTAG"
    )

    parser.add_argument(
        '--dataset_attr',
        help='choose the dataset for tests requiring node attributes',
        type=str,
        default="Cuneiform"
    )

    parser.add_argument('--normalize', help='normalize the kernel output',
                        action="store_true")

    meg = parser.add_mutually_exclusive_group()
    meg.add_argument(
        '--develop',
        help='execute only tests connected with current development',
        action="store_true")
    meg.add_argument(
        '--all',
        help='execute all tests',
        action="store_true")
    meg.add_argument(
        '--main',
        help='execute the main tests [default]',
        action="store_true")

    args = parser.parse_args()

    verbose = bool(args.verbose)
    if args.all:
        main, develop = True, True
    elif args.develop:
        main, develop = False, True
    else:
        main, develop = True, False
    problematic = bool(args.problematic)
    slow = bool(args.slow)

    if bool(args.ignore_warnings):
        import warnings
        warnings.filterwarnings('ignore', category=UserWarning)

    normalize = bool(args.normalize)
    time_kernel = bool(args.time)
    dataset_name = args.dataset
    dataset_attr_name = args.dataset_attr

else:
    import warnings
    warnings.filterwarnings('ignore', category=UserWarning)
    main, develop, problematic, slow = True, False, False, False
    normalize, verbose, time_kernel = False, False, False
    dataset_name = "MUTAG"
    dataset_attr_name = "Cuneiform"

# consistency check for the dataset
dinfo = get_dataset_info(dataset_name)
if dinfo is None:
    raise TypeError('dataset not found')
elif not dinfo["nl"] and not dinfo["el"]:
    raise TypeError('dataset must have either node and edge labels')

# consistency check for the attribute dataset
dinfo_attr = get_dataset_info(dataset_attr_name)
if dinfo is None:
    raise TypeError('dataset for attributes not found')
elif not dinfo_attr["nl"] and not dinfo_attr["el"]:
    raise TypeError('dataset must have node attributes')


# The baseline dataset for node, edge_labels
global dataset, dataset_tr, dataset_te

try:
    dataset = fetch_dataset(dataset_name, with_classes=False, verbose=verbose).data
except Exception:
    # Offline testing
    warn('There was a problem fetching dataset for attributes: [' + dataset_name + ']')
    if dataset_name != 'MUTAG':
        warn('Switching back to baseline dataset MUTAG')
    warn('Using an offline version..')
    cwd = os.getcwd()
    os.chdir(os.path.join(fdir, 'data'))
    dataset = read_data('MUTAG', with_classes=False).data
    os.chdir(cwd)

dataset_tr, dataset_te = train_test_split(dataset,
                                          test_size=0.2,
                                          random_state=42)

# The baseline dataset for node/edge-attributes
global dataset_attr, dataset_attr_tr, dataset_attr_te

try:
    dataset_attr = fetch_dataset(dataset_attr_name, with_classes=False,
                                 prefer_attr_nodes=True,
                                 prefer_attr_edges=True,
                                 verbose=verbose).data
except Exception:
    # Offline testing
    warn('There was a problem fetching dataset for attributes: [' + dataset_attr_name + ']')
    if dataset_attr_name != 'Cuneiform':
        warn('Switching back to baseline dataset Cuneiform')
    warn('Using an offline version..')
    cwd = os.getcwd()
    os.chdir(os.path.join(fdir, 'data'))
    dataset_attr = read_data('Cuneiform', with_classes=False, prefer_attr_nodes=True,
                             prefer_attr_edges=True).data
    os.chdir(cwd)

dataset_attr_tr, dataset_attr_te = train_test_split(dataset_attr,
                                                    test_size=0.2,
                                                    random_state=42)


def test_random_walk():
    """Eigenvalue test for the Simple, Labelled Random Walk kernel."""
    rw_kernel = RandomWalk(verbose=verbose, normalize=normalize, lamda=0.01)
    if verbose:
        print_kernel("Random Walk", rw_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(rw_kernel, dataset)

    rw_kernel_lab = RandomWalkLabeled(verbose=verbose, normalize=normalize, lamda=0.0001)
    if verbose:
        print_kernel("Random Walk Labelled", rw_kernel_lab, dataset_tr, dataset_te)
    else:
        positive_eig(rw_kernel_lab, dataset)


def test_random_walk_fast_matches_baseline():
    """The spectral ("fast") method agrees with the baseline for the
    exponential kernel and for a finite number of steps."""
    graphs = [
        [{0: [1, 2], 1: [0, 2], 2: [0, 1, 3], 3: [2]}],
        [{0: [1], 1: [0, 2], 2: [1, 3], 3: [2, 4], 4: [3]}],
        [{0: [1, 2, 3], 1: [0], 2: [0], 3: [0]}],
    ]
    for params in [{"kernel_type": "exponential"},
                   {"kernel_type": "geometric", "p": 3},
                   {"kernel_type": "exponential", "p": 3}]:
        fast = RandomWalk(lamda=0.1, method_type="fast",
                          **params).fit_transform(graphs)
        baseline = RandomWalk(lamda=0.1, method_type="baseline",
                              **params).fit_transform(graphs)
        npt.assert_allclose(fast, baseline, rtol=1e-10)


def test_random_walk_labeled_values():
    """Two walks only match if their vertices have the same labels, in the same order."""
    # A star with the labels x and y on its leaves, and x on its center. In the
    # product with itself, walks can follow a path of 3 pairs of vertices, and an
    # edge between 2 other pairs. The remaining 4 pairs are walks without a step.
    star = [{0: [1, 2], 1: [0], 2: [0]}, {0: 'x', 1: 'x', 2: 'y'}]
    lamda = 0.1
    path_3 = (3 + 4*lamda) / (1 - 2*lamda**2)
    edge = 2 / (1 - lamda)
    for method_type in ('fast', 'baseline'):
        rw_kernel = RandomWalkLabeled(lamda=lamda, method_type=method_type)
        npt.assert_allclose(rw_kernel.fit_transform([star]), path_3 + edge + 4)

    # Both methods agree on graphs with several labels
    K = [RandomWalkLabeled(lamda=0.01, method_type=method_type).fit_transform(dataset[:20])
         for method_type in ('fast', 'baseline')]
    npt.assert_allclose(*K, rtol=1e-5)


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

    # 15 cycles with 2 vertices, and an edge from each one to the next one: up
    # to the limit of lamda=1, the longest walks that count are very long
    n = 30
    A = np.zeros((n, n))
    A[range(n), [i ^ 1 for i in range(n)]] = 1
    A[range(0, n - 2, 2), range(2, n, 2)] = 1
    cycles = [A, dict.fromkeys(range(n), 'x')]
    x, exact = np.ones(n), 0.
    for k in range(4000):
        exact += 0.9**k * x.sum()**2
        x = A.dot(x)
    npt.assert_allclose(kernel(lamda=0.9).fit_transform([cycles]), exact, rtol=1e-10)
    with pytest.warns(RuntimeWarning, match='not reliable'):
        kernel(lamda=0.9999).fit_transform([cycles])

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


def test_shortest_path():
    """Eigenvalue test for the Shortest Path kernel."""
    sp_kernel = ShortestPath(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Shortest Path", sp_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(sp_kernel, dataset)

    sp_kernel_attr = ShortestPathAttr(verbose=verbose, normalize=normalize)
    if verbose and slow:
        print_kernel("Shortest Path Attr", sp_kernel_attr, dataset_attr_tr, dataset_attr_te)
    elif not verbose and slow:
        positive_eig(sp_kernel_attr, dataset_attr)


def test_graphlet_sampling():
    """Eigenvalue test for the Graphlet Sampling Kernel."""
    gs_kernel = GraphletSampling(verbose=verbose, normalize=normalize, sampling=dict(n_samples=150))
    if verbose:
        print_kernel("Graphlet Sampling", gs_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(gs_kernel, dataset)


def test_graphlet_sampling_counts():
    """Graphlet counts do not depend on the position of a graph in the input."""
    # 2 and 3 connected subgraphs on 3 nodes, all of them paths
    path = [{0: [1], 1: [0, 2], 2: [1, 3], 3: [2]}]
    star = [{0: [1, 2, 3], 1: [0], 2: [0], 3: [0]}]

    gs_kernel = GraphletSampling(k=3)
    K = gs_kernel.fit_transform([path, star, path])
    npt.assert_array_equal(K, [[4, 6, 4], [6, 9, 6], [4, 6, 4]])
    npt.assert_array_equal(gs_kernel.transform([star, path]),
                           [[6, 9, 6], [4, 6, 4]])


def test_graphlet_sampling_bound():
    """The number of samples follows the bound of Shervashidze et al. (2009)."""
    def n_samples(k, **sampling):
        gs_kernel = GraphletSampling(k=k, sampling=sampling)
        gs_kernel.initialize()
        return gs_kernel.n_samples_

    # the sample sizes given in the paper, for (k, a)
    for (k, a), sizes in {(3, 4): (1016, 1154, 4061, 4615),
                          (4, 11): (1986, 2125, 7942, 8497),
                          (5, 34): (5174, 5313, 20696, 21251)}.items():
        assert sizes == tuple(n_samples(k, a=a, epsilon=e, delta=d)
                              for e in (.1, .05) for d in (.1, .05))

    # by default, a counts the graphs on 3 to k nodes: 4, 4 + 11, 4 + 11 + 34
    for k, a in [(3, 4), (4, 15), (5, 49)]:
        assert n_samples(k, epsilon=.1, delta=.1) == n_samples(
            k, a=a, epsilon=.1, delta=.1)


def test_graphlet_sampling_disconnected():
    """connected_only=False counts the disconnected graphlets as well."""
    # on 3 nodes, the path has 2 paths and 2 times an edge and a single node,
    # the star has 3 paths and once 3 single nodes
    path = [{0: [1], 1: [0, 2], 2: [1, 3], 3: [2]}]
    star = [{0: [1, 2, 3], 1: [0], 2: [0], 3: [0]}]

    gs_kernel = GraphletSampling(k=3, connected_only=False)
    npt.assert_array_equal(gs_kernel.fit_transform([path, star]),
                           [[8, 6], [6, 10]])
    npt.assert_array_equal(gs_kernel.transform([star, path]),
                           [[6, 10], [8, 6]])

    # every subset of k nodes is counted once, in one of the 4, 11 or 34 types
    rs = np.random.RandomState(0)
    A = [np.triu(rs.rand(9, 9) < p, 1).astype(int) for p in np.linspace(0, 1, 40)]
    for k, n_types in [(3, 4), (4, 11), (5, 34)]:
        gs_kernel = GraphletSampling(k=k, connected_only=False)
        gs_kernel.fit_transform([[a + a.T] for a in A])
        assert gs_kernel._phi_X.shape[1] == n_types
        npt.assert_array_equal(gs_kernel._phi_X.sum(axis=1), comb(9, k))


def test_graphlet_sampling_set_params():
    """New parameters apply to a kernel that has already been fitted."""
    # on a complete graph, every subset of k nodes is a connected graphlet
    A = np.ones((6, 6), dtype=int) - np.eye(6, dtype=int)
    gs_kernel = GraphletSampling(k=3)
    for params, n in [({}, 20), ({"k": 4}, 15), ({"connected_only": False}, 15),
                      ({"k": 5}, 6), ({"sampling": {"n_samples": 7}}, 7)]:
        gs_kernel.set_params(**params)
        gs_kernel.fit_transform([[A]])
        assert gs_kernel._phi_X.sum() == n


def test_graphlet_sampling_directed():
    """On directed graphs, graphlets differ by the direction of their edges."""
    # stars with 4 edges that all go out of the center, or all into it
    star = np.zeros((5, 5), dtype=int)
    star[0, 1:] = 1
    for params in [{}, {"connected_only": False}]:
        K = GraphletSampling(k=3, **params).fit_transform([[star], [star.T]])
        # both have 6 graphlets with 2 edges, but not of the same type. The
        # other 4 are 3 vertices without edges, which are not connected
        other = 0 if params == {} else 16
        npt.assert_array_equal(K, [[36 + other, other], [other, 36 + other]])

    # the numbering of the vertices does not matter
    rs = np.random.RandomState(0)
    X = [(rs.rand(7, 7) < p) * (1 - np.eye(7, dtype=int)) for p in (.1, .2, .3, .5)]
    p = rs.permutation(7)
    for params in [{}, {"connected_only": False}]:
        for k in (3, 4):
            gs_kernel = GraphletSampling(k=k, **params)
            K = gs_kernel.fit_transform([[x] for x in X])
            npt.assert_array_equal(
                gs_kernel.transform([[x[p, :][:, p]] for x in X]), K)


def test_graph_isomorphism():
    """Isomorphic graphs, and only they, have the same canonical form."""
    def n_forms(edges):
        forms = set()
        for chosen in product([False, True], repeat=len(edges)):
            g = bGraph(4, [e for es, c in zip(edges, chosen) if c for e in es])
            forms.add(str(g.relabel(g.canonical_labeling())))
        return len(forms)

    # there are 11 graphs with 4 vertices, and 218 directed graphs
    assert n_forms([[(u, v), (v, u)] for u, v in combinations(range(4), 2)]) == 11
    assert n_forms([[e] for e in permutations(range(4), 2)]) == 218


def test_consubg_finds_all_connected():
    """ConSubg returns every connected subgraph on k nodes."""
    rs = np.random.RandomState(0)
    for n, k in [(4, 3), (6, 3), (7, 4), (8, 5)]:
        for p in [.3, .5, .8]:
            A = np.triu(rs.rand(n, n) < p, 1)
            A = (A | A.T).astype(int)
            G = {i: set(np.where(A[i])[0]) for i in range(n)}
            connected = {frozenset(c) for c in combinations(range(n), k)
                         if connected_components(A[np.ix_(c, c)])[0] == 1}
            assert ConSubg(G, k, True) == connected

    # on directed graphs, all nodes have to be reachable from one of them
    assert ConSubg({0: set(), 1: {0, 2}, 2: set()}, 3, False) == {
        frozenset([0, 1, 2])}


def test_weisfeiler_lehman():
    """Eigenvalue test for the Weisfeiler Lehman kernel."""
    wl_st_kernel = WeisfeilerLehman(verbose=verbose, normalize=normalize,
                                    base_graph_kernel=VertexHistogram)
    if verbose:
        print_kernel("WL/Subtree", wl_st_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(wl_st_kernel, dataset)


def test_weisfeiler_lehman_optimal_assignment():
    """Eigenvalue test for the Weisfeiler Lehman Optimal Assignment kernel."""
    wl_oa_kernel = WeisfeilerLehmanOptimalAssignment(
        verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("WL-OA", wl_oa_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(wl_oa_kernel, dataset)


def test_weisfeiler_lehman_optimal_assignment_sparse():
    """Sparse and dense features give the same values, for any number of graphs."""
    X = dataset[:20]
    for transformed in (X[:3], X):
        K = [WeisfeilerLehmanOptimalAssignment(sparse=sparse).fit(X).transform(transformed)
             for sparse in (False, True)]
        assert K[0].shape == (len(transformed), 20)
        npt.assert_array_equal(*K)


def test_pyramid_match():
    """Eigenvalue test for the Pyramid Match kernel."""
    pm_kernel = PyramidMatch(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Pyramid Match", pm_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(pm_kernel, dataset)


def test_pyramid_match_values():
    """The matches of each level must be weighted once."""
    edge = [[0, 1], [1, 0]]
    path = [[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]]

    # Identical graphs match at the finest level: vertices x dimensions.
    # The edge and the path share 4 points up to the 4 cells of the third
    # level and none in the 8 cells of the last one: 0 + (4 - 0)/2.
    K = PyramidMatch(with_labels=False).fit_transform([[edge], [path]])
    npt.assert_allclose(K, [[4, 2], [2, 16]])


def test_pyramid_match_no_vertices():
    """A graph without vertices is allowed, and matches nothing."""
    edge = [{0: [1], 1: [0]}, {0: 'a', 1: 'b'}]
    for empty in ([set(), {}], [np.zeros((0, 0)), {}]):
        for with_labels in (True, False):
            K = PyramidMatch(with_labels=with_labels).fit_transform([empty, edge])
            npt.assert_allclose(K, [[0, 0], [0, 4]])


def test_pyramid_match_largest_eigenvalues():
    """The eigenvalues that are kept are the largest in magnitude."""
    path_3 = [[0, 1, 0], [1, 0, 1], [0, 1, 0]]
    path_4 = [[0, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 1], [0, 0, 1, 0]]

    # A path of 3 vertices has the eigenvalues 1.41, 0 and -1.41. Those of 1.41
    # and -1.41 place its vertices at (.5, .5), (.71, .71) and (.5, .5), so all
    # are in the upper of 2 cells. A path of 4 vertices has 2 in either cell.
    # Matches in 1 cell: 3 x 2, in 2 cells: 2 x 2. In total 4 + (6 - 4)/2.
    K = PyramidMatch(with_labels=False, L=2, d=2).fit_transform([[path_3], [path_4]])
    npt.assert_allclose(K, [[6, 5], [5, 8]])

    # Large graphs use another solver
    rng = np.random.RandomState(0)
    A = np.triu(rng.rand(410, 410) < 0.02, 1).astype(float)
    A += A.T
    values, vectors = np.linalg.eigh(A)
    kept = np.sort(np.abs(values).argsort()[-6:])[::-1]
    npt.assert_allclose(PyramidMatch()._embed(A), np.abs(vectors[:, kept]), atol=1e-8)


def test_pyramid_match_repeatable():
    """Neither a second run nor the numbering of the vertices changes the values."""
    def path(n):
        return np.eye(n, k=1) + np.eye(n, k=-1)

    # All but two eigenvalues of a star are 0, so their eigenvectors are not unique
    stars = [np.zeros((n, n)) for n in (12, 70)]
    for A in stars:
        A[0, 1:] = A[1:, 0] = 1.
    graphs = [[A] for A in stars + [path(12)]]
    K = PyramidMatch(with_labels=False).fit_transform(graphs)
    for _ in range(3):
        npt.assert_array_equal(PyramidMatch(with_labels=False).fit_transform(graphs), K)

    # Some coordinates of these paths are 1/2, the boundary of two cells
    for n in (3, 5):
        orders = list(permutations(range(n)))
        K = PyramidMatch(with_labels=False).fit_transform([[path(n)[np.ix_(p, p)]] for p in orders])
        npt.assert_allclose(K, K[0, 0])

    rng = np.random.RandomState(0)
    graphs = [path(n) for n in (3, 4, 5, 7, 9, 11)]
    K = PyramidMatch(with_labels=False).fit_transform([[A] for A in graphs])
    for _ in range(5):
        orders = [rng.permutation(len(A)) for A in graphs]
        renumbered = [[A[np.ix_(p, p)]] for A, p in zip(graphs, orders)]
        npt.assert_allclose(PyramidMatch(with_labels=False).fit_transform(renumbered), K)


@pytest.mark.skipif('rng' not in signature(eigs).parameters,
                    reason='the restarts of eigs cannot be repeated before SciPy 1.17')
def test_pyramid_match_repeatable_large():
    """Large graphs use another solver, which starts from random vectors."""
    star = np.zeros((410, 410))
    star[0, 1:] = star[1:, 0] = 1.
    U = PyramidMatch()._embed(star)
    for _ in range(3):
        npt.assert_array_equal(PyramidMatch()._embed(star), U)


def test_neighborhood_hash():
    """Eigenvalue test for the Neighborhood Hash kernel."""
    nh_kernel = NeighborhoodHash(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Neighborhood Hash", nh_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(nh_kernel, dataset)


def test_subgraph_matching():
    """Eigenvalue test for the subgraph_matching kernel."""
    sm_kernel = SubgraphMatching(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Subgraph Matching", sm_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(sm_kernel, dataset)


def test_neighborhood_subgraph_pairwise_distance():
    """Eigenvalue test for the neighborhood subgraph pairwise distance kernel."""
    nspd_kernel = NeighborhoodSubgraphPairwiseDistance(
        verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("NSPD", nspd_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(nspd_kernel, dataset)


if cvxopt:

    @pytest.mark.xfail(
        condition=is_windows,
        reason="See https://github.com/ysig/GraKeL/pull/83#issuecomment-1267069069"
    )
    def test_lovasz_theta():
        """Eigenvalue test for the Lovasz-theta distance kernel."""
        lt_kernel = LovaszTheta(verbose=verbose, normalize=normalize)

        if verbose:
            print_kernel("Lovasz-theta", lt_kernel, dataset_tr, dataset_te)
        else:
            positive_eig(lt_kernel, dataset)


def test_svm_theta():
    """Eigenvalue test for the SVM-theta distance kernel."""
    svm_kernel = SvmTheta(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("SVM-theta", svm_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(svm_kernel, dataset)


def test_odd_sth():
    """Eigenvalue test for the ODD-STh kernel."""
    odd_sth_kernel = OddSth(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("ODD-STh", odd_sth_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(odd_sth_kernel, dataset)


def test_propagation():
    """Eigenvalue test for the Propagation kernel."""
    propagation_kernel = Propagation(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Propagation", propagation_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(propagation_kernel, dataset)

    propagation_kernel_attr = PropagationAttr(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Propagation", propagation_kernel_attr, dataset_attr_tr, dataset_attr_te)
    else:
        positive_eig(propagation_kernel_attr, dataset_attr)


def test_hadamard_code():
    """Eigenvalue test for the Hadamard Code kernel."""
    hadamard_code_kernel = HadamardCode(verbose=verbose, normalize=normalize,
                                        base_graph_kernel=VertexHistogram)
    if verbose:
        print_kernel("Hadamard-Code/VH [Simple]",
                     hadamard_code_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(hadamard_code_kernel, dataset)


def test_multiscale_laplacian():
    """Eigenvalue test for the Multiscale Laplacian kernel."""
    mlf_kernel = MultiscaleLaplacian(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Multiscale Laplacian", mlf_kernel,
                     dataset_attr_tr, dataset_attr_te)
    else:
        positive_eig(mlf_kernel, dataset_attr)


def test_vertex_histogram():
    """Eigenvalue test for the Vertex Histogram Kernel."""
    vh_kernel = VertexHistogram(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Vertex Histogram", vh_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(vh_kernel, dataset)


def test_edge_histogram():
    """Eigenvalue test for the Edge Histogram Kernel."""
    eh_kernel = EdgeHistogram(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Edge Histogram", eh_kernel, dataset_tr, dataset_te)
    else:
        positive_eig(eh_kernel, dataset)


def test_graph_hopper():
    """Eigenvalue test for the Graph Hopper Kernel."""
    gh_kernel = GraphHopper(verbose=verbose, normalize=normalize)
    if verbose:
        print_kernel("Graph Hopper", gh_kernel, dataset_attr_tr, dataset_attr_te)
    else:
        positive_eig(gh_kernel, dataset_attr)


def test_core_framework():
    """Eigenvalue test for the Core kernel Framework."""
    base_graph_kernel = (WeisfeilerLehman, dict(base_graph_kernel=VertexHistogram))
    core_framework = CoreFramework(verbose=verbose, normalize=normalize, base_graph_kernel=base_graph_kernel)
    if verbose:
        print_kernel("Core Framework", core_framework, dataset_tr, dataset_te)
    else:
        positive_eig(core_framework, dataset)


def test_core_framework_min_core():
    """Only the cores above min_core are used."""
    # the 0-core, that min_core=0 leaves out, is the whole graph
    K_all, K = (CoreFramework(min_core=min_core, base_graph_kernel=VertexHistogram)
                .fit_transform(dataset) for min_core in (-1, 0))
    npt.assert_allclose(K_all - K, VertexHistogram().fit_transform(dataset))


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


def print_kernel(name, kernel, X, Y):
    """Print kernels in case of verbose execution."""
    if time_kernel:
        print(str(name) + ":\n" + (len(str(name)) * "-") + "-\n")
        print("fit_transform\n-------------")

        # [time] fit_transform
        start = time()
        Kft = kernel.fit_transform(X)
        ft_time = time() - start

        print(Kft)
        print("[TIME] fit_transform:", sec_to_time(ft_time))
        print("\ntransform\n---------")

        start = time()
        Kt = kernel.transform(Y)
        t_time = time() - start
        print(Kt)
        print("[TIME] transform:", sec_to_time(t_time))
        print("[TIME] total:", sec_to_time(ft_time+t_time))
        print("--------------------------------------" +
              "--------------------------------------\n")
    else:
        print(str(name) + ":\n" + (len(str(name)) * "-") + "-\n")
        print("fit_transform\n-------------")
        print(kernel.fit_transform(X))

        print("\ntransform\n---------")
        print(kernel.transform(Y))
        print("--------------------------------------" +
              "--------------------------------------\n")


def sec_to_time(sec):
    """Print time in a correct format."""
    dt = list()
    days = int(sec // 86400)
    if days > 0:
        sec -= 86400*days
        dt.append(str(days) + " d")

    hrs = int(sec // 3600)
    if hrs > 0:
        sec -= 3600*hrs
        dt.append(str(hrs) + " h")

    mins = int(sec // 60)
    if mins > 0:
        sec -= 60*mins
        dt.append(str(mins) + " m")

    if sec > 0:
        dt.append(str(round(sec, 2)) + " s")
    return " ".join(dt)


def positive_eig(kernel, X):
    """Assert true if the calculated kernel matrix is valid."""
    K = kernel.fit_transform(X)
    min_eig = np.real(np.min(np.linalg.eig(K)[0]))
    assert_array_less(default_eigvalue_precision, min_eig)


if verbose and main:
    test_random_walk()
    test_shortest_path()
    test_weisfeiler_lehman()
    test_weisfeiler_lehman_optimal_assignment()
    test_neighborhood_hash()
    test_graphlet_sampling()
    test_lovasz_theta()
    test_svm_theta()
    test_odd_sth()
    test_propagation()
    test_hadamard_code()
    test_neighborhood_subgraph_pairwise_distance()
    test_pyramid_match()
    test_multiscale_laplacian()
    test_edge_histogram()
    test_vertex_histogram()
    test_subgraph_matching()
    test_graph_hopper()
    test_core_framework()
    test_weisfeiler_lehman_sink_node()
    test_weisfeiler_lehman_with_nspd_base_kernel()
