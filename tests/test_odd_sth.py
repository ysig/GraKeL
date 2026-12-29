"""The ODD-STh kernel has to count the trees of its definition, however a graph is written."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import itertools

from collections import Counter

import numpy as np
import numpy.testing as npt

from scipy.sparse.csgraph import shortest_path

from grakel import GraphKernel
from grakel.kernels import CoreFramework
from grakel.kernels import OddSth

import pytest


def make_graph(labels, edges, directed=False):
    """Write a graph as its neighbors and its labels, from edges such as 'ab'."""
    neighbors = {v: list() for v in range(len(labels))}
    for (u, v) in edges:
        u, v = 'abcdefgh'.index(u), 'abcdefgh'.index(v)
        neighbors[u].append(v)
        if not directed:
            neighbors[v].append(u)
    return [neighbors, dict(enumerate(labels))]


def make_graphs(directed=False):
    """Make graphs with 1 to 7 vertices: some are not connected, or have no edges."""
    rs = np.random.RandomState(0)
    # The middle of a path has two neighbors with the same label, but not the same trees
    graphs = [make_graph('xyyzzx', ['ab', 'ac', 'bd', 'ce', 'ef'], directed)]
    for i in range(20):
        vertices = 'abcdefg'[:1 + i % 7]
        edges = itertools.permutations(vertices, 2) if directed else itertools.combinations(vertices, 2)
        graphs.append(make_graph(['xyz'[rs.randint(1 + i % 3)] for _ in vertices],
                                 [e for e in edges if rs.rand() < (0.2, 0.4, 0.7)[i % 3]], directed))
    return graphs


def trees(graph, h=None):
    """Count the trees of a graph, each written out as (label, tree, tree, ...).

    For every vertex, and every depth up to h that can be reached from it, the
    shortest paths from this vertex form a DAG. Every vertex of this DAG gives
    the tree of all that is below it.
    """
    neighbors, labels = graph
    n = len(labels)

    def tree(v, level, depth):
        """Write out the tree below v."""
        below = [tree(u, level, depth) for u in neighbors[v] if level[u] == level[v] + 1 <= depth]
        return (labels[v], *sorted(below, key=repr))

    found = Counter()
    for level in shortest_path(np.array([[u in neighbors[v] for u in range(n)] for v in range(n)], dtype=float),
                               unweighted=True):
        deepest = int(level[np.isfinite(level)].max())
        for depth in range((deepest if h is None else min(h, deepest)) + 1):
            found.update(tree(v, level, depth) for v in range(n) if level[v] <= depth)
    return found


def by_definition(graphs, h=None, lamda=1.):
    """Add the weights of all pairs of equal trees."""
    def size(tree):
        """Count the vertices of a tree."""
        return 1 + sum(map(size, tree[1:]))

    found = [trees(graph, h) for graph in graphs]
    return np.array([[sum(times * y[tree] * lamda**size(tree) for tree, times in x.items()) for y in found]
                     for x in found])


def normalized(K):
    """Normalize a kernel matrix."""
    return K / np.sqrt(np.outer(np.diag(K), np.diag(K)))


def test_counted_by_hand():
    """A path of 3 vertices and an edge, without different labels."""
    graphs = [make_graph('xxx', ['ab', 'bc']), make_graph('xx', ['ab'])]
    # The trees x, x(x), x(x(x)) and x(x, x)
    size = np.array([1, 2, 3, 3])
    for h, found in ((1, np.array([[7, 2, 0, 1], [4, 2, 0, 0]])),
                     (2, np.array([[9, 4, 2, 1], [4, 2, 0, 0]]))):
        for lamda in (1., 0.5, 3.):
            npt.assert_allclose(OddSth(h=h, lamda=lamda).fit_transform(graphs),
                                (found * lamda**size).dot(found.T), rtol=1e-12)


@pytest.mark.parametrize('h, lamda, expected', [
    (1, 1., [[106, 74, 107, 35], [74, 57, 82, 26], [107, 82, 124, 40], [35, 26, 40, 15]]),
    (2, .5, [[86.25, 45.5, 120, 23.5], [45.5, 26.625, 67.75, 13],
             [120, 67.75, 177.625, 34.75], [23.5, 13, 34.75, 7]]),
    (None, 1., [[194, 94, 308, 49], [94, 57, 174, 26], [308, 174, 586, 90], [49, 26, 90, 15]]),
])
def test_code_of_the_authors(h, lamda, expected):
    """These are the values of ODDSTGraphKernel in github.com/nickgentoo/scikit-learn-graph."""
    graphs = [make_graph('xyxyyx', ['ab', 'bd', 'df', 'fa']),
              make_graph('yxxy', ['bc', 'cd', 'db']),
              make_graph('xyxyx', ['ab', 'bc', 'cd', 'de', 'ac']),
              make_graph('xxy', ['ac'])]
    npt.assert_allclose(OddSth(h=h, lamda=lamda).fit_transform(graphs), expected, rtol=1e-12)


@pytest.mark.parametrize('directed', [False, True])
@pytest.mark.parametrize('lamda', [1., 0.5, 1.7])
@pytest.mark.parametrize('h', [None, 1, 2, 3])
def test_definition(h, lamda, directed):
    """The kernel adds the weights of all pairs of equal trees."""
    graphs = make_graphs(directed)
    K = OddSth(h=h, lamda=lamda).fit_transform(graphs)
    npt.assert_allclose(K, by_definition(graphs, h, lamda), rtol=1e-12)
    npt.assert_array_equal(K, K.T)


@pytest.mark.parametrize('h', [None, 2])
def test_order_of_graphs(h):
    """The value for two graphs does not depend on the graphs before them."""
    graphs = make_graphs()
    K = OddSth(h=h).fit_transform(graphs)
    n = len(graphs)
    for order in (np.arange(n)[::-1], np.random.RandomState(1).permutation(n)):
        npt.assert_array_equal(OddSth(h=h).fit_transform([graphs[i] for i in order]), K[np.ix_(order, order)])


@pytest.mark.parametrize('h', [None, 2])
def test_names_and_order_of_vertices(h):
    """The names of the vertices do not matter, nor the order of vertices and edges."""
    rs = np.random.RandomState(2)

    def shuffled(x):
        """Return the elements of x in another order."""
        x = list(x)
        return [x[i] for i in rs.permutation(len(x))]

    graphs = make_graphs()
    K = OddSth(h=h).fit_transform(graphs)
    for _ in range(10):
        others = list()
        for (neighbors, labels) in graphs:
            name = dict(zip(neighbors, shuffled('abcdefg')))
            others.append([{name[v]: [name[u] for u in shuffled(neighbors[v])] for v in shuffled(neighbors)},
                           {name[v]: labels[v] for v in shuffled(labels)}])
        npt.assert_array_equal(OddSth(h=h).fit_transform(others), K)
        # In a set, the order of the edges depends on the names
        edges = [[{(v, u) for v in neighbors for u in neighbors[v]}, labels] for (neighbors, labels) in others]
        npt.assert_array_equal(OddSth(h=h).fit_transform(edges), K)


def test_labels_stay_apart():
    """Different labels never give the same tree, whatever they look like as text."""
    graphs = [make_graph([1], []), make_graph(['1'], []), make_graph([1, '1'], ['ab']),
              make_graph(['x(y)'], []), make_graph(['x', 'y'], ['ab']),
              make_graph(['x', 'y,z'], ['ab']), make_graph(['x', 'y', 'z'], ['ab', 'ac']),
              make_graph(['x', 1, '1'], ['ab', 'ac'])]
    K = OddSth().fit_transform(graphs)
    assert K[0, 1] == 0 and K[3, 4] == 0
    npt.assert_array_equal(K, by_definition(graphs))


@pytest.mark.parametrize('normalize', [False, True])
def test_transform(normalize):
    """Fit and transform give the values of fit_transform, also for trees that are new."""
    graphs = make_graphs()
    K = by_definition(graphs, lamda=0.5)
    if normalize:
        K = normalized(K)

    npt.assert_allclose(OddSth(lamda=0.5, normalize=normalize).fit_transform(graphs), K)
    kernel = OddSth(lamda=0.5, normalize=normalize).fit(graphs[:8])
    # The second time, the fitted trees still have to be the same
    for _ in range(2):
        npt.assert_allclose(kernel.transform(graphs[8:]), K[8:, :8])
        npt.assert_allclose(kernel.transform(graphs[:8]), K[:8, :8])
        assert len(kernel._big_dag[0]) == kernel.X.shape[1]


def test_failed_fit():
    """After a fit that fails, the kernel still has all that belongs to the last one."""
    graphs = make_graphs()
    kernel = OddSth().fit(graphs[:8])
    K = kernel.transform(graphs)
    with pytest.raises(TypeError):
        kernel.fit(graphs[::-1] + [None])
    npt.assert_array_equal(kernel.transform(graphs), K)


def test_diagonal():
    """The diagonal has the values of each graph with itself."""
    graphs = make_graphs()
    expected = np.diag(by_definition(graphs))
    kernel = OddSth().fit(graphs[:8])
    npt.assert_array_equal(kernel.diagonal(), expected[:8])
    kernel.transform(graphs[8:])
    for _ in range(2):
        X_diag, Y_diag = kernel.diagonal()
        npt.assert_array_equal(X_diag, expected[:8])
        npt.assert_array_equal(Y_diag, expected[8:])
        # The frameworks add the diagonals of several kernels to this one
        Y_diag += 1


def test_core_framework():
    """CoreFramework can normalize with this kernel."""
    graphs = make_graphs()
    K = CoreFramework(base_graph_kernel=OddSth, normalize=True).fit_transform(graphs)
    kernel = CoreFramework(base_graph_kernel=OddSth, normalize=True).fit(graphs[:12])
    npt.assert_allclose(kernel.transform(graphs[8:]), K[8:, :12])


def test_h():
    """No limit is the same as one that is never reached."""
    graphs = make_graphs()
    K = OddSth().fit_transform(graphs)
    npt.assert_array_equal(OddSth(h=6).fit_transform(graphs), K)
    npt.assert_array_equal(OddSth(h=1000).fit_transform(graphs), K)
    assert np.any(OddSth(h=1).fit_transform(graphs) < K)

    for h in (0, -1, 1.5, '2'):
        with pytest.raises(ValueError):
            OddSth(h=h).fit(graphs)


def test_lamda():
    """A new decay factor applies after the next fit, and has to be a positive number."""
    graphs = make_graphs()
    kernel = OddSth().fit(graphs)
    npt.assert_array_equal(kernel.set_params(lamda=0.5, h=2).fit_transform(graphs),
                           OddSth(lamda=0.5, h=2).fit_transform(graphs))
    npt.assert_array_equal(GraphKernel(kernel={'name': 'odd_sth', 'lamda': 0.5, 'h': 2}).fit_transform(graphs),
                           OddSth(lamda=0.5, h=2).fit_transform(graphs))

    for lamda in (0, -0.5, np.nan, np.inf, '1', None):
        with pytest.raises(ValueError):
            OddSth(lamda=lamda).fit(graphs)


def test_huge_trees():
    """A tree can have far more vertices than its graph, so it must not be written out."""
    # A chain of squares, each of which doubles the number of paths to the next
    n = 60
    edges = [e for i in range(0, 3*n, 3) for e in ((i, i + 1), (i, i + 2), (i + 1, i + 3), (i + 2, i + 3))]
    edges += [(v, u) for u, v in edges]
    graph = [edges, dict.fromkeys(range(3*n + 1), 'x')]

    for params in ({}, {'lamda': 0.5}, {'lamda': 2, 'h': 4}):
        assert np.isfinite(OddSth(**params).fit_transform([graph])).all()
    with pytest.raises(ValueError, match='lamda=2 is too large'):
        OddSth(lamda=2).fit([graph])
