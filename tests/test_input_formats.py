"""What a kernel computes must not depend on how a graph is written, or on when it is given."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import pickle

import numpy as np
import numpy.testing as npt

from scipy.sparse import csr_array
from scipy.sparse import csr_matrix
from sklearn.exceptions import NotFittedError

from grakel import Graph
from grakel.kernels import CoreFramework
from grakel.kernels import EdgeHistogram
from grakel.kernels import GraphHopper
from grakel.kernels import GraphletSampling
from grakel.kernels import HadamardCode
from grakel.kernels import LovaszTheta
from grakel.kernels import MultiscaleLaplacian
from grakel.kernels import NeighborhoodHash
from grakel.kernels import NeighborhoodSubgraphPairwiseDistance
from grakel.kernels import OddSth
from grakel.kernels import Propagation
from grakel.kernels import PropagationAttr
from grakel.kernels import PyramidMatch
from grakel.kernels import RandomWalk
from grakel.kernels import RandomWalkLabeled
from grakel.kernels import ShortestPath
from grakel.kernels import ShortestPathAttr
from grakel.kernels import SubgraphMatching
from grakel.kernels import SvmTheta
from grakel.kernels import VertexHistogram
from grakel.kernels import WassersteinWeisfeilerLehman
from grakel.kernels import WeisfeilerLehman
from grakel.kernels import WeisfeilerLehmanOptimalAssignment

import pytest

try:
    import cvxopt
except ImportError:
    cvxopt = None

# Kernels warn when they change the format of a Graph
pytestmark = pytest.mark.filterwarnings('ignore::UserWarning')

# The hashes are so long that only equal vertices share one, up to a chance of
# about one in ten thousand
KERNELS = {
    'VertexHistogram': lambda: VertexHistogram(),
    'EdgeHistogram': lambda: EdgeHistogram(),
    'ShortestPath': lambda: ShortestPath(),
    'ShortestPath-unlabeled': lambda: ShortestPath(with_labels=False),
    'ShortestPath-dijkstra': lambda: ShortestPath(algorithm_type='dijkstra'),
    'GraphletSampling': lambda: GraphletSampling(k=3),
    'GraphletSampling-all': lambda: GraphletSampling(k=3, connected_only=False),
    'RandomWalk': lambda: RandomWalk(lamda=0.01),
    'RandomWalkLabeled': lambda: RandomWalkLabeled(lamda=0.01),
    'PyramidMatch': lambda: PyramidMatch(),
    'PyramidMatch-unlabeled': lambda: PyramidMatch(with_labels=False),
    'NeighborhoodHash': lambda: NeighborhoodHash(),
    'NeighborhoodHash-count': lambda: NeighborhoodHash(nh_type='count_sensitive'),
    'NSPD': lambda: NeighborhoodSubgraphPairwiseDistance(),
    'OddSth': lambda: OddSth(),
    'Propagation': lambda: Propagation(random_state=0, w=1e-8),
    'SubgraphMatching': lambda: SubgraphMatching(k=3),
    'SvmTheta': lambda: SvmTheta(random_state=0),
    'WeisfeilerLehman': lambda: WeisfeilerLehman(n_iter=3),
    'WeisfeilerLehman-SP': lambda: WeisfeilerLehman(n_iter=2, base_graph_kernel=ShortestPath),
    'WeisfeilerLehman-EH': lambda: WeisfeilerLehman(n_iter=2, base_graph_kernel=EdgeHistogram),
    'WeisfeilerLehman-NH': lambda: WeisfeilerLehman(n_iter=2, base_graph_kernel=NeighborhoodHash),
    'WL-OA': lambda: WeisfeilerLehmanOptimalAssignment(n_iter=3),
    'WL-OA-sparse': lambda: WeisfeilerLehmanOptimalAssignment(n_iter=3, sparse=True),
    'WWL': lambda: WassersteinWeisfeilerLehman(n_iter=3),
    'HadamardCode': lambda: HadamardCode(n_iter=2, base_graph_kernel=VertexHistogram),
    'HadamardCode-SP': lambda: HadamardCode(n_iter=2, base_graph_kernel=ShortestPath),
    'HadamardCode-RW': lambda: HadamardCode(
        n_iter=2, base_graph_kernel=(RandomWalkLabeled, {'lamda': 0.01})),
    'CoreFramework': lambda: CoreFramework(),
    'CoreFramework-EH': lambda: CoreFramework(base_graph_kernel=EdgeHistogram),
}
# These compare the attributes of vertices, not labels
ATTRIBUTE_KERNELS = {
    'GraphHopper': lambda: GraphHopper(kernel_type='linear'),
    'GraphHopper-gaussian': lambda: GraphHopper(kernel_type='gaussian'),
    'MultiscaleLaplacian': lambda: MultiscaleLaplacian(random_state=0, n_samples=20, L=1, P=5),
    'PropagationAttr': lambda: PropagationAttr(random_state=0),
    'ShortestPathAttr': lambda: ShortestPathAttr(),
    'WWL-attributes': lambda: WassersteinWeisfeilerLehman(n_iter=3, with_attributes=True),
}
KERNELS.update(ATTRIBUTE_KERNELS)
if cvxopt is not None:
    cvxopt.solvers.options['show_progress'] = False
    KERNELS['LovaszTheta'] = lambda: LovaszTheta(random_state=0, max_dim=12)

# The labels of the vertices and the edges. The vertices c and e of the first
# graph, a of the second and b of the fourth have no edges.
GRAPHS = [('xyxyyx', ['ab', 'bd', 'df', 'fa']),
          ('yxxy', ['bc', 'cd', 'db']),
          ('xyxyx', ['ab', 'bc', 'cd', 'de', 'ac']),
          ('xxy', ['ac'])]
# Labels and distances between vertices that the first graphs do not have
NEW_GRAPHS = [('xuvwz', ['ab', 'bc', 'cd', 'de']),
              ('ytsxrq', ['ab', 'bc', 'cd', 'de', 'ef', 'ac']),
              ('yx', ['ab'])]
# No edges at all
EDGELESS = [('x', []), ('xyx', []), ('xyxyxyxyxyxy', [])]


def write_as(kernel, graph):
    """Write a graph in every supported way."""
    vertex_labels, edges = graph
    n = len(vertex_labels)
    if kernel in ATTRIBUTE_KERNELS:
        attributes = {'x': [1., 0.5], 'y': [0., 2.]}
        vertex_labels = [attributes.get(label, [0.3, 1.]) for label in vertex_labels]

    edges = {tuple(map('abcdefghijkl'.index, e)): 'pq'[i % 2] for i, e in enumerate(edges)}
    edges.update({(j, i): label for (i, j), label in edges.items()})
    A = np.zeros((n, n))
    for (i, j) in edges:
        A[i, j] = 1.

    # The vertices of a matrix are 0, 1, ..., those of a dictionary have names
    vl, el = dict(enumerate(vertex_labels)), edges
    names = ['v%02d' % (3*i + 1) for i in range(n)]
    vl_names = dict(zip(names, vertex_labels))
    el_names = {(names[i], names[j]): label for (i, j), label in edges.items()}
    neighbors = {names[i]: [names[j] for j in np.flatnonzero(A[i])] for i in range(n)}

    ways = {
        'matrix': [A, vl, el],
        'nested list': [A.tolist(), vl, el],
        'sparse matrix': [csr_matrix(A), vl, el],
        'sparse array': [csr_array(A), vl, el],
        'set of edges': [set(el_names), vl_names, el_names],
        'list of edges': [sorted(el_names), vl_names, el_names],
        'edge weights': [{e: 1. for e in el_names}, vl_names, el_names],
        'lists of neighbors': [neighbors, vl_names, el_names],
        'neighbors, only if there are any': [
            {v: ne for v, ne in neighbors.items() if ne}, vl_names, el_names],
        'weights of neighbors': [
            {v: {u: 1. for u in ne} for v, ne in neighbors.items()}, vl_names, el_names],
    }
    for way in list(ways):
        for graph_format in ('auto', 'all'):
            ways['Graph, %s: %s' % (graph_format, way)] = Graph(*ways[way], graph_format=graph_format)
    ways['unpickled Graph'] = pickle.loads(pickle.dumps(Graph(*ways['matrix'], graph_format='all')))
    return ways


@pytest.mark.parametrize('kernel', KERNELS)
def test_same_values(kernel):
    """All ways to write a graph have to give the values of its matrix."""
    written = [write_as(kernel, graph) for graph in GRAPHS]
    matrices = [ways['matrix'] for ways in written]
    K = KERNELS[kernel]().fit_transform(matrices)
    K_test = KERNELS[kernel]().fit(matrices[:2]).transform(matrices[2:])
    assert np.isfinite(K).all()

    for way in written[0]:
        graphs = [ways[way] for ways in written]
        npt.assert_allclose(KERNELS[kernel]().fit_transform(graphs), K,
                            rtol=1e-6, atol=1e-9, err_msg=way)
        # The second time, the first kernel may have changed the format of a Graph
        npt.assert_allclose(KERNELS[kernel]().fit(graphs[:2]).transform(graphs[2:]), K_test,
                            rtol=1e-6, atol=1e-9, err_msg=way)


@pytest.mark.parametrize('kernel', KERNELS)
def test_no_edges(kernel):
    """Graphs without edges are graphs too, even those that have one vertex."""
    written = [write_as(kernel, graph) for graph in EDGELESS + GRAPHS[:1]]
    K = KERNELS[kernel]().fit_transform([ways['matrix'] for ways in written])
    assert K.shape == (len(written), len(written)) and np.isfinite(K).all()

    for way in written[0]:
        npt.assert_allclose(KERNELS[kernel]().fit_transform([ways[way] for ways in written]), K,
                            rtol=1e-6, atol=1e-9, err_msg=way)


@pytest.mark.parametrize('kernel', KERNELS)
def test_after_another_kernel(kernel):
    """A kernel may change the format of a Graph, but not the values of the next kernel."""
    for way in ('set of edges', 'matrix'):
        graphs = [Graph(*write_as(kernel, graph)[way]) for graph in GRAPHS]
        K = KERNELS[kernel]().fit_transform(graphs)

        for other in (ShortestPath(with_labels=False),
                      ShortestPath(with_labels=False, algorithm_type='dijkstra')):
            used = [Graph(*write_as(kernel, graph)[way]) for graph in GRAPHS]
            other.fit_transform(used)
            npt.assert_allclose(KERNELS[kernel]().fit_transform(used), K, rtol=1e-6, atol=1e-9)


@pytest.mark.parametrize('kernel', KERNELS)
def test_other_numbers(kernel):
    """The values do not depend on how the vertices are numbered."""
    if kernel in ('LovaszTheta', 'MultiscaleLaplacian'):
        pytest.skip('The features come from a random sample of the vertices')
    if kernel in ('PyramidMatch', 'PyramidMatch-unlabeled'):
        pytest.skip('Some of the graphs have repeated eigenvalues, so their embedding is not unique')
    rs = np.random.RandomState(0)
    graphs, renumbered = list(), list()
    for (vertex_labels, edges) in GRAPHS + NEW_GRAPHS:
        order = rs.permutation(len(vertex_labels))
        letters = {'abcdefghijkl'[v]: 'abcdefghijkl'[i] for (i, v) in enumerate(order)}
        graphs.append(write_as(kernel, (vertex_labels, edges))['matrix'])
        renumbered.append(write_as(kernel, ([vertex_labels[v] for v in order],
                                            [letters[a] + letters[b] for (a, b) in edges]))['matrix'])

    K = KERNELS[kernel]().fit_transform(graphs)
    npt.assert_allclose(KERNELS[kernel]().fit_transform(renumbered), K, rtol=1e-6, atol=1e-9)


@pytest.mark.parametrize('normalize', [False, True])
@pytest.mark.parametrize('kernel', KERNELS)
def test_transform(kernel, normalize):
    """Two graphs have the same value if fit has only seen one of them."""
    if kernel == 'MultiscaleLaplacian':
        pytest.skip('The features come from a random sample of the fitted vertices')
    graphs = [write_as(kernel, graph)['matrix'] for graph in GRAPHS + NEW_GRAPHS]
    n = len(GRAPHS)
    K = KERNELS[kernel]().set_params(normalize=normalize).fit_transform(graphs)

    fitted = KERNELS[kernel]().set_params(normalize=normalize).fit(graphs[:n])
    npt.assert_allclose(fitted.transform(graphs[n:]), K[n:, :n], rtol=1e-6, atol=1e-9)

    # It does not matter that fit has already seen a graph
    if kernel != 'LovaszTheta':
        fitted = KERNELS[kernel]().set_params(normalize=normalize).fit(graphs)
        npt.assert_allclose(fitted.transform(graphs), K, rtol=1e-6, atol=1e-9)


@pytest.mark.parametrize('kernel', KERNELS)
def test_diagonal(kernel):
    """The diagonal has the value of each graph with itself."""
    graphs = [write_as(kernel, graph)['matrix'] for graph in GRAPHS]
    expected = np.diagonal(KERNELS[kernel]().fit_transform(graphs))

    fitted = KERNELS[kernel]().fit(graphs)
    npt.assert_allclose(fitted.diagonal(), expected, rtol=1e-6)

    fitted.transform(graphs[:1])
    X_diag, Y_diag = fitted.diagonal()
    npt.assert_allclose(X_diag, expected, rtol=1e-6)
    assert Y_diag.shape == (1, )
    if kernel != 'LovaszTheta':
        npt.assert_allclose(Y_diag, expected[:1], rtol=1e-6)


@pytest.mark.parametrize('kernel', KERNELS)
def test_not_fitted(kernel):
    """Before fit, there is nothing to compare with."""
    with pytest.raises(NotFittedError):
        KERNELS[kernel]().transform([write_as(kernel, GRAPHS[0])['matrix']])
    with pytest.raises(NotFittedError):
        KERNELS[kernel]().diagonal()


@pytest.mark.parametrize('labels', [(0, 1024, 2048, 3072), (None, 1, 'a', (2, 3))],
                         ids=['numbers', 'different types'])
@pytest.mark.parametrize('kernel', [
    lambda: NeighborhoodHash(random_state=1, bits=3),
    lambda: Propagation(random_state=1, w=1),
    lambda: HadamardCode(base_graph_kernel=(NeighborhoodHash, {'random_state': 1, 'bits': 3}))],
                         ids=['NeighborhoodHash', 'Propagation', 'HadamardCode'])
def test_random_state(kernel, labels):
    """A random_state must always give the same values, although the order of a set can change."""
    # A small set has multiples of 1024 in the order in which they were added.
    # X and Y are the same graphs, but their labels are in another order.
    rs = np.random.RandomState(0)
    X, Y = list(), list()
    for (i, n) in enumerate(rs.randint(4, 9, size=16)):
        A = np.triu(rs.rand(n, n) < 0.5, 1).astype(int)
        L = {v: labels[(i + v) % 4] for v in range(n)}
        X.append([A + A.T, L])
        Y.append([A + A.T, dict(reversed(list(L.items())))])

    npt.assert_array_equal(kernel().fit_transform(X), kernel().fit_transform(Y))
    npt.assert_array_equal(kernel().fit(X[:5]).transform(X[5:]),
                           kernel().fit(Y[:5]).transform(Y[5:]))


def test_neighborhood_hash_without_labels():
    """A graph without labels is ignored, as the warning says."""
    graphs = [[[[0, 1], [1, 0]]], [[[0, 1], [1, 0]], {0: 'a', 1: 'b'}]]
    with pytest.warns(UserWarning, match='Labels must be provided'):
        npt.assert_array_equal(NeighborhoodHash().fit_transform(graphs), [[1.]])


def test_nspd_missing_distances():
    """If no two vertices of a graph have some distance, this distance does not count."""
    edges = {(0, 1), (1, 0), (1, 2), (2, 1), (2, 0), (0, 2)}
    triangle = [edges, dict.fromkeys(range(3), 0), dict.fromkeys(edges, 0)]
    edges = {(i, i + 1) for i in range(5)} | {(i + 1, i) for i in range(5)}
    path = [edges, dict.fromkeys(range(6), 0), dict.fromkeys(edges, 0)]

    # The radii 0 to 3 with the distances 0 and 1 for the triangle, and 0 to 4
    # for the path. Both only have single vertices in common, so radius 0.
    graphs = [triangle, triangle, path]
    K = NeighborhoodSubgraphPairwiseDistance().fit_transform(graphs)
    npt.assert_allclose(K, [[8, 8, 2], [8, 8, 2], [2, 2, 20]])

    s = 2/np.sqrt(8*20)
    K = NeighborhoodSubgraphPairwiseDistance(normalize=True).fit_transform(graphs)
    npt.assert_allclose(K, [[1, 1, s], [1, 1, s], [s, s, 1]])


def test_isolated_vertices_count():
    """A vertex without edges is compared like any other."""
    graphs = [write_as('WL-OA', graph)['set of edges'] for graph in GRAPHS]
    n = np.array([len(labels) for labels, _ in GRAPHS])

    # The first and the last graph have vertices x and y: 3 and 3, 2 and 1
    K = VertexHistogram().fit_transform(graphs)
    npt.assert_array_equal(K[0, [0, 3]], [3*3 + 3*3, 3*2 + 3*1])

    # Every vertex of a graph matches itself, in each of the n_iter + 1 levels
    K = WeisfeilerLehmanOptimalAssignment(n_iter=3).fit_transform(graphs)
    npt.assert_array_equal(np.diag(K), 4*n)

    # ... and in each dimension of its embedding: the graphs have fewer than 6
    # eigenvectors if they have fewer than 6 vertices
    K = PyramidMatch(d=6).fit_transform(graphs)
    npt.assert_array_equal(np.diag(K), n*n)


def test_graph_hopper_isolated_vertices():
    """A vertex is a path of one vertex."""
    triangle = {(0, 1), (1, 0), (1, 2), (2, 1), (2, 0), (0, 2)}
    graphs = [[set(), {0: [1.]}],
              [set(), {0: [1.], 1: [1.]}],
              [triangle, {0: [1.], 1: [1.], 2: [1.]}]]

    # With equal attributes, this counts the pairs of vertices in all pairs of
    # shortest paths that are equally long. The triangle has 3 paths of one
    # vertex, and 6 of two.
    K = GraphHopper(kernel_type='linear').fit_transform(graphs)
    npt.assert_allclose(K, [[1, 2, 3], [2, 4, 6], [3, 6, 3*3 + 2*6*6]])
