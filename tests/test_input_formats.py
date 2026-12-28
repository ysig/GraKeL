"""The way a graph is written must not change what a kernel computes."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import pickle

import numpy as np
import numpy.testing as npt

from scipy.sparse import csr_matrix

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
    'NeighborhoodHash': lambda: NeighborhoodHash(random_state=0),
    'NSPD': lambda: NeighborhoodSubgraphPairwiseDistance(),
    'OddSth': lambda: OddSth(),
    'Propagation': lambda: Propagation(random_state=0),
    'SubgraphMatching': lambda: SubgraphMatching(k=3),
    'SvmTheta': lambda: SvmTheta(random_state=0),
    'WeisfeilerLehman': lambda: WeisfeilerLehman(n_iter=3),
    'WeisfeilerLehman-SP': lambda: WeisfeilerLehman(n_iter=2, base_graph_kernel=ShortestPath),
    'WeisfeilerLehman-EH': lambda: WeisfeilerLehman(n_iter=2, base_graph_kernel=EdgeHistogram),
    'WL-OA': lambda: WeisfeilerLehmanOptimalAssignment(n_iter=3),
    'WL-OA-sparse': lambda: WeisfeilerLehmanOptimalAssignment(n_iter=3, sparse=True),
    'WWL': lambda: WassersteinWeisfeilerLehman(n_iter=3),
    'HadamardCode': lambda: HadamardCode(n_iter=2, base_graph_kernel=VertexHistogram),
    'HadamardCode-SP': lambda: HadamardCode(n_iter=2, base_graph_kernel=ShortestPath),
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
# No edges at all
EDGELESS = [('x', []), ('xyx', []), ('xyxyxyxyxyxy', [])]


def write_as(kernel, graph):
    """Write a graph in every supported way."""
    vertex_labels, edges = graph
    n = len(vertex_labels)
    if kernel in ATTRIBUTE_KERNELS:
        vertex_labels = [[1., 0.5] if label == 'x' else [0., 2.] for label in vertex_labels]

    edges = {tuple(map('abcdefghijkl'.index, e)): 'pq'[i % 2] for i, e in enumerate(edges)}
    edges.update({(j, i): label for (i, j), label in edges.items()})
    A = np.zeros((n, n))
    for (i, j) in edges:
        A[i, j] = 1.

    # The vertices of a matrix are 0, 1, ..., those of a dictionary have names
    def name(i):
        return 'v%02d' % (3*i + 1)

    vl, el = dict(enumerate(vertex_labels)), edges
    names = [name(i) for i in range(n)]
    vl_names = dict(zip(names, vertex_labels))
    el_names = {(name(i), name(j)): label for (i, j), label in edges.items()}
    neighbors = {name(i): [name(j) for j in np.flatnonzero(A[i])] for i in range(n)}

    ways = {
        'matrix': [A, vl, el],
        'nested list': [A.tolist(), vl, el],
        'sparse matrix': [csr_matrix(A), vl, el],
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
        def graphs():
            return [Graph(*write_as(kernel, graph)[way]) for graph in GRAPHS]
        K = KERNELS[kernel]().fit_transform(graphs())

        for other in (ShortestPath(with_labels=False),
                      ShortestPath(with_labels=False, algorithm_type='dijkstra')):
            used = graphs()
            other.fit_transform(used)
            npt.assert_allclose(KERNELS[kernel]().fit_transform(used), K, rtol=1e-6, atol=1e-9)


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
