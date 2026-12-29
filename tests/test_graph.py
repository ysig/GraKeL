"""Tests for the Graph class."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import pickle

from collections import defaultdict

import numpy as np
import numpy.testing as npt

from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from grakel.graph import Graph

import pytest

global verbose

# Add extra arguments for allowing unit testing
if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(
        description='A test file for all `Graph` type objects')
    parser.add_argument(
        '--verbose',
        help='verbose outputs on stdout',
        action="store_true")
    parser.add_argument(
        '--ignore_warnings',
        help='ignore warnings produced by kernel executions',
        action="store_true")

    args = parser.parse_args()
    verbose = bool(args.verbose)

    if bool(args.ignore_warnings):
        import warnings
        warnings.filterwarnings('ignore', category=UserWarning)
else:
    import warnings
    warnings.filterwarnings('ignore', category=UserWarning)
    verbose = False


def test_graph_adjacency():
    """Testing Graph object consistency for an adjacency-type initialization object."""
    # Input
    X = np.array([[1, 1, 0, 3], [1, 0, 0, 2], [2, 3, 0, 1], [1, 0, 0, 0]])
    labels = {0: 'banana', 1: 'cherry', 2: 'banana', 3: 'cherry'}

    # try all formats
    g = dict()
    g["auto"] = Graph(X, labels, {}, "auto")
    g["dict"] = Graph(X, labels, {}, "dictionary")
    g["adjc"] = Graph(X, labels, {}, "adjacency")
    g["all"] = Graph(X, labels, {}, "all")

    # Desired output label group
    desired_output_label_group = {'cherry': [1, 3], 'banana': [0, 2]}

    for k in g.keys():
        gklg = g[k].get_label_group()
        if verbose:
            print(k)
            print(gklg, '\n')
        else:
            npt.assert_equal(desired_output_label_group, gklg)

    # Desired Shortest path matrix
    spm_do = [[0., 1., float("Inf"), 3.],
              [1., 0., float("Inf"), 2.],
              [2., 3., 0., 1.],
              [1., 2., float("Inf"), 0.]]

    for k in g.keys():
        spm, spl = g[k].build_shortest_path_matrix(algorithm_type="auto")
        if verbose:
            print(k)
            print(spm, '\n', spl, '\n')
        else:
            npt.assert_array_equal(spm, spm_do)
            npt.assert_equal(spl, labels)


def test_graph_edge_dictionary():
    """Testing Graph object consistency for an edge-dictionary-type initialization object."""
    # Input
    X = {'a': {'a': 1, 'b': 1, 'd': 3},
         'b': {'a': 1, 'd': 2},
         'c': {'a': 2, 'b': 3, 'd': 1},
         'd': {'a': 1}}

    labels = {'a': 'banana', 'b': 'cherry', 'c': 'banana', 'd': 'cherry'}

    # Test for all Graph formats
    g = dict()
    g["auto"] = Graph(X, labels, {}, "auto")
    g["dict"] = Graph(X, labels, {}, "dictionary")
    g["adjc"] = Graph(X, labels, {}, "adjacency")
    g["all"] = Graph(X, labels, {}, "all")

    # Desired output label group
    desired_output_label_group = {'cherry': set(['d', 'b']),
                                  'banana': set(['a', 'c'])}
    desired_output_label_group_idx = {'banana': set([0, 2]),
                                      'cherry': set([1, 3])}

    def proper_dict(x):
        return {key: set(x[key]) for key in x.keys()}

    for k in g.keys():
        gklg = g[k].get_label_group()
        if verbose:
            print(k)
            print(gklg, '\n')
        else:
            if (k == "adjc"):
                npt.assert_equal(
                    desired_output_label_group_idx,
                    proper_dict(gklg))
            else:
                npt.assert_equal(
                    desired_output_label_group,
                    proper_dict(gklg))

    # Desired Shortest path matrix
    spm_do = [[0., 1., float("Inf"), 3.],
              [1., 0., float("Inf"), 2.],
              [2., 3., 0., 1.],
              [1., 2., float("Inf"), 0.]]

    desired_labels = {0: 'banana', 1: 'cherry', 2: 'banana', 3: 'cherry'}

    for k in g.keys():
        spm, spl = g[k].build_shortest_path_matrix(algorithm_type="auto")
        if verbose:
            print(k)
            print(spm, '\n', spl, '\n')
        else:
            npt.assert_array_equal(spm, spm_do)
            npt.assert_equal(spl, desired_labels)


def test_graph_repr():
    """Test that a graph can be printed in either format (issue #102)."""
    gd = Graph({0: {1: 1.0, 2: 1.0}, 1: {0: 1.0, 2: 1.0}, 2: {0: 1.0, 1: 1.0}},
               node_labels={0: 'A', 1: 'B', 2: 'C'},
               graph_format='dictionary')
    ga = Graph(np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]),
               node_labels={0: 'A', 1: 'B', 2: 'C'},
               graph_format='adjacency')

    for g in (gd, ga):
        out = str(g)
        assert '#vertices' in out
        assert '#edges' in out

    assert '#node_labels' in str(gd)

    # "any" has to be accepted by both, not just get_vertices
    npt.assert_equal(sorted(map(str, gd.get_edges('any'))),
                     sorted(map(str, gd.get_edges('dictionary'))))


def test_graph_isolated_vertices():
    """A labelled vertex without edges is a vertex, however the edges are written."""
    labels = {'b': 1, 'd': 2, 'a': 3, 'c': 4}
    neighbors = {'b': {'d': 1.}, 'd': {'b': 1.}}

    for edges in ({('b', 'd'), ('d', 'b')},
                  [('b', 'd'), ('d', 'b')],
                  {('b', 'd'): 1., ('d', 'b'): 1.},
                  {'b': ['d'], 'd': ['b']},
                  neighbors):
        for graph_format in ('auto', 'dictionary', 'adjacency', 'all'):
            g = Graph(edges, labels, graph_format=graph_format)
            assert g.nv() == 4

            # vertices are sorted: a, b, c, d
            A = np.zeros((4, 4))
            A[1, 3] = A[3, 1] = 1.
            npt.assert_array_equal(g.get_adjacency_matrix(), A)
            assert g.get_labels(purpose='adjacency') == {0: 3, 1: 1, 2: 4, 3: 2}

        g = Graph(edges, labels)
        assert g.get_vertices(purpose='dictionary') == set(labels)
        assert g.get_edge_dictionary() == {'a': {}, 'b': {'d': 1.}, 'c': {}, 'd': {'b': 1.}}

    # The dictionary of the user stays as it was
    assert neighbors == {'b': {'d': 1.}, 'd': {'b': 1.}}

    # A vertex may also be listed without a label
    assert Graph({'b': ['d'], 'd': ['b'], 'a': []}).nv() == 3


def test_graph_no_edges():
    """A graph without edges is only missing the labels of its vertices, if any."""
    for edges in (set(), list(), dict(), {0: [], 1: []}, {0: {}, 1: {}}, np.zeros((2, 2))):
        g = Graph(edges, {0: 'a', 1: 'b'})
        for purpose in ('adjacency', 'dictionary'):
            assert g.get_labels(purpose=purpose) == {0: 'a', 1: 'b'}
            assert g.get_labels(purpose=purpose, label_type='edge') == {}
        npt.assert_array_equal(g.get_adjacency_matrix(), np.zeros((2, 2)))

    # The labels of existing edges can be missing
    g = Graph({(0, 1), (1, 0)}, {0: 'a', 1: 'b'})
    for purpose in ('adjacency', 'dictionary'):
        assert g.get_labels(purpose=purpose, label_type='edge', return_none=True) is None
        with pytest.raises(ValueError):
            g.get_labels(purpose=purpose, label_type='edge')


def test_graph_both_formats():
    """In both formats, the edge dictionary has the vertices that the labels have."""
    edges, labels = {('b', 'd'): 1., ('d', 'b'): 2.}, {'b': 1, 'd': 2, 'a': 3}

    for g in (Graph(edges, labels, graph_format='all'), Graph(edges, labels)):
        g.desired_format('adjacency')
        assert g.get_edge_dictionary() == {'a': {}, 'b': {'d': 1.}, 'd': {'b': 2.}}
        assert g.get_labels(purpose='dictionary') == labels

        # A graph from a pickle has both formats as well
        g = pickle.loads(pickle.dumps(g))
        g.desired_format('all')
        assert g.get_edge_dictionary() == {'a': {}, 'b': {'d': 1.}, 'd': {'b': 2.}}
        npt.assert_array_equal(g.get_adjacency_matrix(), [[0, 0, 0], [0, 0, 1], [0, 2, 0]])


def test_graph_neighbors():
    """Both formats give the same neighbors, and the same weights of the edges to them."""
    g = Graph({0: {1: 2.}, 1: {2: 3.}, 2: {0: 0.5, 1: 1.}}, graph_format='all')
    for purpose in ('adjacency', 'dictionary', 'any'):
        assert sorted(g.neighbors(2, purpose=purpose)) == [0, 1]
        assert g.neighbors(2, purpose=purpose, with_weights=True) == {0: 0.5, 1: 1.}


def test_graph_sparse_matrix():
    """A sparse matrix has to become an array: products of a np.matrix are different."""
    A = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]])
    B = Graph(csr_matrix(A)).get_adjacency_matrix()
    assert type(B) is np.ndarray
    npt.assert_array_equal(B, A)


def test_graph_labels_with_default():
    """Every vertex needs a label, which may be a default."""
    edges = {('a', 'b'), ('b', 'a'), ('b', 'c'), ('c', 'b')}
    for graph_format in ('adjacency', 'all'):
        g = Graph(edges, defaultdict(lambda: 'x', b='y'), graph_format=graph_format)
        assert g.get_labels(purpose='adjacency') == {0: 'x', 1: 'y', 2: 'x'}

        with pytest.raises(ValueError, match='every vertex'):
            Graph(edges, {'b': 'y'}, graph_format=graph_format)


def test_graphs_share_labels_with_default():
    """A vertex of one graph must not become a vertex of the next one."""
    labels = defaultdict(lambda: 'x', a='y')
    for graph_format in ('adjacency', 'dictionary', 'all'):
        for b in ('b', 'c'):
            g = Graph({('a', b), (b, 'a')}, labels, graph_format=graph_format)
            # A defaultdict keeps the defaults that were looked up
            vertices = sorted(g.get_vertices(purpose='any'))
            assert [g.get_labels(purpose='any')[v] for v in vertices] == ['y', 'x']
    assert labels == {'a': 'y'}


def test_subgraph_edge_labels():
    """A subgraph keeps the labels of its edges in either format."""
    edge_labels = {(0, 1): 'p', (1, 0): 'p', (1, 2): 'q', (2, 1): 'q'}
    A = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])

    for g, purpose in ((Graph(set(edge_labels), {0: 'a', 1: 'b', 2: 'c'}, edge_labels), 'dictionary'),
                       (Graph(A, {0: 'a', 1: 'b', 2: 'c'}, edge_labels), 'adjacency')):
        labels = g.get_subgraph([1, 2]).get_labels(purpose=purpose, label_type='edge')
        assert sorted(labels.values()) == ['q', 'q']


@pytest.mark.parametrize('r, d', [(0, 0), (0, 3), (1, 1), (3, 2), (2, 5), (4, 4)])
@pytest.mark.parametrize('purpose', ['adjacency', 'dictionary'])
def test_graph_neighborhoods(r, d, purpose):
    """A neighborhood of level l has all vertices at a distance of at most l."""
    for shape in ('path', 'cycle'):
        A = np.eye(9, k=1) + np.eye(9, k=-1)
        if shape == 'cycle':
            A[0, 8] = A[8, 0] = 1.
        distances = shortest_path(A)
        g = Graph(A, graph_format='all')

        N, D, pairs = g.produce_neighborhoods(r=r, d=d, purpose=purpose, with_distances=True)
        assert sorted(N) == list(range(r + 1))
        for (level, neighborhoods) in N.items():
            for v in range(9):
                npt.assert_array_equal(sorted(neighborhoods[v]), np.flatnonzero(distances[v] <= level))
        assert sorted(D) == list(range(d + 1))
        for (level, at_distance) in D.items():
            assert at_distance == set(zip(*np.nonzero(distances == level)))
            assert all(pairs[p] == level for p in at_distance)

        # The distances do not change the neighborhoods
        without = g.produce_neighborhoods(r=r, purpose=purpose)
        assert {level: {v: sorted(ne) for (v, ne) in n.items()} for (level, n) in without.items()} == \
            {level: {v: sorted(ne) for (v, ne) in n.items()} for (level, n) in N.items()}


def test_graph_neighborhoods_double():
    """The radius can also double from each level to the next one."""
    A = np.eye(12, k=1) + np.eye(12, k=-1)
    distances = shortest_path(A)
    g = Graph(A)

    N = g.produce_neighborhoods(r=4, double=True)
    for (level, radius) in enumerate([0, 1, 2, 4, 8]):
        for v in range(12):
            npt.assert_array_equal(sorted(N[level][v]), np.flatnonzero(distances[v] <= radius))

    with pytest.raises(ValueError):
        g.produce_neighborhoods(r=4, d=2, with_distances=True, double=True)


if __name__ == '__main__':
    test_graph_adjacency()
    test_graph_edge_dictionary()
    test_graph_repr()
    test_graph_isolated_vertices()
    test_graph_no_edges()
    test_graph_both_formats()
    test_graph_neighbors()
    test_graph_sparse_matrix()
    test_graph_labels_with_default()
    test_graphs_share_labels_with_default()
    test_subgraph_edge_labels()
