"""Tests that compare kernels with their definitions, written out as in the papers."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import itertools
import random

from collections import Counter
from functools import reduce
from operator import xor

import numpy as np
import numpy.testing as npt

from scipy.sparse.csgraph import connected_components
from scipy.sparse.csgraph import shortest_path

from grakel.kernels import GraphHopper
from grakel.kernels import MultiscaleLaplacian
from grakel.kernels import NeighborhoodHash
from grakel.kernels import NeighborhoodSubgraphPairwiseDistance
from grakel.kernels import SubgraphMatching
from grakel.kernels.graph_hopper import kernelmatrix2distmatrix

import pytest


def make_graphs(vertices=(1, 2, 3, 4, 4, 5, 5, 6)):
    """Make random graphs, each as an adjacency matrix, the labels of its vertices and of its edges."""
    rs = np.random.RandomState(0)
    graphs = list()
    for (i, n) in enumerate(vertices):
        A = np.zeros(shape=(n, n))
        edge_labels = dict()
        for (u, v) in itertools.combinations(range(n), 2):
            if rs.rand() < (0.4, 0.6, 0.8)[i % 3]:
                A[u, v] = A[v, u] = 1.
                edge_labels[u, v] = edge_labels[v, u] = 'pq'[rs.randint(2)]
        graphs.append([A, {v: 'xyz'[rs.randint(3)] for v in range(n)}, edge_labels])
    return graphs


def encode(graph, vertices, root):
    """Encode a rooted subgraph, so that exactly the isomorphic ones have the same code."""
    _, vertex_labels, edge_labels = graph
    codes = list()
    for order in itertools.permutations([v for v in vertices if v != root]):
        order = (root, ) + order
        codes.append((tuple(vertex_labels[v] for v in order),
                      tuple(edge_labels.get((u, v), '') for u in order for v in order)))
    return min(codes)


def neighborhood_subgraph_pairwise_distance(graphs, r_max, d_max):
    """Calculate the kernel of section 2.3 of :cite:`costa2010fast`, with an exact test for isomorphism."""
    distances = [shortest_path(A, unweighted=True) for (A, _, _) in graphs]
    K = np.zeros(shape=(len(graphs), len(graphs)))
    for r in range(r_max + 1):
        codes = [[encode(graph, np.flatnonzero(D[v] <= r), v) for v in range(len(D))]
                 for (graph, D) in zip(graphs, distances)]
        for d in range(d_max + 1):
            pairs = [Counter((code[u], code[v]) for (u, v) in zip(*np.nonzero(D == d)))
                     for (code, D) in zip(codes, distances)]
            k = np.array([[sum(times*y[pair] for (pair, times) in x.items()) for y in pairs]
                          for x in pairs], dtype=float)

            # Nothing is added for a graph that has no two vertices at this distance
            norm = np.sqrt(np.outer(np.diag(k), np.diag(k)))
            K += np.divide(k, norm, out=np.zeros_like(k), where=norm > 0)
    return K


def feature_space_laplacian(subgraphs, K, gamma, heta):
    """Calculate the kernel of definition 4 of :cite:`kondor2016multiscale` between all subgraphs.

    Each one is an adjacency matrix with the positions of its vertices in the
    base kernel K.
    """
    # The vertices as vectors, whose inner products are K
    v, w = np.linalg.eigh(K)
    Q = w[:, v > 1e-6]*np.sqrt(v[v > 1e-6])

    S = list()
    for (A, vertices) in subgraphs:
        L = np.diag(A.sum(axis=0)) - A + heta*np.eye(len(A))
        S.append(Q[vertices].T.dot(np.linalg.inv(L)).dot(Q[vertices]) + gamma*np.eye(Q.shape[1]))

    det, inv = np.linalg.det, np.linalg.inv
    return np.array([[det(inv(inv(x)/2 + inv(y)/2))**(1/2) / (det(x)**(1/4)*det(y)**(1/4)) for y in S]
                     for x in S])


def multiscale_laplacian(matrices, features, L, gamma, heta):
    """Calculate the kernel of definition 6 of :cite:`kondor2016multiscale`, without any samples."""
    phi = np.vstack(features)
    K = phi.dot(phi.T)

    ends = np.cumsum([len(A) for A in matrices])
    positions = [np.arange(end - len(A), end) for (A, end) in zip(matrices, ends)]
    for l in range(1, L + 1):
        subgraphs = list()
        for (A, position) in zip(matrices, positions):
            for distances in shortest_path(A, unweighted=True):
                # The radius doubles at each level, starting from 1
                near = np.flatnonzero(distances <= 2**(l - 1))
                subgraphs.append((A[near, :][:, near], position[near]))
        K = feature_space_laplacian(subgraphs, K, gamma, heta)
    return feature_space_laplacian(list(zip(matrices, positions)), K, gamma, heta)


def connected_subgraph_matching(x, y, k):
    """Count the isomorphisms between connected subgraphs of up to k vertices.

    See section 3.3.1 of :cite:`kriege2012subgraph`.
    """
    (A, vertex_labels_x, edge_labels_x), (_, vertex_labels_y, edge_labels_y) = x, y
    count = 0
    for size in range(1, k + 1):
        for s in itertools.combinations(range(len(vertex_labels_x)), size):
            if connected_components(A[s, :][:, s])[0] > 1:
                continue
            for t in itertools.permutations(range(len(vertex_labels_y)), size):
                count += (all(vertex_labels_x[u] == vertex_labels_y[v] for (u, v) in zip(s, t)) and
                          all(edge_labels_x.get((s[i], s[j])) == edge_labels_y.get((t[i], t[j]))
                              for (i, j) in itertools.combinations(range(size), 2)))
    return count


def shortest_paths(A):
    """List all shortest paths of a graph, starting with the single vertices."""
    distances = shortest_path(A, unweighted=True)
    paths = [(v, ) for v in range(len(A))]
    # The list grows during the loop, because a path can lead to longer ones
    for path in paths:
        for v in np.flatnonzero(A[path[-1]]):
            if distances[path[0], v] == len(path):
                paths.append(path + (v, ))
    return paths


def graph_hopper(matrices, features, node_kernel):
    """Calculate the kernel of section 2.1 of :cite:`feragen2013scalable`, one pair of paths after the other."""
    paths = [shortest_paths(A) for A in matrices]
    K = np.zeros(shape=(len(matrices), len(matrices)))
    for (i, j) in itertools.product(range(len(matrices)), repeat=2):
        for (p, q) in itertools.product(paths[i], paths[j]):
            if len(p) == len(q):
                K[i, j] += sum(node_kernel(features[i][u], features[j][v]) for (u, v) in zip(p, q))
    return K


def neighborhood_hash(graphs, R, nh_type):
    """Calculate the kernel of :cite:`Hido2009ALG`, with so many bits that no two hashes are equal by chance."""
    bits = 200

    def rot(x, o):
        # The first o bits move to the end
        x = format(x, 'b').zfill(bits)
        return int(x[o:] + x[:o], 2)

    alphabet = sorted({label for (_, vertex_labels, _) in graphs for label in vertex_labels.values()})
    rs = random.Random(1)
    hashes = {label: rs.getrandbits(bits) for label in alphabet}

    levels = list()
    for (A, vertex_labels, _) in graphs:
        labels = [hashes[vertex_labels[v]] for v in range(len(A))]
        levels.append(list())
        for _ in range(R):
            new_labels = list()
            for v in range(len(A)):
                neighbors = [labels[u] for u in np.flatnonzero(A[v])]
                if nh_type == 'count_sensitive':
                    neighbors = [rot(x ^ o, o) for (x, o) in Counter(neighbors).items()]
                new_labels.append(reduce(xor, neighbors, rot(labels[v], 1)))
            labels = new_labels
            levels[-1].append(Counter(labels))

    def compare(x, y):
        c = sum((x & y).values())
        return c / (sum(x.values()) + sum(y.values()) - c)

    return np.array([[np.mean([compare(*level) for level in zip(x, y)]) for y in levels] for x in levels])


@pytest.mark.parametrize('r, d', [(0, 0), (0, 3), (1, 1), (2, 0), (1, 4), (3, 4)])
def test_nspd(r, d):
    """Pairs of neighborhoods are equal if they are isomorphic, whatever their vertices are called."""
    graphs = make_graphs()
    K = neighborhood_subgraph_pairwise_distance(graphs, r, d)

    kernel = NeighborhoodSubgraphPairwiseDistance(r=r, d=d)
    npt.assert_allclose(kernel.fit_transform(graphs), K, atol=1e-9)
    npt.assert_allclose(kernel.fit(graphs[:5]).transform(graphs[5:]), K[5:, :5], atol=1e-9)


def test_nspd_distances_inside_the_neighborhood():
    """The code of a neighborhood only depends on its own vertices and edges."""
    # Radius 2 gives 5 vertices in a row, in a cycle of 6 and in a long path. In the
    # whole cycle, the two ends of the row are at distance 2, but inside the row at 4.
    cycle, path = np.zeros(shape=(6, 6)), np.zeros(shape=(9, 9))
    for i in range(6):
        cycle[i, (i + 1) % 6] = cycle[(i + 1) % 6, i] = 1.
    for i in range(8):
        path[i, i + 1] = path[i + 1, i] = 1.
    graphs = [[A, dict.fromkeys(range(len(A)), 'x'), dict.fromkeys(zip(*np.nonzero(A)), 'p')]
              for A in (cycle, path)]

    K = NeighborhoodSubgraphPairwiseDistance(r=2, d=2).fit_transform(graphs)
    npt.assert_allclose(K, neighborhood_subgraph_pairwise_distance(graphs, 2, 2))

    # All 6 vertices of the cycle have the same neighborhood as those in the middle
    # of the path: these are 9 for radius 0, 7 for radius 1 and 5 for radius 2
    K = NeighborhoodSubgraphPairwiseDistance(r=2, d=0).fit_transform(graphs)
    npt.assert_allclose(K[0, 1], 1 + 7/np.sqrt(7**2 + 2**2) + 5/np.sqrt(5**2 + 2**2 + 2**2))


@pytest.mark.parametrize('a, b, equal', [(1, 1., True), (1, '1', False), ('αβ', 'αγ', False)])
def test_nspd_labels(a, b, equal):
    """Labels are the same if Python says so."""
    edges = {(0, 1), (1, 0)}
    graphs = [[edges, dict.fromkeys(range(2), label), dict.fromkeys(edges, label)] for label in (a, b)]
    K = NeighborhoodSubgraphPairwiseDistance(normalize=True).fit_transform(graphs)
    npt.assert_allclose(K, [[1, equal], [equal, 1]])


@pytest.mark.parametrize('L', [0, 1, 2, 3])
@pytest.mark.parametrize('labels', [True, False])
def test_multiscale_laplacian(L, labels):
    """If all vertices are samples, and all eigenvectors are used, nothing is approximated."""
    matrices = [A for (A, _, _) in make_graphs(vertices=(3, 4, 4, 5, 5, 6))]
    ends = np.cumsum([len(A) for A in matrices])
    rs = np.random.RandomState(0)
    if labels:
        # Labels that are equally common have the same eigenvalue
        features = np.eye(3)[rs.permutation(np.repeat(range(3), 9))]
    else:
        features = rs.rand(ends[-1], 2)
    features = np.split(features, ends[:-1])
    graphs = [[A, dict(enumerate(phi.tolist()))] for (A, phi) in zip(matrices, features)]
    K = multiscale_laplacian(matrices, features, L=L, gamma=0.1, heta=0.1)

    kernel = MultiscaleLaplacian(L=L, P=int(ends[-1]), n_samples=int(ends[-1]), gamma=0.1, heta=0.1,
                                 random_state=0)
    npt.assert_allclose(kernel.fit_transform(graphs), K, rtol=1e-6)
    npt.assert_allclose(np.diag(K), 1)


def test_multiscale_laplacian_few_vertices():
    """There can be fewer vertices than eigenvectors to choose from, which are 10 by default."""
    graphs = [[[[0, 1], [1, 0]], {0: [1.], 1: [2.]}],
              [[[0, 1, 0], [1, 0, 1], [0, 1, 0]], {0: [1.], 1: [2.], 2: [1.]}]]
    K = MultiscaleLaplacian(random_state=0).fit_transform(graphs)
    npt.assert_allclose(np.diag(K), 1)
    assert 0 < K[0, 1] < 1


@pytest.mark.parametrize('k', [1, 2, 3, 4])
def test_subgraph_matching(k):
    """Only connected subgraphs count."""
    graphs = make_graphs(vertices=(1, 2, 3, 4, 4, 5))
    K = [[connected_subgraph_matching(x, y, k) for y in graphs] for x in graphs]
    npt.assert_allclose(SubgraphMatching(k=k).fit_transform(graphs), K)


@pytest.mark.parametrize('bits', [20, 64, 100])
@pytest.mark.parametrize('nh_type', ['simple', 'count_sensitive'])
def test_neighborhood_hash(nh_type, bits):
    """Hashes can cancel each other, also those of labels that fit has not seen."""
    graphs = make_graphs(vertices=(2, 3, 4, 5, 6)*2)
    for (_, vertex_labels, _) in graphs[5:]:
        vertex_labels.update({v: 'new' for (v, label) in vertex_labels.items() if label == 'x'})
    K = neighborhood_hash(graphs, R=3, nh_type=nh_type)

    kernel = NeighborhoodHash(R=3, nh_type=nh_type, bits=bits, random_state=0)
    npt.assert_allclose(kernel.fit_transform(graphs), K)
    npt.assert_allclose(kernel.fit(graphs[:5]).transform(graphs[5:]), K[5:, :5])


@pytest.mark.parametrize('nh_type', ['simple', 'count_sensitive'])
def test_neighborhood_hash_chance(nh_type):
    """By default there are enough bits, so that the values do not depend on the random hashes."""
    graphs = make_graphs(vertices=(20, )*30)
    K = neighborhood_hash(graphs, R=3, nh_type=nh_type)
    for _ in range(3):
        npt.assert_allclose(NeighborhoodHash(nh_type=nh_type).fit_transform(graphs), K)

    # There are more than 256 different neighborhoods, so 8 bits are not enough
    K_8 = NeighborhoodHash(nh_type=nh_type, bits=8, random_state=0).fit_transform(graphs)
    assert np.mean(np.abs(K_8 - K) > 1e-9) > 0.1


def test_neighborhood_hash_random_state():
    """With few bits, a random_state still gives the values of version 0.1.12."""
    graphs = make_graphs()
    for (_, vertex_labels, _) in graphs:
        vertex_labels.update({v: 'xyz'.index(label) for (v, label) in vertex_labels.items()})
    K = NeighborhoodHash(bits=3, random_state=0).fit_transform(graphs)
    npt.assert_allclose(K[-1], [1/6, 13/63, 13/56, 199/756, 13/108, 293/840, 59/216, 1])


def test_neighborhood_hash_many_neighbors():
    """A hash keeps its number of bits, also if a vertex has more equal neighbors than there are hashes."""
    rs = np.random.RandomState(0)
    for (A, vertex_labels, _) in make_graphs(vertices=(25, )*12):
        # The same graph, but its vertices are numbered differently
        p = rs.permutation(len(A))
        graphs = [[A, vertex_labels], [A[np.ix_(p, p)], {i: vertex_labels[v] for (i, v) in enumerate(p)}]]
        kernel = NeighborhoodHash(nh_type='count_sensitive', bits=2, random_state=0)
        npt.assert_array_equal(kernel.fit_transform(graphs), np.ones(shape=(2, 2)))


def test_neighborhood_hash_few_bits():
    """There can be more labels than hashes. A label keeps its hash in the next transform."""
    graphs = [[[[0]], {0: label}] for label in 'abcdef']
    kernel = NeighborhoodHash(bits=2, random_state=0)
    npt.assert_array_equal(kernel.fit_transform(graphs[:4]), np.eye(4))
    with pytest.warns(UserWarning, match='more labels than hashes'):
        K = kernel.transform(graphs)
    npt.assert_array_equal(K[:4], np.eye(4))
    npt.assert_array_equal(kernel.transform(graphs), K)


@pytest.mark.parametrize('kernel_type, node_kernel', [
    ('linear', np.dot),
    ('gaussian', lambda x, y: np.exp(-np.sum((x - y)**2))),
    (('gaussian', 0.3), lambda x, y: np.exp(-0.3*np.sum((x - y)**2))),
    ('bridge', lambda x, y: max(0, 4 - np.linalg.norm(x - y))/4),
    (lambda x, y: np.sum(x[0].dot(y[0].T)*x[1].dot(y[1].T)), np.dot),
])
def test_graph_hopper(kernel_type, node_kernel):
    """Shortest paths of the same length are compared vertex by vertex."""
    matrices = [A for (A, _, _) in make_graphs()]
    rs = np.random.RandomState(0)
    features = [6*rs.rand(len(A), 2) for A in matrices]
    graphs = [[A, dict(enumerate(phi.tolist()))] for (A, phi) in zip(matrices, features)]
    K = graph_hopper(matrices, features, node_kernel)

    kernel = GraphHopper(kernel_type=kernel_type)
    npt.assert_allclose(kernel.fit_transform(graphs), K)
    npt.assert_allclose(kernel.fit(graphs[:5]).transform(graphs[5:]), K[5:, :5])


def test_graph_hopper_equal_attributes():
    """Because of rounding, the inner product of equal vectors can differ from their squared norm."""
    K = np.array([[1, np.nextafter(1, 2)], [np.nextafter(1, 2), 1]])
    npt.assert_array_equal(kernelmatrix2distmatrix(K), np.zeros(shape=(2, 2)))
