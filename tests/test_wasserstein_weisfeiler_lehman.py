"""Tests for the values of the Wasserstein Weisfeiler-Lehman kernel."""
# Author: SneachChea <https://github.com/SneachChea>
# License: BSD 3 clause
from collections import defaultdict
from fractions import Fraction

import numpy as np
import numpy.testing as npt

from scipy.sparse import csr_matrix
from sklearn.exceptions import NotFittedError

from grakel import Graph
from grakel import GraphKernel
from grakel.kernels import WassersteinWeisfeilerLehman

import pytest


@pytest.mark.parametrize("n_iter, distance", [(0, 0), (1, 0.5), (2, 2 / 3)])
def test_categorical_wl_trajectory(n_iter, distance):
    """Every iteration of Weisfeiler-Lehman adds a label to the comparison."""
    # All initial labels agree; all refined labels differ (degree 1 vs 0).
    edge = ({"b": {"a": 1}, "a": {"b": 1}}, {"b": "red", "a": "red"})
    isolated = (np.zeros((3, 3)), dict.fromkeys(range(3), "red"))
    expected = np.exp(-2 * distance)
    kernel = WassersteinWeisfeilerLehman(n_iter=n_iter, gamma=2)
    npt.assert_allclose(kernel.fit_transform([edge, isolated]), [[1, expected], [expected, 1]])


def test_categorical_transport_matches_shared_color_at_every_depth():
    """Only the vertices that do not have a partner with the same labels are moved."""
    # Only 1/6 of the mass changes color, even with multiple refinements.
    left = (np.zeros((2, 2)), {0: "red", 1: "blue"})
    right = (np.zeros((3, 3)), {0: "red", 1: "red", 2: "blue"})
    npt.assert_allclose(WassersteinWeisfeilerLehman().fit([left]).transform([right]),
                        [[np.exp(-1 / 6)]])


def test_identical_categorical_distributions_stay_one_at_large_gamma():
    """Rounding errors in the distance of equal graphs must not count, whatever gamma is."""
    graph = (np.zeros((22, 22)), dict(enumerate(["red"] + ["blue"] * 6 + ["green"] * 15)))
    kernel = WassersteinWeisfeilerLehman(n_iter=0, gamma=1e16)
    npt.assert_allclose(kernel.fit([graph]).transform([graph]), [[1]])


def test_continuous_transport_with_unequal_graph_sizes():
    """All vertices of a graph have the same weight, one divided by their number."""
    # Mass 1/3 stays at zero; all the remaining mass moves a distance of 2.
    left = (np.zeros((2, 2)), {0: [0, 0], 1: [4, 0]})
    right = (np.zeros((3, 3)), {0: [0, 0], 1: [2, 0], 2: [2, 0]})
    kernel = WassersteinWeisfeilerLehman(n_iter=0, with_attributes=True, n_jobs=2)
    expected = np.exp(-4 / 3)
    npt.assert_allclose(kernel.fit_transform([left, right]), [[1, expected], [expected, 1]])
    npt.assert_allclose(kernel.transform([right]), [[expected, 1]])


def test_continuous_weighted_propagation():
    """The attributes of the neighbors are averaged with the weights of the edges."""
    # In initial attribute order [0, 2], one update gives [2, 1] and [1, 1].
    # The cheapest plan matches equal initial attributes, so W1 = 1/2.
    weighted = Graph({"b": {"a": 2}, "a": {"b": 2}},
                     {"b": [0], "a": [2]}, graph_format="dictionary")
    unit = ([[0, 1], [1, 0]], {0: [0], 1: [2]})
    kernel = WassersteinWeisfeilerLehman(n_iter=1, with_attributes=True)
    npt.assert_allclose(kernel.fit([weighted]).transform([unit]), [[np.exp(-0.5)]])


@pytest.mark.parametrize("name", ["WWL", "wasserstein_weisfeiler_lehman"])
def test_graphkernel_dispatch(name):
    """The kernel has two names inside GraphKernel."""
    left = ([[0]], {0: 1})
    right = ([[0]], {0: 2})
    kernel = GraphKernel(kernel={"name": name, "n_iter": 0, "gamma": 2}, normalize=True)
    npt.assert_allclose(kernel.fit_transform([left]), [[1]])
    npt.assert_allclose(kernel.transform([right]), [[np.exp(-2)]])


def test_transform_keeps_unseen_labels_distinct_and_can_refit():
    """Labels that fit has not seen are different from all others."""
    train = ([[0]], {0: "train"})
    unseen = ([[0]], {0: "new"})
    kernel = WassersteinWeisfeilerLehman(normalize=True).fit([train, train])
    npt.assert_allclose(kernel.transform([unseen, train]), [[np.exp(-1)] * 2, [1, 1]])
    npt.assert_allclose(kernel.transform([unseen]), [[np.exp(-1)] * 2])
    npt.assert_allclose(kernel.fit([unseen]).diagonal(), [1])
    npt.assert_allclose(kernel.transform([unseen]), [[1]])


def test_continuous_transform_uses_original_attribute_units():
    """Attributes are taken as they are, also in transform."""
    left = ([[0]], {0: [0, 0]})
    right = ([[0]], {0: [3, 4]})
    kernel = WassersteinWeisfeilerLehman(n_iter=1, with_attributes=True).fit([left])
    npt.assert_allclose(kernel.transform([right]), [[np.exp(-np.sqrt(31.25))]])
    npt.assert_allclose(kernel.transform([right, left]), [[np.exp(-np.sqrt(31.25))], [1]])
    with pytest.raises(ValueError, match="dimension"):
        kernel.transform([([[0]], {0: [1]})])


def test_unlabeled_graph_uses_degrees():
    """Without labels, the vertices are labeled by their degree."""
    edge = [[0, 1], [1, 0]]
    kernel = WassersteinWeisfeilerLehman()
    npt.assert_allclose(kernel.fit([(edge,)]).transform([(edge, {0: 1, 1: 1})]), [[1]])


@pytest.mark.parametrize("with_attributes", [False, True])
def test_vertex_permutation_preserves_similarity(with_attributes):
    """The names and the order of the vertices do not count."""
    left = ([[0, 1, 0], [1, 0, 1], [0, 1, 0]], {0: 1, 1: 2, 2: 3})
    right = ({"y": {"z": 1, "x": 1}, "z": {"y": 1}, "x": {"y": 1}},
             {"y": 2, "z": 1, "x": 3})
    kernel = WassersteinWeisfeilerLehman(n_iter=2, with_attributes=with_attributes)
    npt.assert_allclose(kernel.fit([left]).transform([right]), [[1]])


@pytest.mark.parametrize("with_attributes", [False, True])
def test_sparse_adjacency_matches_dense(with_attributes):
    """A sparse matrix is the same graph as a dense one."""
    adjacency = np.array([[0, 1], [1, 0]])
    values = {0: 1, 1: 2}
    sparse = (csr_matrix(adjacency), values)
    kernel = WassersteinWeisfeilerLehman(with_attributes=with_attributes)
    npt.assert_allclose(kernel.fit([(adjacency, values)]).transform([sparse]), [[1]])


@pytest.mark.parametrize("with_attributes", [False, True])
def test_labels_of_other_vertices_do_not_change_a_matrix(with_attributes):
    """Labels of vertices that a matrix does not have are ignored."""
    adjacency = np.array([[0, 1], [1, 0]])
    own, more = {0: 1, 1: 2}, {0: 1, 1: 2, 2: 3}
    kernel = WassersteinWeisfeilerLehman(with_attributes=with_attributes).fit([(adjacency, own)])
    npt.assert_allclose(kernel.transform([(adjacency, more), (csr_matrix(adjacency), more)]), [[1], [1]])


@pytest.mark.parametrize("with_attributes", [False, True])
def test_labels_may_have_a_default(with_attributes):
    """A dictionary of labels may have a default value, and is not changed."""
    adjacency = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
    labels = defaultdict(lambda: 3, {1: 5})
    ways = [adjacency, csr_matrix(adjacency), {(0, 1), (1, 0), (1, 2), (2, 1)}]
    graphs = [make(way, labels) for way in ways for make in (lambda *graph: graph, Graph)]
    kernel = WassersteinWeisfeilerLehman(with_attributes=with_attributes)
    kernel.fit([(adjacency, {0: 3, 1: 5, 2: 3})])
    npt.assert_allclose(kernel.transform(graphs), np.ones((6, 1)))
    assert labels == {1: 5}


def test_categorical_sparse_adjacency_stays_sparse():
    """With labels, a sparse matrix is not made dense."""
    class SparseOnly(csr_matrix):
        """A matrix that refuses to become dense."""

        def todense(self, *args, **kwargs):
            """Fail."""
            pytest.fail("WWL must not densify categorical sparse input")

        toarray = todense

    # Row zero has two entries that cancel, and one that is zero
    sparse = SparseOnly(([1, -1, 0, 2], [1, 1, 0, 0], [0, 3, 4]), shape=(2, 2))
    dense = [[0, 0], [2, 0]]
    kernel = GraphKernel(kernel="WWL")
    npt.assert_allclose(kernel.fit_transform([(sparse,), (dense,)]), np.ones((2, 2)))
    npt.assert_allclose(kernel.transform([(sparse,)]), [[1, 1]])
    assert sparse.nnz == 4


def test_categorical_dictionary_graph_accepts_real_weights():
    """With labels, any positive weight is an edge."""
    graph = Graph({"a": {"b": Fraction(1, 2)}, "b": {}}, graph_format="dictionary")
    dense = [[0, 0.5], [0, 0]]
    kernel = WassersteinWeisfeilerLehman().fit([(dense,)])
    npt.assert_allclose(kernel.transform([graph]), [[1]])


def test_continuous_transport_preserves_small_costs():
    """Small distances between attributes count if gamma is large."""
    adjacency = np.zeros((2, 2))
    graph = (adjacency, {0: 0.0, 1: 1e-9})
    swapped = (adjacency, {0: 1e-9, 1: 0.0})
    different = (adjacency, {0: 1e-9, 1: 2e-9})
    kernel = WassersteinWeisfeilerLehman(n_iter=0, gamma=1e9, with_attributes=True)
    npt.assert_allclose(kernel.fit([graph]).transform([graph, swapped, different]),
                        [[1], [1], [np.exp(-1)]])


@pytest.mark.parametrize("scale", [1e-170, 1e160])
@pytest.mark.parametrize("size", [1, 2])
def test_continuous_distance_stays_finite_at_extreme_scales(scale, size):
    """The squares of very small and very large differences are not needed."""
    left = ([[0]], {0: 0.0})
    right = (np.zeros((size, size)), dict.fromkeys(range(size), scale))
    kernel = WassersteinWeisfeilerLehman(n_iter=0, gamma=1 / scale, with_attributes=True)
    npt.assert_allclose(kernel.fit([left]).transform([right]), [[np.exp(-1)]])


@pytest.mark.parametrize("copies", [1, 2])
def test_continuous_transport_preserves_small_costs_alongside_large_costs(copies):
    """Small distances count, even next to large ones."""
    left = (np.zeros((3, 3)), dict(enumerate([0, 1e-9, 1])))
    right = (np.zeros((3 * copies, 3 * copies)), dict(enumerate([0, 1e-9, 1] * copies)))
    kernel = WassersteinWeisfeilerLehman(n_iter=0, gamma=1e9, with_attributes=True)
    npt.assert_allclose(kernel.fit_transform([left, right]), np.ones((2, 2)))
    npt.assert_allclose(kernel.transform([right]), [[1, 1]])


@pytest.mark.parametrize("with_attributes", [False, True])
def test_requires_fit(with_attributes):
    """Before fit, there is nothing to compare with."""
    kernel = WassersteinWeisfeilerLehman(with_attributes=with_attributes)
    with pytest.raises(NotFittedError):
        kernel.transform([([[0]], {0: 0})])
    with pytest.raises(NotFittedError):
        kernel.diagonal()


@pytest.mark.parametrize("graph, with_attributes, error", [
    ((np.zeros((0, 0)), {}), False, "non-empty"),
    (([[0, 1], [1, 0]], {0: "red"}), False, "every vertex"),
    ((csr_matrix([[0, 1], [1, 0]]), {0: "red"}), False, "every vertex"),
    ((csr_matrix([[0, 1], [1, 0]]), {2: "red"}), False, "every vertex"),
    (({"a": {"b": 1}, "b": {"a": 1}}, {"a": "red"}), False, "every vertex"),
    (([[0]], {0: ["red"]}), False, "hashable"),
    (([[0]], {0: [np.nan]}), True, "finite"),
])
def test_invalid_graph_input(graph, with_attributes, error):
    """Graphs that the kernel is not defined for are refused."""
    with pytest.raises(ValueError, match=error):
        WassersteinWeisfeilerLehman(with_attributes=with_attributes).fit([graph])


@pytest.mark.parametrize("params", [{"n_iter": -1}, {"n_iter": 0.5}, {"gamma": 0},
                                    {"gamma": np.nan}, {"with_attributes": "yes"}])
def test_invalid_parameters(params):
    """Parameters outside of their range are refused."""
    with pytest.raises(ValueError):
        WassersteinWeisfeilerLehman(**params).fit([([[0]], {0: 0})])
