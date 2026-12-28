"""Wasserstein Weisfeiler-Lehman graph kernel."""

from collections import Counter
from collections.abc import Iterable
from copy import copy
from math import isfinite
from numbers import Integral, Real

import numpy as np
from scipy.optimize import linear_sum_assignment, linprog
from scipy.sparse import coo_array, issparse
from sklearn.exceptions import NotFittedError

from grakel.graph import Graph
from grakel.kernels.kernel import Kernel


class WassersteinWeisfeilerLehman(Kernel):
    """Compare distributions of Weisfeiler-Lehman node embeddings.

    Parameters
    ----------
    n_jobs : int or None, default=None
        Number of jobs for computing pairwise similarities.

    normalize : bool, default=False
        Normalize the kernel matrix. Self-similarities are already one.

    verbose : bool, default=False
        Verbosity flag.

    n_iter : int, default=3
        Number of refinement steps. Step zero is always included.

    gamma : float, default=1.0
        Positive scale in ``exp(-gamma * distance)``.

    with_attributes : bool, default=False
        Treat node values as continuous scalars or vectors. Otherwise, use
        hashable categorical node labels. Unlabeled graphs use node degrees.

    """

    _graph_format = "adjacency"

    def __init__(self, n_jobs=None, normalize=False, verbose=False, n_iter=3,
                 gamma=1.0, with_attributes=False):
        super().__init__(n_jobs=n_jobs, normalize=normalize, verbose=verbose)
        self.n_iter = n_iter
        self.gamma = gamma
        self.with_attributes = with_attributes

    def initialize(self):
        """Validate kernel parameters."""
        super().initialize()
        if isinstance(self.n_iter, bool) or not isinstance(self.n_iter, Integral) or self.n_iter < 0:
            raise ValueError("n_iter must be a non-negative integer.")
        if (isinstance(self.gamma, bool) or not isinstance(self.gamma, Real)
                or not isfinite(self.gamma) or self.gamma <= 0):
            raise ValueError("gamma must be a finite positive number.")
        if not isinstance(self.with_attributes, (bool, np.bool_)):
            raise ValueError("with_attributes must be a boolean.")

    def parse_input(self, X):
        """Convert graphs to node embeddings or categorical histograms."""
        transforming = self._method_calling == 3
        if transforming and self.X is None:
            raise NotFittedError("Call fit before transforming graphs with WWL.")
        if not self.with_attributes and isinstance(X, Iterable):
            X = (_categorical_graph(sample) for sample in X)
        graphs = super().parse_input(X)
        if self.with_attributes:
            width = self.X[0].shape[1] if transforming else None
        else:
            # Test colors must share the fitted vocabulary without changing it.
            colors = ([vocabulary.copy() for vocabulary in self._colors]
                      if transforming else [{} for _ in range(self.n_iter + 1)])

        embeddings = []
        for graph in graphs:
            vertices = list(graph.get_vertices(purpose="any"))
            if not vertices:
                raise ValueError("WWL requires non-empty graphs.")
            if not self.with_attributes and graph._format == "dictionary":
                edges = graph.get_edge_dictionary()
                indices = {vertex: i for i, vertex in enumerate(vertices)}
                neighbors = []
                for vertex in vertices:
                    row = edges[vertex]
                    weights = np.fromiter(row.values(), dtype=float, count=len(row))
                    if not np.isfinite(weights).all():
                        raise ValueError("WWL requires finite adjacency weights.")
                    neighbors.append([indices[target] for target, weight in zip(row, weights) if weight])
                degrees = [len(row) for row in neighbors]
            else:
                adjacency = np.asarray(graph.get_adjacency_matrix())
                if not np.isfinite(adjacency).all():
                    raise ValueError("WWL requires finite adjacency weights.")
                if self.with_attributes:
                    vertices.sort()  # Dictionary graphs use sorted vertex IDs for adjacency.
                    degrees = np.count_nonzero(adjacency, axis=1)
                else:
                    neighbors = [np.flatnonzero(row) for row in adjacency]
                    degrees = [len(row) for row in neighbors]
            labels = graph.get_labels(purpose="any", return_none=True)
            values = degrees if labels is None else _values_of(vertices, labels)

            if self.with_attributes:
                embedding = self._continuous_embedding(adjacency, degrees, values)
                if width is not None and embedding.shape[1] != width:
                    raise ValueError("Node attributes must have the same dimension across graphs.")
                width = embedding.shape[1]
            else:
                embedding = self._categorical_histograms(neighbors, values, colors)
            embeddings.append(embedding)

        if not self.with_attributes and not transforming:
            self._colors = colors
        return embeddings

    def _categorical_histograms(self, neighbors, labels, colors):
        histograms = []
        for step, vocabulary in enumerate(colors):
            if step:
                labels = [(color, tuple(sorted(labels[u] for u in adjacent)))
                          for color, adjacent in zip(labels, neighbors)]
            try:
                labels = [vocabulary.setdefault(label, len(vocabulary)) for label in labels]
            except TypeError as exc:
                raise ValueError("Categorical node labels must be hashable.") from exc
            histograms.append({color: count / len(labels)
                               for color, count in Counter(labels).items()})
        return histograms

    def _continuous_embedding(self, adjacency, degrees, values):
        try:
            features = np.asarray(values, dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValueError("Node attributes must be numeric and have the same dimension.") from exc
        if features.ndim == 1:
            features = features[:, None]
        if features.ndim != 2 or not features.shape[1] or not np.isfinite(features).all():
            raise ValueError("Node attributes must be finite scalars or non-empty vectors.")

        weights = adjacency / np.maximum(degrees, 1)[:, None]
        history = [features]
        for _ in range(self.n_iter):
            features = 0.5 * (features + weights @ features)
            history.append(features)
        return np.concatenate(history, axis=1)

    def pairwise_operation(self, x, y):
        """Apply the Laplacian kernel to the exact transport distance."""
        if x is y:
            return 1.0
        if self.with_attributes:
            distance = _wasserstein_distance(x, y)
        else:
            # WL color classes are nested, so one transport plan maximizes
            # the mass matched within the same class at every depth.
            difference = sum(abs(left.get(color, 0.0) - right.get(color, 0.0))
                             for left, right in zip(x, y)
                             for color in left.keys() | right.keys())
            distance = difference / (2 * len(x))
        return np.exp(-self.gamma * distance)

    def diagonal(self):
        """Return the unit diagonal for fitted and, if present, test graphs."""
        if self.X is None:
            raise NotFittedError("Call fit before requesting the WWL diagonal.")
        train = np.ones(len(self.X))
        if self._is_transformed:
            return train, np.ones(len(self._Y))
        return train


def _categorical_graph(sample):
    if not isinstance(sample, Iterable):
        return sample
    sample = list(sample)
    if not (1 <= len(sample) <= 3 and issparse(sample[0])):
        return sample

    adjacency = sample[0]
    if adjacency.ndim != 2 or adjacency.shape[0] != adjacency.shape[1]:
        raise ValueError("input matrix must be squared")
    if not adjacency.shape[0]:
        raise ValueError("WWL requires non-empty graphs.")
    adjacency = adjacency.tocsr(copy=True)
    adjacency.sum_duplicates()
    adjacency.eliminate_zeros()
    if not np.isfinite(adjacency.data).all():
        raise ValueError("WWL requires finite adjacency weights.")
    edges = {}
    for i, (start, end) in enumerate(zip(adjacency.indptr, adjacency.indptr[1:])):
        edges[i] = dict.fromkeys(adjacency.indices[start:end], 1)
    labels = sample[1] if len(sample) > 1 else None
    if labels:
        # In a dictionary graph, a label adds its vertex; in a matrix, it does not.
        # The copy is for a defaultdict, which keeps the defaults that are looked up.
        labels = dict(zip(edges, _values_of(edges, copy(labels))))
    return Graph(edges, labels, graph_format="dictionary")


def _values_of(vertices, labels):
    try:
        return [labels[vertex] for vertex in vertices]
    except KeyError as exc:
        raise ValueError("WWL requires a node value for every vertex.") from exc


def _wasserstein_distance(x, y):
    costs = np.zeros((len(x), len(y)))
    for left, right in zip(x.T, y.T):
        np.hypot(costs, left[:, None] - right, out=costs)
    scale = costs.max()
    if scale == 0:
        return 0.0
    n, m = costs.shape
    if n == m:
        # Uniform masses on equal-sized graphs admit a one-to-one optimal plan.
        rows, columns = linear_sum_assignment(costs)
        matched = costs[rows, columns]
        scale = matched.max()
        return (matched / scale).mean() * scale if scale else 0.0

    # Keep uniformly small costs above the solver's absolute tolerance.
    costs /= scale
    # Each transport variable contributes to one source and one target sum.
    rows = np.concatenate((np.repeat(np.arange(n), m), n + np.tile(np.arange(m), n)))
    columns = np.tile(np.arange(n * m), 2)
    constraints = coo_array((np.ones(2 * n * m), (rows, columns)))
    marginals = np.concatenate((np.full(n, 1 / n), np.full(m, 1 / m)))
    result = linprog(costs.ravel(), A_eq=constraints, b_eq=marginals, method="highs",
                     options={"dual_feasibility_tolerance": 1e-10})
    if not result.success:
        raise RuntimeError("WWL optimal transport failed: " + result.message)
    return result.fun * scale
