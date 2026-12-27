"""Wasserstein Weisfeiler-Lehman graph kernel."""

from collections import Counter
from math import isfinite
from numbers import Integral, Real

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_array
from scipy.spatial.distance import cdist
from sklearn.exceptions import NotFittedError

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
        graphs = super().parse_input(X)
        if self.with_attributes:
            width = self.X[0].shape[1] if transforming else None
        else:
            # Test colors must share the fitted vocabulary without changing it.
            colors = ([vocabulary.copy() for vocabulary in self._colors]
                      if transforming else [{} for _ in range(self.n_iter + 1)])

        embeddings = []
        for graph in graphs:
            adjacency = np.asarray(graph.get_adjacency_matrix())
            if not len(adjacency):
                raise ValueError("WWL requires non-empty graphs.")
            if not np.isfinite(adjacency).all():
                raise ValueError("WWL requires finite adjacency weights.")
            degrees = np.count_nonzero(adjacency, axis=1)
            labels = graph.get_labels(purpose="any", return_none=True)
            vertices = sorted(graph.get_vertices(purpose="any"))
            if labels is not None and not all(vertex in labels for vertex in vertices):
                raise ValueError("WWL requires a node value for every vertex.")
            values = degrees if labels is None else [labels[vertex] for vertex in vertices]

            if self.with_attributes:
                embedding = self._continuous_embedding(adjacency, degrees, values)
                if width is not None and embedding.shape[1] != width:
                    raise ValueError("Node attributes must have the same dimension across graphs.")
                width = embedding.shape[1]
            else:
                embedding = self._categorical_histograms(adjacency, values, colors)
            embeddings.append(embedding)

        if not self.with_attributes and not transforming:
            self._colors = colors
        return embeddings

    def _categorical_histograms(self, adjacency, labels, colors):
        neighbors = [np.flatnonzero(row) for row in adjacency]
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


def _wasserstein_distance(x, y):
    costs = cdist(x, y)
    scale = costs.max()
    if scale == 0:
        return 0.0
    # Keep uniformly small costs above the solver's absolute tolerance.
    costs /= scale
    n, m = costs.shape
    # Each transport variable contributes to one source and one target sum.
    rows = np.concatenate((np.repeat(np.arange(n), m), n + np.tile(np.arange(m), n)))
    columns = np.tile(np.arange(n * m), 2)
    constraints = coo_array((np.ones(2 * n * m), (rows, columns)))
    marginals = np.concatenate((np.full(n, 1 / n), np.full(m, 1 / m)))
    result = linprog(costs.ravel(), A_eq=constraints, b_eq=marginals, method="highs")
    if not result.success:
        raise RuntimeError("WWL optimal transport failed: " + result.message)
    return result.fun * scale
