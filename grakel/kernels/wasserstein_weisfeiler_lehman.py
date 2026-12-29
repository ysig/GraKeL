"""The Wasserstein Weisfeiler-Lehman kernel as defined in :cite:`togninalli2019wasserstein`."""
# Author: SneachChea <https://github.com/SneachChea>
# License: BSD 3 clause
import numpy as np

from collections import Counter
from numbers import Integral
from numbers import Real

from scipy.optimize import linear_sum_assignment
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

from grakel.kernels import Kernel


class WassersteinWeisfeilerLehman(Kernel):
    r"""Compute the Wasserstein Weisfeiler-Lehman Kernel.

    See :cite:`togninalli2019wasserstein`. The Weisfeiler-Lehman scheme gives
    every vertex an embedding. The kernel of two graphs is
    :math:`\exp(-\gamma W)`, where :math:`W` is the Wasserstein distance
    between the embeddings of their vertices.

    Parameters
    ----------
    n_iter : int, default=3
        The number of iterations of the Weisfeiler-Lehman scheme.
        The labels before the first iteration are always used as well.

    gamma : float, default=1.0
        The factor of the distance between two graphs, bigger than zero.

    with_attributes : bool, default=False
        If True, the node labels are attributes: numbers, or vectors that all
        have the same dimension. If False, they are categorical labels.
        In both cases, a graph without node labels gets the degrees instead.

    Attributes
    ----------
    X : list
        The embeddings of the fitted graphs, as produced from `parse_input`.

    _inv_labels : list
        An inverse dictionary for each iteration, used for relabeling the
        vertices. It stays empty for attributes.

    _dim : int
        The dimension of the embeddings of the fitted graphs. Only set for
        attributes.

    """

    _graph_format = "dictionary"

    def __init__(self, n_jobs=None, normalize=False, verbose=False,
                 n_iter=3, gamma=1.0, with_attributes=False):
        """Initialise a `wasserstein_weisfeiler_lehman` kernel."""
        super(WassersteinWeisfeilerLehman, self).__init__(
            n_jobs=n_jobs, normalize=normalize, verbose=verbose)

        self.n_iter = n_iter
        self.gamma = gamma
        self.with_attributes = with_attributes
        self._initialized.update({"n_iter": False, "gamma": False,
                                  "with_attributes": False})

    def initialize(self):
        """Initialize all transformer arguments, needing initialization."""
        super(WassersteinWeisfeilerLehman, self).initialize()

        if not self._initialized["n_iter"]:
            if not isinstance(self.n_iter, Integral) or self.n_iter < 0:
                raise ValueError('n_iter must be a non-negative integer')
            self._n_iter = self.n_iter + 1
            self._initialized["n_iter"] = True

        if not self._initialized["gamma"]:
            if not isinstance(self.gamma, Real) or not 0 < self.gamma < np.inf:
                raise ValueError('gamma must be a finite positive number')
            self._initialized["gamma"] = True

        if not self._initialized["with_attributes"]:
            if not isinstance(self.with_attributes, (bool, np.bool_)):
                raise ValueError('with_attributes must be a boolean')
            if self.with_attributes:
                self._graph_format = "adjacency"
            else:
                self._graph_format = "dictionary"
            self._initialized["with_attributes"] = True

    def parse_input(self, X):
        """Parse and create features for the wasserstein weisfeiler lehman kernel.

        Parameters
        ----------
        X : iterable
            For the input to pass the test, we must have:
            Each element must be an iterable with at most three features and at
            least one. The first that is obligatory is a valid graph structure
            (adjacency matrix or edge_dictionary) while the second is
            node_labels and the third edge_labels (that correspond to the given
            graph format). A valid input also consists of graph type objects.

        Returns
        -------
        out : list
            The embedding of each graph, as produced from `embed_labels` or
            `embed_attributes`.

        """
        if self._method_calling == 3:
            # New labels must not change the ones of the fitted graphs
            inv_labels = [d.copy() for d in self._inv_labels]
        else:
            inv_labels = [dict() for i in range(self._n_iter)]

        out = list()
        for x in super(WassersteinWeisfeilerLehman, self).parse_input(X):
            if x.nv() == 0:
                raise ValueError('The Wasserstein distance is only defined for non-empty graphs.')
            if self.with_attributes:
                out.append(embed_attributes(x, self._n_iter))
            else:
                out.append(embed_labels(x, inv_labels))

        if self._method_calling != 3:
            self._inv_labels = inv_labels
            if self.with_attributes:
                self._dim = out[0].shape[1]
        if self.with_attributes and any(P.shape[1] != self._dim for P in out):
            raise ValueError('Attributes should have the same dimension, for all graphs.')
        return out

    def pairwise_operation(self, x, y):
        """Calculate the kernel value between two elements.

        Parameters
        ----------
        x, y : list or np.array
            The embeddings of two graphs, as produced from `parse_input`.

        Returns
        -------
        kernel : number
            The kernel value.

        """
        if x is y:
            # The distance of a graph to itself is zero
            return 1.0
        elif self.with_attributes:
            distance = wasserstein_distance(x, y)
        else:
            distance = histogram_distance(x, y)
        return np.exp(-self.gamma*distance)


def embed_labels(x, inv_labels):
    """Embed the vertices of a graph with categorical labels.

    The embedding of a vertex are its labels after each iteration of the
    Weisfeiler-Lehman scheme: :cite:`togninalli2019wasserstein`, equation 4.
    For the distance of two graphs, it is enough to count these labels.

    Parameters
    ----------
    x : Graph
        A graph type object. Without node labels, it gets the degrees.

    inv_labels : list
        An inverse dictionary for each iteration, from what a label stands for
        to the label. New labels are added to it.

    Returns
    -------
    histograms : list
        For each iteration, a dictionary from the labels to the fraction of the
        vertices that have them.

    """
    neighbors = {v: x.neighbors(v) for v in x.get_vertices(purpose="any")}
    L = labels_or_degrees(x, {v: len(neighbors[v]) for v in neighbors})

    histograms = list()
    for (i, inv_label) in enumerate(inv_labels):
        if i > 0:
            L = {v: (L[v], tuple(sorted([L[n] for n in neighbors[v]]))) for v in neighbors}
        for v in neighbors:
            try:
                L[v] = inv_label.setdefault(L[v], len(inv_label))
            except TypeError:
                raise ValueError('For a non attributed kernel, labels should be hashable.')
        counts = Counter(L.values())
        histograms.append({label: counts[label]/len(neighbors) for label in counts})
    return histograms


def embed_attributes(x, n_iter):
    """Embed the vertices of a graph with attributes.

    The embedding of a vertex are its attributes after each iteration, one after
    the other: :cite:`togninalli2019wasserstein`, equations 5 and 7.

    Parameters
    ----------
    x : Graph
        A graph type object. Without node labels, it gets the degrees.

    n_iter : int
        The number of iterations, where the first one are the given attributes.

    Returns
    -------
    P : np.array, shape = [n_vertices, n_iter*n_dimensions]
        The embeddings. Each row corresponds to a vertex.

    """
    # The adjacency matrix has the vertices in this order
    vertices = sorted(x.get_vertices(purpose="any"))
    A = x.get_adjacency_matrix()
    degrees = np.count_nonzero(A, axis=1)

    L = labels_or_degrees(x, dict(zip(vertices, degrees)))
    try:
        P = np.array([L[v] for v in vertices], dtype=float).reshape(len(vertices), -1)
    except (TypeError, ValueError):
        raise ValueError('Attributes should be numbers and have the same dimension.')

    # The sum over the neighbors is divided by their number. Without any, it is zero
    T = A/np.maximum(degrees, 1).reshape(-1, 1)
    embeddings = [P]
    for i in range(1, n_iter):
        P = (P + T.dot(P))/2
        embeddings.append(P)
    P = np.concatenate(embeddings, axis=1)

    if P.size == 0 or not np.all(np.isfinite(P)):
        raise ValueError('Attributes should not be empty, and all numbers should be finite.')
    return P


def labels_or_degrees(x, degrees):
    """Get the label of each vertex, or its degree if the graph has no node labels.

    Parameters
    ----------
    x : Graph
        A graph type object.

    degrees : dict
        The degree of each vertex.

    Returns
    -------
    labels : dict
        The label of each vertex.

    """
    labels = x.get_labels(purpose="any", return_none=True)
    if labels is None:
        return degrees
    try:
        return {v: labels[v] for v in degrees}
    except KeyError:
        raise ValueError('Provide a node label for every vertex.')


def histogram_distance(x, y):
    """Calculate the Wasserstein distance of two graphs with categorical labels.

    Moving a vertex to another one costs the fraction of the iterations in which
    their labels differ: :cite:`togninalli2019wasserstein`, equation 8. Vertices
    that got different labels keep different labels. So one transport is optimal
    for all iterations, and in each of them it moves only what differs between
    the histograms.

    Parameters
    ----------
    x, y : list
        The histograms of the graphs, as produced from `embed_labels`.

    Returns
    -------
    distance : float
        The Wasserstein distance.

    """
    distance = .0
    for (p, q) in zip(x, y):
        for label in p.keys() | q.keys():
            distance += abs(p.get(label, .0) - q.get(label, .0))
    # What is missing in one place is too much in another one
    return distance/(2*len(x))


def wasserstein_distance(x, y):
    """Calculate the Wasserstein distance of two graphs with attributes.

    Moving a vertex to another one costs the euclidean distance of their
    embeddings: :cite:`togninalli2019wasserstein`, equations 2 and 9.

    Parameters
    ----------
    x, y : np.array
        The embeddings of the graphs, as produced from `embed_attributes`.

    Returns
    -------
    distance : float
        The Wasserstein distance.

    """
    n, m = x.shape[0], y.shape[0]
    # Without squares, which are zero or infinite for very small or large numbers
    M = np.zeros(shape=(n, m))
    for i in range(x.shape[1]):
        M = np.hypot(M, np.subtract.outer(x[:, i], y[:, i]))

    if n == m:
        # All vertices weigh the same, so each one moves to exactly one other
        return np.mean(M[linear_sum_assignment(M)])

    # The tolerance of the solver is absolute, so the largest cost becomes one
    scale = np.max(M)
    if scale == 0:
        return .0

    # P[i, j] is element k = i*m + j of the solution: part of row i and column j
    k = np.arange(n*m)
    rows, cols = np.concatenate([k//m, n + k % m]), np.concatenate([k, k])
    A = csr_matrix((np.ones(2*n*m), (rows, cols)))
    b = np.concatenate([np.full(n, 1/n), np.full(m, 1/m)])
    result = linprog(M.ravel()/scale, A_eq=A, b_eq=b, method="highs",
                     options={"dual_feasibility_tolerance": 1e-10})
    if not result.success:
        raise RuntimeError('The optimal transport was not found: ' + result.message)
    return scale*result.fun
