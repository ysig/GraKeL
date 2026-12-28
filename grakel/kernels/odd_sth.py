"""The ODD-STh kernel as defined in :cite:`Martino2012ATK`."""

# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import warnings

import numpy as np

from collections import defaultdict
from numbers import Real

from scipy.sparse import csr_matrix

from sklearn.utils.validation import check_is_fitted
from sklearn.exceptions import NotFittedError

from grakel.kernels import Kernel
from grakel.graph import Graph

from collections.abc import Iterable


class OddSth(Kernel):
    """ODD-STh kernel as proposed in :cite:`Martino2012ATK`.

    A breadth first search starts from every vertex, once for every depth from
    0 to `h`, and its shortest paths form a DAG. Every vertex of every DAG
    gives a tree: all that can be reached from it. The kernel counts the pairs
    of equal trees in two graphs. A pair of trees with n vertices has the
    weight `lamda` ** n.

    Parameters
    ----------
    h : int, default=None
        The maximum depth of a search.
        If None there is no restriction. This is the same as any `h` that is
        large enough: a search deeper than the farthest vertex adds nothing.

    lamda : float, default=1.0
        The decay factor, bigger than zero. Below 1 large trees count less,
        above 1 they count more. By default all trees count the same.

    Attributes
    ----------
    X : csr_matrix, shape = [n_graphs, n_trees]
        How often each tree is found in each of the fitted graphs, times the
        square root of its weight.

    _trees : _Trees
        All the different trees of the fitted graphs.

    """

    def __init__(self, n_jobs=None, normalize=False, verbose=False, h=None, lamda=1.0):
        """Initialise an `odd_sth` kernel."""
        super(OddSth, self).__init__(n_jobs=n_jobs, normalize=normalize, verbose=verbose)
        self.h = h
        self.lamda = lamda
        self._initialized.update({"h": False, "lamda": False})

    def initialize(self):
        """Initialize all transformer arguments, needing initialization."""
        if not self._initialized["n_jobs"]:
            if self.n_jobs is not None:
                warnings.warn("no implemented parallelization for OddSth")
            self._initialized["n_jobs"] = True

        if not self._initialized["h"]:
            if self.h is not None and (type(self.h) is not int or self.h <= 0):
                raise ValueError("h must be an integer bigger than zero")

            self.h_ = -1 if self.h is None else self.h
            self._initialized["h"] = True

        if not self._initialized["lamda"]:
            if not isinstance(self.lamda, Real) or not 0 < self.lamda < np.inf:
                raise ValueError("lamda must be a number bigger than zero")

            self.lamda_ = float(self.lamda)
            self._initialized["lamda"] = True

    def parse_input(self, X):
        """Parse the graphs and count their trees.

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
        phi : csr_matrix, shape = [n_graphs, n_trees]
            How often each tree is found in each graph, times the square root
            of its weight. On transform, the trees that are not in the fitted
            graphs come last.

        """
        if not isinstance(X, Iterable):
            raise TypeError("input must be an iterable\n")
        else:
            # On transform, the fitted trees have to stay as they are
            trees = self._trees.copy() if self._method_calling == 3 else _Trees()
            counts, columns, starts = list(), list(), [0]
            for idx, x in enumerate(iter(X)):
                is_iter = isinstance(x, Iterable)
                if is_iter:
                    x = list(x)
                if is_iter and (len(x) == 0 or len(x) >= 2):
                    if len(x) == 0:
                        warnings.warn("Ignoring empty element" + " on index: " + str(idx))
                        continue
                    elif len(x) >= 2:
                        x = Graph(x[0], x[1], {}, self._graph_format)
                elif type(x) is not Graph:
                    raise TypeError(
                        "each element of X must have either "
                        + "a graph with labels for node and edge "
                        + "or 3 elements consisting of a graph "
                        + "type object, labels for vertices and "
                        + "labels for edges."
                    )
                frequencies = count_trees(x, self.h_, trees)
                columns.extend(frequencies.keys())
                counts.extend(frequencies.values())
                starts.append(len(columns))

            if len(starts) == 1:
                raise ValueError("parsed input is empty")

            with np.errstate(over="ignore"):
                weights = np.power(self.lamda_, np.array(trees.size)/2)
                values = np.array(counts)*weights[columns]
            phi = csr_matrix((values, columns, starts), shape=(len(starts) - 1, len(trees.size)))
            phi.sort_indices()
            if not np.all(np.isfinite(squared_norms(phi))):
                raise ValueError("lamda=" + repr(self.lamda) + " is too large: the weight of a "
                                 "tree with " + format(max(trees.size), ".4g") + " vertices is out "
                                 "of range. Use a smaller lamda, or a smaller h.")
            if self._method_calling != 3:
                self._trees = trees
            return phi

    def _calculate_kernel_matrix(self, Y=None):
        """Calculate the kernel matrix given a target_graph and a kernel.

        Each a matrix is calculated between all elements of Y on the rows and
        all elements of X on the columns.

        Parameters
        ----------
        Y : csr_matrix, default=None
            The output of `parse_input`. If None, the kernel is calculated
            between X and itself.

        Returns
        -------
        K : numpy array, shape = [n_targets, n_inputs]
            The kernel matrix: a calculation between all pairs of graphs
            between targets and inputs. If Y is None targets and inputs
            are the taken from self.X. Otherwise Y corresponds to targets
            and self.X to inputs.

        """
        if Y is None:
            return self.X.dot(self.X.T).toarray()
        # The trees that are not in the fitted graphs have no match
        return Y[:, :self.X.shape[1]].dot(self.X.T).toarray()

    def diagonal(self):
        """Calculate the kernel matrix diagonals of fitted and transformed data.

        Parameters
        ----------
        None.

        Returns
        -------
        X_diag : np.array
            Self-similarities of the fitted graphs.

        Y_diag : np.array
            Self-similarities of the most recently transformed graphs, if any.
        """
        check_is_fitted(self, ["X", "_trees"])
        try:
            check_is_fitted(self, ["_X_diag"])
        except NotFittedError:
            self._X_diag = squared_norms(self.X)

        try:
            check_is_fitted(self, ["_Y"])
            return self._X_diag, squared_norms(self._Y)
        except NotFittedError:
            return self._X_diag


class _Trees(object):
    """The different trees that are found, numbered from 0.

    These are the vertices of the *Big2DAG* of :cite:`Martino2012ATK`. A tree
    is identified by the label of its root and by the numbers of the trees
    below, sorted. So two trees have the same number if and only if they are
    equal, however the vertices of the graphs are named or listed.

    Attributes
    ----------
    number : dict
        The number of each tree, given its label and the trees below its root.

    size : list
        The number of vertices of each tree. This can grow exponentially with
        its height, so it is a float.

    height : list
        The number of edges between the root and the deepest vertex.

    shorter : list
        What is left of each tree without its deepest vertices: the number of
        a tree with one level less, or None for a single vertex.

    """

    def __init__(self):
        self.number, self.size, self.height, self.shorter = dict(), list(), list(), list()

    def copy(self):
        """Return a copy, to which trees can be added."""
        new = _Trees()
        new.number = self.number.copy()
        new.size, new.height, new.shorter = self.size[:], self.height[:], self.shorter[:]
        return new

    def add(self, label, below):
        """Return the number of a tree, which is a new one if needed.

        Parameters
        ----------
        label : hashable
            The label of its root.

        below : tuple
            The sorted numbers of the trees below its root.

        Returns
        -------
        tree : int
            The number of the tree.

        """
        tree = self.number.get((label, below))
        # Remove one level after the other, until what is left is known
        new = list()
        while tree is None:
            new.append(below)
            if not below:
                break
            height = max(self.height[t] for t in below)
            below = (self.shorter[t] if self.height[t] == height else t for t in below)
            below = tuple(sorted(t for t in below if t is not None))
            tree = self.number.get((label, below))

        for below in reversed(new):
            self.shorter.append(tree)
            self.size.append(1. + sum(self.size[t] for t in below))
            self.height.append(1 + max(self.height[t] for t in below) if below else 0)
            tree = self.number[label, below] = len(self.number)
        return tree


def count_trees(g, h, trees):
    """Count the trees that the searches from all vertices of a graph give.

    Parameters
    ----------
    g : Graph
        A graph with labels for its vertices.

    h : int
        The maximum depth of a search. If -1 there is no restriction.

    trees : _Trees
        The trees that are known so far. New ones are added.

    Returns
    -------
    frequencies : dict
        How often each tree is found, given its number.

    """
    labels = g.get_labels(purpose="any")
    neighbors = {v: g.neighbors(v, purpose="any") for v in g.get_vertices(purpose="any")}

    frequencies, whole = defaultdict(int), defaultdict(int)
    for root in neighbors:
        # The deepest search: each vertex leads to its neighbors one level below
        level, queue, children = {root: 0}, [root], dict()
        for v in queue:
            children[v], next_level = list(), level[v] + 1
            if level[v] != h:
                for u in neighbors[v]:
                    if u not in level:
                        level[u] = next_level
                        queue.append(u)
                    if level[u] == next_level:
                        children[v].append(u)

        depth, tree = level[queue[-1]], dict()
        for v in reversed(queue):
            t = tree[v] = trees.add(labels[v], tuple(sorted([tree[u] for u in children[v]])))
            whole[t] += 1
            # Each search that goes deeper than this tree finds it again
            frequencies[t] += depth - level[v] - trees.height[t]

    # The searches that end within a tree find it without its deepest vertices
    for t, times in whole.items():
        while t is not None:
            frequencies[t] += times
            t = trees.shorter[t]
    return frequencies


def squared_norms(phi):
    """Return the squared norm of each row of a sparse matrix."""
    return np.asarray(phi.multiply(phi).sum(axis=1)).ravel()
