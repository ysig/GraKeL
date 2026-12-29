"""The ODD-STh kernel as defined in :cite:`Martino2012ATK`."""

# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import copy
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

    _big_dag : tuple
        The big dag of the fitted graphs: all their different trees, as
        described in `big_dag_append`.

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
            i = 0
            rows, cols, data = list(), list(), list()
            if self._method_calling == 3:
                # The big dag of the fitted graphs has to stay as it is
                big_dag = tuple([copy.copy(e) for e in self._big_dag])
            else:
                big_dag = (dict(), list(), list(), list())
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
                frequencies = make_big_dag(x, self.h_, big_dag)
                rows.extend(len(frequencies)*[i])
                cols.extend(frequencies.keys())
                data.extend(frequencies.values())
                i += 1

            if i == 0:
                raise ValueError("parsed input is empty")

            # Each of the two graphs brings the square root of the weight
            sizes = big_dag[1]
            with np.errstate(over="ignore"):
                weights = np.power(self.lamda_, np.array(sizes)/2)
                data = np.array(data)*weights[cols]
            phi = csr_matrix((data, (rows, cols)), shape=(i, len(sizes)))
            if not np.all(np.isfinite(squared_norms(phi))):
                raise ValueError("lamda=" + repr(self.lamda) + " is too large: the weight of a "
                                 "tree with " + format(max(sizes), ".4g") + " vertices is out "
                                 "of range. Use a smaller lamda, or a smaller h.")
            if self._method_calling != 3:
                self._big_dag = big_dag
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
        check_is_fitted(self, ["X"])
        try:
            check_is_fitted(self, ["_X_diag"])
        except NotFittedError:
            self._X_diag = squared_norms(self.X)

        try:
            check_is_fitted(self, ["_Y"])
            return self._X_diag, squared_norms(self._Y)
        except NotFittedError:
            return self._X_diag


def make_big_dag(g, h, big_dag):
    """Append all dags of a graph to the big dag, and count its trees.

    Parameters
    ----------
    g : graph
        A graph type object, with labels for its vertices.

    h : int
        Maximum (single) dag height.
        If -1 there is no restriction.

    big_dag : tuple
        The big dag, as described in `big_dag_append`. New trees are added.

    Returns
    -------
    frequencies : dict
        How often each tree is found in the graph, given its ID.

    """
    _, _, depths, shorter = big_dag
    labels = g.get_labels(purpose="any")
    neighbors = {v: g.neighbors(v, purpose="any") for v in g.get_vertices(purpose="any")}

    frequencies = defaultdict(int)
    dag_frequencies = defaultdict(int)
    for v in neighbors:
        # The dag of the deepest search has all that the other ones have
        vertices, edges = dag(v, neighbors, h)
        dag_depth = max(vertices.values())
        trees = hash_trees(vertices, edges, labels, big_dag)
        for (u, ID) in trees.items():
            dag_frequencies[ID] += 1
            # Each search that goes deeper than this tree finds it again
            frequencies[ID] += dag_depth - vertices[u] - depths[ID]

    # A search that ends inside of a tree finds it without its deepest vertices
    for (ID, frequency) in dag_frequencies.items():
        while ID is not None:
            frequencies[ID] += frequency
            ID = shorter[ID]
    return frequencies


def dag(v, neighbors, h):
    """BFS exploration that returns a dag.

    Parameters
    ----------
    v : hashable
        The dag vertex root.

    neighbors : dict
        The neighbors of each vertex of the graph where v is coming from.

    h : int
        Maximum depth of the exploration.
        If -1 there is no restriction.

    Returns
    -------
    vertices : dict
        The depth of each dag vertex, in the order of the exploration.

    edges : dict
        The dictionary of edges. For each node a list of vertices.

    """
    q = [v]
    vertices = {v: 0}
    edges = dict()
    for u in q:
        edges[u] = list()
        level = vertices[u] + 1
        if vertices[u] == h:
            continue

        for n in neighbors[u]:
            if n not in vertices:
                vertices[n] = level
                q.append(n)
            if vertices[n] == level:
                edges[u].append(n)
    return vertices, edges


def hash_trees(vertices, edges, labels, big_dag):
    """Find the tree of each dag vertex inside the big dag.

    Parameters
    ----------
    vertices : dict
        The dag vertices, where each one comes before all that are below it.

    edges : dict
        The dictionary of edges. For each node a list of vertices.

    labels : dict
        A dictionary of labels.

    big_dag : tuple
        The big dag, as described in `big_dag_append`. New trees are added.

    Returns
    -------
    trees : dict
        The ID of the tree of each dag vertex: all that is below it.

    """
    D_hash_map = big_dag[0]
    trees = dict()
    for v in reversed(vertices):
        children = tuple(sorted([trees[n] for n in edges[v]]))
        ID = D_hash_map.get((labels[v], children), None)
        if ID is None:
            ID = big_dag_append(labels[v], children, big_dag)
        trees[v] = ID
    return trees


def big_dag_append(label, children, big_dag):
    """Append a new tree to the *minimal DAG* or *BigDAG*.

    See :cite:`Martino2006` and notated in :cite:`Martino2012ATK`. Two trees
    are equal if their roots have the same label and the same trees below. So
    neither the names nor the order of the vertices of a graph matter.

    Parameters
    ----------
    label : hashable
        The label of the root.

    children : tuple
        The sorted IDs of the trees below the root.

    big_dag : tuple
        A tuple representing Big_Dag, where the ID of a tree is its index:
            + A dictionary from the label and the children of a tree to its ID
            + A list with the size of each tree. This is a float, because it
              can grow exponentially with the depth.
            + A list with the depth of each tree
            + A list with the ID of what is left of each tree, without its
              deepest vertices. For a single vertex, this is None.

    Returns
    -------
    ID : int
        The ID of the tree.

    """
    D_hash_map, sizes, depths, shorter = big_dag

    # Remove the deepest vertices, until the tree is known or has only its root
    new, ID = [children], None
    while ID is None and len(children) > 0:
        depth = max([depths[c] for c in children])
        children = [shorter[c] if depths[c] == depth else c for c in children]
        children = tuple(sorted([c for c in children if c is not None]))
        ID = D_hash_map.get((label, children), None)
        if ID is None:
            new.append(children)

    # Append all of these trees, starting with the smallest
    for children in reversed(new):
        sizes.append(1. + sum([sizes[c] for c in children]))
        depths.append(1 + max([depths[c] for c in children], default=-1))
        shorter.append(ID)
        ID = len(D_hash_map)
        D_hash_map[(label, children)] = ID
    return ID


def squared_norms(phi):
    """Calculate the squared norm of each row of a sparse matrix.

    Parameters
    ----------
    phi : csr_matrix
        A matrix with a row for each graph.

    Returns
    -------
    norms : np.array
        The squared norm of each row.

    """
    return np.asarray(phi.multiply(phi).sum(axis=1)).ravel()
