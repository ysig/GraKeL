"""Neighborhood subgraph pairwise distance kernel :cite:`costa2010fast`."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import warnings
from collections import defaultdict

import numpy as np

from scipy.sparse import csr_matrix

from sklearn.exceptions import NotFittedError
from sklearn.utils.validation import check_is_fitted

from grakel.kernels import Kernel
from grakel.graph import Graph

from grakel.kernels._c_functions import APHash

from itertools import filterfalse
from collections.abc import Iterable


class NeighborhoodSubgraphPairwiseDistance(Kernel):
    """The Neighborhood subgraph pairwise distance kernel.

    See :cite:`costa2010fast`.

    Parameters
    ----------
    r : int, default=3
        The maximum radius of the neighborhoods.

    d : int, default=4
        The maximum distance between the roots of two neighborhoods.

    Attributes
    ----------
    _ngx : int
        The number of graphs upon fit.

    _ngy : int
        The number of graphs upon transform.

    _labels_enum : dict
        An enumeration of all the labels of vertices and edges upon fit.

    _fit_keys : dict
        A dictionary with keys from `0` to `_d+1`, constructed upon fit
        holding an enumeration of all the found (in the fit dataset)
        tuples of two hashes and a radius in this certain level.

    _X_level_norm_factor : dict
        A dictionary with keys from `0` to `_d+1`, that holds the self
        calculated kernel `[krg(X_i, X_i) for i=1:ngraphs_X]` for all levels.

    """

    _graph_format = "dictionary"

    def __init__(self, n_jobs=None, normalize=False, verbose=False, r=3, d=4):
        """Initialize an NSPD kernel."""
        # setup valid parameters and initialise from parent
        super(NeighborhoodSubgraphPairwiseDistance, self).__init__(
            n_jobs=n_jobs,
            normalize=normalize,
            verbose=verbose)

        self.r = r
        self.d = d
        self._initialized.update({"r": False, "d": False})

    def initialize(self):
        """Initialize all transformer arguments, needing initialization."""
        if not self._initialized["n_jobs"]:
            if self.n_jobs is not None:
                warnings.warn('no implemented parallelization for NeighborhoodSubgraphPairwiseDistance')
            self._initialized["n_jobs"] = True

        if not self._initialized["r"]:
            if type(self.r) is not int or self.r < 0:
                raise ValueError('r must be a positive integer')
            self._initialized["r"] = True

        if not self._initialized["d"]:
            if type(self.d) is not int or self.d < 0:
                raise ValueError('d must be a positive integer')
            self._initialized["d"] = True

    def parse_input(self, X):
        """Parse and create features for the NSPD kernel.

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
        M : dict
            A dictionary with keys all the distances from 0 to self.d
            and values the the np.arrays with rows corresponding to the
            non-null input graphs and columns to the enumerations of tuples
            consisting of pairs of hash values and radius, from all the given
            graphs of the input (plus the fitted one's on transform).

        """
        if not isinstance(X, Iterable):
            raise TypeError('input must be an iterable\n')
        else:
            # Hold the number of graphs
            ng = 0

            # Holds all the data for combinations of r, d
            data = defaultdict(dict)

            # Index all keys for combinations of r, d
            all_keys = defaultdict(dict)

            # Enumerate the labels, starting with those from fit
            if self._method_calling == 1:
                labels_enum = dict()
            elif self._method_calling == 3:
                labels_enum = dict(self._labels_enum)

            for (idx, x) in enumerate(iter(X)):
                is_iter = False
                if isinstance(x, Iterable):
                    is_iter, x = True, list(x)
                if is_iter and len(x) in [0, 3]:
                    if len(x) == 0:
                        warnings.warn('Ignoring empty element' +
                                      ' on index: '+str(idx))
                        continue
                    else:
                        g = Graph(x[0], x[1], x[2])
                        g.change_format("adjacency")
                elif type(x) is Graph:
                    g = Graph(x.get_adjacency_matrix(),
                              x.get_labels(purpose="adjacency", label_type="vertex"),
                              x.get_labels(purpose="adjacency", label_type="edge"))
                else:
                    raise TypeError('each element of X must have either ' +
                                    'a graph with labels for node and edge ' +
                                    'or 3 elements consisting of a graph ' +
                                    'type object, labels for vertices and ' +
                                    'labels for edges.')

                # Bring to the desired format
                g.change_format(self._graph_format)

                # Take the vertices
                vertices = set(g.get_vertices(purpose=self._graph_format))

                # Extract the dicitionary
                ed = g.get_edge_dictionary()

                # Extract labels for nodes
                Lv = g.get_labels(purpose=self._graph_format)
                # and for edges
                Le = g.get_labels(purpose=self._graph_format, label_type="edge")

                # Replace the labels by their numbers
                Lv = {i: str(labels_enum.setdefault(k, len(labels_enum))) for (i, k) in Lv.items()}
                Le = {e: str(labels_enum.setdefault(k, len(labels_enum))) for (e, k) in Le.items()}

                # Produce all the neighborhoods and the distance pairs
                # up to the desired radius and maximum distance
                N, D, _ = g.produce_neighborhoods(self.r, purpose="dictionary",
                                                  with_distances=True, d=self.d)

                # Hash all the neighborhoods
                H = self._hash_neighborhoods(vertices, ed, Lv, Le, N)

                if self._method_calling == 1:
                    for d in filterfalse(lambda x: x not in D,
                                         range(self.d+1)):
                        for (A, B) in D[d]:
                            for r in range(self.r+1):
                                key = (H[r, A], H[r, B])
                                keys = all_keys[r, d]
                                idx = keys.get(key, None)
                                if idx is None:
                                    idx = len(keys)
                                    keys[key] = idx
                                data[r, d][ng, idx] = data[r, d].get((ng, idx), 0) + 1

                elif self._method_calling == 3:
                    for d in filterfalse(lambda x: x not in D,
                                         range(self.d+1)):
                        for (A, B) in D[d]:
                            # Based on the edges of the bidirected graph
                            for r in range(self.r+1):
                                keys = all_keys[r, d]
                                fit_keys = self._fit_keys[r, d]
                                key = (H[r, A], H[r, B])
                                idx = fit_keys.get(key, None)
                                if idx is None:
                                    idx = keys.get(key, None)
                                    if idx is None:
                                        idx = len(keys) + len(fit_keys)
                                        keys[key] = idx
                                data[r, d][ng, idx] = data[r, d].get((ng, idx), 0) + 1
                ng += 1
            if ng == 0:
                raise ValueError('parsed input is empty')

            if self._method_calling == 1:
                # Drop the fit-level norms of a previous fit: transform()
                # reuses _X_level_norm_factor, which would otherwise
                # describe the old dataset and either crash on a shape
                # mismatch or silently produce wrong values when the
                # sizes match.
                self.__dict__.pop("_X_level_norm_factor", None)
                # A feature matrix for all levels
                M = dict()

                for (key, d) in filterfalse(lambda a: len(a[1]) == 0,
                                            data.items()):
                    indexes, data = zip(*d.items())
                    rows, cols = zip(*indexes)
                    M[key] = csr_matrix((data, (rows, cols)), shape=(ng, len(all_keys[key])),
                                        dtype=np.int64)
                self._fit_keys = all_keys
                self._labels_enum = labels_enum
                self._ngx = ng

            elif self._method_calling == 3:
                # A feature matrix for all levels
                M = dict()

                for (key, d) in filterfalse(lambda a: len(a[1]) == 0,
                                            data.items()):
                    indexes, data = zip(*d.items())
                    rows, cols = zip(*indexes)
                    M[key] = csr_matrix((data, (rows, cols)),
                                        shape=(ng, len(all_keys[key]) + len(self._fit_keys[key])),
                                        dtype=np.int64)

                self._ngy = ng

            return M

    def transform(self, X, y=None):
        """Calculate the kernel matrix, between given and fitted dataset.

        Parameters
        ----------
        X : iterable
            Each element must be an iterable with at most three features and at
            least one. The first that is obligatory is a valid graph structure
            (adjacency matrix or edge_dictionary) while the second is
            node_labels and the third edge_labels (that fitting the given graph
            format).

        y : Object, default=None
            Ignored argument, added for the pipeline.

        Returns
        -------
        K : numpy array, shape = [n_targets, n_input_graphs]
            corresponding to the kernel matrix, a calculation between
            all pairs of graphs between target an features

        """
        self._method_calling = 3
        # Check is fit had been called
        check_is_fitted(self, ['X'])

        # Input validation and parsing
        if X is None:
            raise ValueError('transform input cannot be None')
        else:
            Y = self.parse_input(X)

        try:
            check_is_fitted(self, ['_X_level_norm_factor'])
        except NotFittedError:
            self._X_level_norm_factor = \
                {key: np.array(M.power(2).sum(-1))
                 for (key, M) in self.X.items()}

        N = self._X_level_norm_factor
        S = np.zeros(shape=(self._ngy, self._ngx))
        for (key, Mp) in filterfalse(lambda x: x[0] not in self.X,
                                     Y.items()):
            M = self.X[key]
            K = M.dot(Mp.T[:M.shape[1]]).toarray().T
            # Graphs with no features at this (radius, distance) level give a
            # zero norm; the division is deliberately allowed to produce NaN
            # and cleaned up on the spot.
            with np.errstate(invalid='ignore', divide='ignore'):
                S += np.nan_to_num(
                    K / np.sqrt(np.outer(np.array(Mp.power(2).sum(-1)),
                                         N[key])))

        self._Y = Y
        self._is_transformed = True
        if self.normalize:
            X_diag, Y_diag = self.diagonal()
            # S is (n_transformed, n_fitted), so Y comes first
            S /= np.sqrt(np.outer(Y_diag, X_diag))
        return S

    def fit_transform(self, X, y=None):
        """Fit and transform, on the same dataset.

        Parameters
        ----------
        X : iterable
            Each element must be an iterable with at most three features and at
            least one. The first that is obligatory is a valid graph structure
            (adjacency matrix or edge_dictionary) while the second is
            node_labels and the third edge_labels (that fitting the given graph
            format). If None the kernel matrix is calculated upon fit data.
            The test samples.

        Returns
        -------
        K : numpy array, shape = [n_input_graphs, n_input_graphs]
            corresponding to the kernel matrix, a calculation between
            all pairs of graphs between target an features

        """
        self._method_calling = 2
        self.fit(X)

        S, N = np.zeros(shape=(self._ngx, self._ngx)), dict()
        for (key, M) in self.X.items():
            K = M.dot(M.T).toarray()
            K_diag = K.diagonal()
            N[key] = K_diag
            # As above: a zero diagonal here means the graph has no features
            # at this level, and the NaN it produces is handled immediately.
            with np.errstate(invalid='ignore', divide='ignore'):
                S += np.nan_to_num(K / np.sqrt(np.outer(K_diag, K_diag)))

        self._X_level_norm_factor = N

        if self.normalize:
            X_diag = self.diagonal()
            return S / np.sqrt(np.outer(X_diag, X_diag))
        else:
            return S

    def diagonal(self):
        """Calculate the kernel matrix diagonal of the fitted data.

        Parameters
        ----------
        None.

        Returns
        -------
        X_diag : np.array
            The number of levels at which each fitted graph has features.

        Y_diag : np.array
            The number of levels at which each transformed graph has features.

        """
        check_is_fitted(self, ['X'])
        try:
            check_is_fitted(self, ['_X_diag'])
        except NotFittedError:
            self._X_diag = count_levels(self.X, self._ngx)

        try:
            check_is_fitted(self, ['_Y'])
            return self._X_diag, count_levels(self._Y, self._ngy)
        except NotFittedError:
            return self._X_diag

    def _hash_neighborhoods(self, vertices, ed, Lv, Le, N):
        """Hash all neighborhoods and all root nodes.

        Parameters
        ----------
        vertices : set
            The graph vertices.

        ed : dict
            The edge dictionary of the graph.

        Lv : dict
            Labels for vertices of the graph, as strings.

        Le : dict
            Labels for edges of the graph, as strings.

        N : dict
            Neighborhoods that map levels (int) to dictionaries of root node
            symbols (keys) to list of vertex symbols, which correspond to the
            neighbors, that belong to this neighborhood.

        Returns
        -------
        H : dict
            The hashed neighborhoods as a 2-level dict from radious,
            vertex to the hashed values.

        """
        H = dict()
        for v in vertices:
            for radius in range(self.r+1):
                if radius > 0 and len(N[radius][v]) == len(N[radius-1][v]):
                    # The neighborhood has no new vertices, so it is still the same
                    H[radius, v] = H[radius-1, v]
                else:
                    H[radius, v] = hash_graph(v, N[radius][v], ed, Lv, Le)
        return H


def count_levels(M, n):
    """Count the levels at which each graph has features.

    A level is a pair of a radius and a distance. The kernel of each level is
    normalized, so this is the kernel value of a graph with itself. A graph has no
    features at a level if no two of its vertices have this distance. As in the
    code of the authors, such a level does not count.

    Parameters
    ----------
    M : dict
        The feature matrix of each level.

    n : int
        The number of graphs.

    Returns
    -------
    levels : np.array
        The number of levels for each graph.

    """
    levels = np.zeros(n)
    for features in M.values():
        levels += np.ravel(features.sum(axis=1)) > 0
    return levels


def hash_graph(root, vertices, ed, glv, gle):
    """Make labels for hashing according to the proposed method.

    Produces the graph hash needed for fast comparison, as in section 2.4 of
    :cite:`costa2010fast`. The labels are sorted, so that the hash is the same for
    any order of the vertices.

    Parameters
    ----------
    root : hashable
        The vertex whose neighborhood is hashed.

    vertices : iterable
        The vertices of the neighborhood.

    ed : dict
        The edge dictionary of the whole graph.

    glv : dict
        Labels for vertices of the graph, as strings.

    gle : dict
        Labels for edges of the graph, as strings.

    Returns
    -------
    hash : int.
        The hash value for the given graph.

    """
    # Keep only the edges inside the neighborhood
    vertices = set(vertices)
    neighbors = {i: vertices.intersection(ed[i]) for i in vertices}

    # Make labels for vertices: the distance from the root,
    # and then the distance to each vertex, with its label
    D_root = calculate_distances(root, neighbors)
    Lv = dict()
    for i in vertices:
        D = calculate_distances(i, neighbors)
        label = "|".join(sorted([str(d) + ',' + glv[j] for (j, d) in D.items()]))
        Lv[i] = str(D_root[i]) + ';' + label

    # Expand to labels for edges
    Le = [Lv[i] + ',' + Lv[j] + ',' + gle[(i, j)] for i in vertices for j in neighbors[i]]

    # The labels of the vertices are needed if there are no edges
    encoding = ".".join(sorted(Lv.values())) + ":" + "_".join(sorted(Le))

    # Arash Partov hashing, as in the original
    # implementation of NSPK.
    return APHash(encoding)


def calculate_distances(v, neighbors):
    """Calculate the distances from a vertex, with a breadth first search.

    Parameters
    ----------
    v : hashable
        The vertex where the search starts.

    neighbors : dict
        The set of neighbors of each vertex.

    Returns
    -------
    D : dict
        The distance to each vertex that can be reached.

    """
    D, level, d = {v: 0}, {v}, 0
    while len(level) > 0 and len(D) < len(neighbors):
        d += 1
        level = set().union(*[neighbors[i] for i in level]).difference(D)
        D.update(dict.fromkeys(level, d))
    return D
