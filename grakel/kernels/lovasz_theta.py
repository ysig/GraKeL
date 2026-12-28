"""The lovasz theta kernel as in :cite:`johansson2014global`."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import sys
import warnings

import numpy as np

from grakel.kernels import Kernel
from grakel.graph import Graph
from grakel.tools import compare_samples
from grakel.tools import distribute_samples
from grakel.tools import one_class_svm

from sklearn.utils import check_random_state

from math import sqrt
from numpy import pad
from numpy.linalg import LinAlgError
from scipy.linalg import cholesky
from scipy.linalg import eigvalsh

from collections.abc import Iterable

cvxopt_installed = True
try:
    from cvxopt.base import matrix
    from cvxopt.base import spmatrix
    from cvxopt.solvers import sdp
    from cvxopt.solvers import options
    options['show_progress'] = False
except ImportError:
    cvxopt_installed = False

min_weight = float("1e-10")


class LovaszTheta(Kernel):
    """Lovasz theta kernel as proposed in :cite:`johansson2014global`.

    The values and the samples of the subsets are those of the code of the
    authors, which differs from the paper there. The direction and the weights
    of edges are ignored.

    Parameters
    ----------
    X,Y : *valid-graph-format*
        The pair of graphs on which the kernel is applied.

    n_samples : int, default=50
        The number of samples from each graph. Sizes that have more subsets get more of them.

    subsets_size_range : tuple, len=2, default=(2,8)
        (min, max) size of the vertex set of sampled subgraphs.

    random_state :  RandomState or int, default=None
        A random number generator instance or an int to initialize a RandomState as a seed.

    base_kernel : function (number, number -> number), default=None
        The base kernel between the lovasz values of two subsets that have the same size.
        The kernel adds up its mean over all pairs of subsets of each size.
        If None :math:`f(x,y) = x*y`

    max_dim : int, default=None
        The maximum graph size that can appear both in fit or transform.
        When None, max_dim is calculated based on the size of the biggest graph on fit.
        This can lead to a crash in case a graph appears in transform with size bigger than in fit.

    Attributes
    ----------
    d_ : int,
        The maximum matrix dimension of fit plus 1. Signifies the number
        of features assigned for lovasz labelling.

    random_state_ : RandomState
        A RandomState object handling all randomness of the class.

    """

    _graph_format = "adjacency"

    def __init__(self,
                 n_jobs=None,
                 normalize=False,
                 verbose=False,
                 random_state=None,
                 n_samples=50,
                 subsets_size_range=(2, 8),
                 max_dim=None,
                 base_kernel=None):
        """Initialise a lovasz_theta kernel."""
        # setup valid parameters and initialise from parent
        if not cvxopt_installed:
            raise ImportError('cvxopt should be installed for the '
                              'computation of the Lovasz-Theta Kernel.')

        if sys.platform.startswith("win"):
            warnings.warn(
                "Use of LovaszTheta on Windows may fail due to issues in lapack/cvxopt."
                " Please consider using another Kernel if this affects you."
            )

        super(LovaszTheta, self).__init__(n_jobs=n_jobs,
                                          normalize=normalize,
                                          verbose=verbose)

        self.n_samples = n_samples
        self.subsets_size_range = subsets_size_range
        self.base_kernel = base_kernel
        self.random_state = random_state
        self.max_dim = max_dim
        self._initialized.update({"n_samples": False, "subsets_size_range": False,
                                  "base_kernel": False, "random_state": False,
                                  "max_dim": False})

    def initialize(self):
        """Initialize all transformer arguments, needing initialization."""
        super(LovaszTheta, self).initialize()

        if not self._initialized["n_samples"]:
            if self.n_samples <= 0 or type(self.n_samples) is not int:
                raise TypeError('n_samples must an integer be bigger than '
                                'zero')
            self._initialized["n_samples"] = True

        if not self._initialized["subsets_size_range"]:
            if (type(self.subsets_size_range) is not tuple
                    or len(self.subsets_size_range) != 2
                    or any(type(i) is not int for i in self.subsets_size_range)
                    or self.subsets_size_range[0] > self.subsets_size_range[1]
                    or self.subsets_size_range[0] <= 0):
                raise TypeError('subsets_size_range subset size range'
                                'must be a tuple of two integers in '
                                'increasing order, bigger than 1')
            self._initialized["subsets_size_range"] = True

        if not self._initialized["base_kernel"]:
            if not callable(self.base_kernel) and self.base_kernel is not None:
                raise TypeError('base_kernel between arguments ' +
                                'must be a function')
            self._initialized["base_kernel"] = True
            self.base_kernel_ = self.base_kernel

        if not self._initialized["random_state"]:
            self.random_state_ = check_random_state(self.random_state)
            self._initialized["random_state"] = True

        if not self._initialized["max_dim"]:
            if self.max_dim is not None and (type(self.max_dim) is not int or self.max_dim < 1):
                raise ValueError('max_dim if not None, should be an integer bigger than 1')
            if self.max_dim is None:
                self.d_ = None
            else:
                self.d_ = self.max_dim + 1
            self._initialized["max_dim"] = True

    def parse_input(self, X):
        """Parse and create features for lovasz_theta kernel.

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
            The lovasz metrics for the given input.

        """
        if not isinstance(X, Iterable):
            raise TypeError('input must be an iterable\n')
        else:
            i = 0
            adjm = list()
            max_dim = 0
            for (idx, x) in enumerate(iter(X)):
                is_iter = False
                if isinstance(x, Iterable):
                    x, is_iter = list(x), True
                if is_iter and len(x) in [0, 1, 2, 3]:
                    if len(x) == 0:
                        warnings.warn('Ignoring empty element ' +
                                      'on index: '+str(idx))
                        continue
                    else:
                        # the labels only tell which vertices have no edges
                        x = Graph(*x[:2])
                elif type(x) is not Graph:
                    raise TypeError('each element of X must be either a ' +
                                    'graph or an iterable with at least 1 ' +
                                    'and at most 3 elements\n')
                i += 1
                A = x.get_adjacency_matrix()
                adjm.append(A)
                max_dim = max(max_dim, A.shape[0])

            if self._method_calling == 1:
                if self.d_ is None:
                    self.d_ = max_dim + 1

            if self.d_ < max_dim + 1:
                if self.max_dim is None and self._method_calling == 3:
                    raise ValueError('Maximum dimension of a graph in transform is bigger '
                                     'than the one found in fit. To avoid that use max_dim parameter.')
                else:
                    raise ValueError('max_dim should correspond to the '
                                     'biggest graph inside the dataset')

            out = list()
            for A in adjm:
                X, t = _calculate_lovasz_embeddings_(A)
                U = _calculate_lovasz_labelling_(X, t, self.d_)
                out.append(self._calculate_MEC_(U))

            if i == 0:
                raise ValueError('parsed input is empty')

            return out

    def pairwise_operation(self, x, y):
        """Lovasz theta kernel as proposed in :cite:`johansson2014global`.

        Parameters
        ----------
        x, y : np.array or list
            The metrics of two graphs for all levels.

        Returns
        -------
        kernel : number
            The kernel value.

        """
        if self.base_kernel_ is None:
            return np.dot(x, y)
        return compare_samples(x, y, self.base_kernel_)

    def _calculate_MEC_(self, U):
        """Calculate the minimum enclosing cones for given U.

        Calculates the lovasz values on a set of randomly sampled subsets.

        Parameters
        ----------
        U : np.array, ndim=2
            The lovasz labelling: a unit vector in each column.

        Returns
        -------
        level_values : np.array, shape=(num_of_levels,) or list
            For the default base kernel, returns for all levels the mean over
            the sampled subsets. For any other, returns for all levels an array
            with the value of each sampled subset.

        """
        # Calculate subsets
        n = U.shape[1]
        samples_on_subsets = distribute_samples(n, self.subsets_size_range, self.n_samples)

        phi = list()
        for level in range(self.subsets_size_range[0], self.subsets_size_range[1] + 1):
            if level == n:
                # The set of all vertices always counts, once
                subsets = [np.arange(n)]
            else:
                subsets = [self.random_state_.choice(n, level, replace=False)
                           for _ in range(samples_on_subsets.get(level, 0))]
            phi.append(np.array([_minimum_cone_(U[:, indexes]) for indexes in subsets]))

        if self.base_kernel_ is None:
            # The mean of the products of all pairs is the product of the means
            return np.array([np.mean(values) if len(values) else 0. for values in phi])
        return phi


def _calculate_lovasz_embeddings_(A):
    """Calculate the lovasz embeddings for the given graph.

    Parameters
    ----------
    A : np.array, ndim=2
        The adjacency matrix.

    Returns
    -------
    optimization_solution : np.array
        Returns the slack variable solution
        of the primal optimization program.
        It is -1 for vertices that are not adjacent.

    lovasz_theta : float
        Returns the lovasz theta number.

    """
    # The kernel is defined for undirected graphs, without weights and self loops
    tf_adjm = np.abs(A) > min_weight
    i_list, j_list = np.nonzero(np.triu(tf_adjm | tf_adjm.T, k=1))

    nv = A.shape[0]
    ne = len(i_list)

    # There is a variable for each edge, that is free to change its elements
    e_list = list(range(ne))
    x_list = [int(i*nv + j) for (i, j) in zip(i_list, j_list)]

    # Add on the last row, diagonal elements
    e_list = e_list+(nv*[ne])
    x_list = x_list+[int(i*nv + i) for i in range(nv)]

    # initialise g sparse (to values -1, based on two list that
    # define index and one that defines shape
    g_sparse = spmatrix(-1, x_list, e_list, (nv*nv, ne+1))

    # Initialise optimization parameters
    h = matrix(-1.0, (nv, nv))
    c = matrix([0.0]*ne + [1.0])

    # Solve the convex optimization problem
    sol = sdp(c, Gs=[g_sparse], hs=[h])

    return np.array(sol['ss'][0]), sol['x'][ne]


def _calculate_lovasz_labelling_(X, t, d):
    """Calculate the lovasz labelling for the extracted embeddings.

    Parameters
    ----------
    X : np.array, ndim=2
        The optimization solution of the sdp program.

    t : float
        Returns the lovasz theta number.

    d : int
        The number of features size.

    Returns
    -------
    U : np.array, ndim=2
        Returns a unit vector for each vertex, in its columns.
        They are orthogonal for vertices that are not adjacent.

    """
    n = X.shape[0]

    try:
        V = cholesky(X)
    except LinAlgError:
        # X is zero for a complete graph
        x = X.diagonal()
        x.setflags(write=True)
        x += 2*abs(eigvalsh(X, lower=False, subset_by_index=(0, 0))[0]) + np.finfo(float).eps
        V = cholesky(X)

    V = pad(V, [(0, d-n), (0, 0)], mode='constant', constant_values=0)

    c = np.zeros(shape=(d,))
    c[-1] = 1

    C = np.outer(c, np.ones(shape=(n,)))

    U = 1/sqrt(t)*(C+V)
    return U


def _minimum_cone_(U):
    """Calculate the minimum cone.

    Finds the cone with the smallest angle, with its point
    in the origin, enclosing the vectors in U.

    Parameters
    ----------
    U : np.array, ndim=2
        The unit vectors that will be enclosed, in its columns.

    Returns
    -------
    angle_cosine : float
        Returns the cosine of the angle between the center of the
        cone and the vectors that are the furthest from it.

    """
    # The largest cos(t) is the distance between the origin and the convex hull
    # of the vectors, and the maximum of the one-class SVM is 1 over its square.
    # The small diagonal leaves only one solution if vectors are equal.
    K = np.dot(U.T, U) + 1e-10*np.eye(U.shape[1])
    return 1/sqrt(np.sum(one_class_svm(K)))
