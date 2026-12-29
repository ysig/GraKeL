"""The svm theta kernel as defined in :cite:`johansson2014global`."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import warnings

import numpy as np

from scipy.linalg import eigvalsh
from sklearn.svm import OneClassSVM
from sklearn.utils import check_random_state

from grakel.kernels import Kernel
from grakel.graph import Graph
from grakel.tools import compare_samples
from grakel.tools import one_class_svm
from grakel.tools import sample_subsets

from collections.abc import Iterable

min_weight = float("1e-10")


def _inner(x, y):
    return x*y


class SvmTheta(Kernel):
    """Calculate the SVM theta kernel.

    See :cite:`johansson2014global`. The direction and the weights of edges are ignored,
    but only a positive weight makes an edge.

    Parameters
    ----------
    X,Y : *valid-graph-format*
        The pair of graphs on which the kernel is applied.

    n_samples : int, default=50
        Number of samples from each graph, divided evenly among the sizes of the subsets.
        The default metric needs no samples: it uses the exact mean of all subsets.

    subsets_size_range : tuple, len=2, default=(2,8)
        (min, max) size of the vertex set of sampled subgraphs.

    metric : function (number, number -> number), default=:math:`f(x,y)=x*y`
        The base kernel between the values of two subsets that have the same size.
        The kernel adds up its mean over all pairs of subsets of each size.

    random_state :  RandomState or int, default=None
        A random number generator instance or an int to initialize a RandomState as a seed.

    Attributes
    ----------
    random_state_ : RandomState
        A RandomState object handling all randomness of the class.

    """

    _graph_format = "adjacency"

    def __init__(self, n_jobs=None, normalize=False,
                 verbose=False, random_state=None, n_samples=50,
                 subsets_size_range=(2, 8), metric=_inner):
        """Initialise a svm_theta kernel."""
        # setup valid parameters and initialise from parent
        super(SvmTheta, self).__init__(n_jobs=n_jobs,
                                       normalize=normalize,
                                       verbose=verbose)

        self.n_samples = n_samples
        self.subsets_size_range = subsets_size_range
        self.metric = metric
        self.random_state = random_state
        self._initialized.update({"n_samples": False, "subsets_size_range": False,
                                  "metric": False, "random_state": False})

    def initialize(self):
        """Initialize all transformer arguments, needing initialization."""
        super(SvmTheta, self).initialize()
        if not self._initialized["n_samples"]:
            if self.n_samples <= 0 or type(self.n_samples) is not int:
                raise TypeError('n_samples must an integer be bigger '
                                'than zero')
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

        if not self._initialized["metric"]:
            if not callable(self.metric):
                raise TypeError('metric between arguments' +
                                'must be a function')
            self.metric_ = self.metric
            self._initialized["metric"] = True

        if not self._initialized["random_state"]:
            self.random_state_ = check_random_state(self.random_state)
            self._initialized["random_state"] = True

    def parse_input(self, X):
        """Parse and create features for svm_theta kernel.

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
            The svm theta metrics for the given input.

        """
        if not isinstance(X, Iterable):
            raise TypeError('input must be an iterable\n')
        else:
            i = 0
            out = list()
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
                dual_coefs = _calculate_svm_theta_(x.get_adjacency_matrix(),
                                                   only_sum=self.metric_ is _inner)
                out.append(self._calculate_svm_theta_levels_(dual_coefs))

            if i == 0:
                raise ValueError('parsed input is empty')

            return out

    def pairwise_operation(self, x, y):
        """Svm theta kernel as proposed in :cite:`johansson2014global`.

        Parameters
        ----------
        x, y : np.array or list
            The metrics of two graphs for all levels.

        Returns
        -------
        kernel : number
            The kernel value.

        """
        if self.metric_ is _inner:
            return np.dot(x, y)
        return compare_samples(x, y, self.metric_)

    def _calculate_svm_theta_levels_(self, dual_coefs):
        """Calculate the svm_theta by levels for a maximum number of samples.

        Parameters
        ----------
        dual_coefs : np.array, ndim=1
            The dual coefficient of each vertex.

        Returns
        -------
        level_values : np.array, shape=(num_of_levels,) or list
            For the default metric, returns for all levels the mean over all
            subsets. For any other, returns for all levels an array with the
            value of each sampled subset.

        """
        n = len(dual_coefs)
        if self.metric_ is _inner:
            # Each vertex is in a fraction level/n of the subsets, so there is no need to sample
            levels = np.arange(self.subsets_size_range[0], self.subsets_size_range[1] + 1)
            return np.where(levels <= n, levels * np.sum(dual_coefs) / max(n, 1), 0.)

        subsets = sample_subsets(n, self.subsets_size_range, self.n_samples, self.random_state_)
        return [np.sum(dual_coefs[level], axis=1) for level in subsets]


def _calculate_svm_theta_(A, only_sum=False):
    """Calculate the svm theta for the given graph.

    Parameters
    ----------
    A: np.array, ndim=2
        A square numpy array corresponding to the adjacency matrix.

    only_sum: bool, default=False
        Defines if only the sum of the coefficients has to be accurate, which
        takes less time for large graphs.

    Returns
    -------
    dual_coefs: np.array, ndim=1
        Returns the dual coefficient of each vertex. Their sum is the svm theta number.

    """
    # The kernel is defined for undirected graphs, without weights and self loops
    K = A > min_weight
    K = (K | K.T).astype(float)
    np.fill_diagonal(K, .0)
    n = K.shape[0]
    if not K.any():
        # Without edges, the coefficient of every vertex is 1
        return np.ones(shape=(n,))

    # K is positive semidefinite if rho is at least the absolute value of the
    # lowest eigenvalue. The authors take a rho that is higher by 1e-5: this
    # leaves only one solution, which does not depend on the order of vertices.
    rho = 1e-5 - eigvalsh(K, lower=False, subset_by_index=(0, 0))[0]
    K /= rho
    np.fill_diagonal(K, 1.)

    if n <= 128 or not only_sum:
        return one_class_svm(K)

    # No coefficient of the solution is above 1, and their sum is at least
    # n^2/sum(K). With this nu, the coefficients of the svm have exactly this
    # sum. So they never reach their limit of 1, and only have to be rescaled.
    svm = OneClassSVM(kernel="precomputed", nu=n/np.sum(K))
    svm.fit(K)
    alphas = np.zeros(shape=(n,))
    np.put(alphas, svm.support_, svm.dual_coef_[0])
    return alphas*np.sum(alphas)/alphas.dot(K).dot(alphas)
