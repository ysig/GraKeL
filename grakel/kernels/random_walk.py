"""RW-kernel. as in :cite:`kashima2003marginalized`, :cite:`gartner2003graph`."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import warnings

import numpy as np

from itertools import product

if np.__version__ < '2.0.0':
    from numpy import ComplexWarning
else:
    from numpy.exceptions import ComplexWarning
from numpy.linalg import inv
from numpy.linalg import eigh
from numpy.linalg import multi_dot
from numpy.linalg import eigvals
from scipy.linalg import expm
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import cg
from scipy.sparse.linalg import gmres
from scipy.sparse.linalg import LinearOperator

from grakel.kernels import Kernel
from grakel.graph import Graph

from collections.abc import Iterable


class RandomWalk(Kernel):
    """The random walk kernel class.

    See :cite:`kashima2003marginalized`, :cite:`gartner2003graph`
    and :cite:`vishwanathan2006fast`.

    Parameters
    ----------
    lambda : float
        A lambda factor concerning summation.

    method_type : str, valid_values={"baseline", "fast"}
        The method to use for calculating random walk kernel:
            + "baseline" *Complexity*: :math:`O(|V|^6)`
              (see :cite:`kashima2003marginalized`, :cite:`gartner2003graph`)
            + "fast" *Complexity*: :math:`O((|E|+|V|)|V||M|)`
              (see :cite:`vishwanathan2006fast`)

    kernel_type : str, valid_values={"geometric", "exponential"}
        Defines how inner summation will be applied.

    p : int or None
        If initialised defines the number of steps.

    Attributes
    ----------
    mu_ : list
        List of coefficients concerning a finite sum, in case p is not None.

    """

    _graph_format = "adjacency"

    def __init__(self, n_jobs=None,
                 normalize=False, verbose=False,
                 lamda=0.1, method_type="fast",
                 kernel_type="geometric", p=None):
        """Initialise a random_walk kernel."""
        # setup valid parameters and initialise from parent
        super(RandomWalk, self).__init__(
            n_jobs=n_jobs, normalize=normalize, verbose=verbose)

        # Ignores ComplexWarning as it does not signify anything problematic
        warnings.filterwarnings('ignore', category=ComplexWarning)

        # Setup method type and define operation.
        self.method_type = method_type
        self.kernel_type = kernel_type
        self.p = p
        self.lamda = lamda
        self._initialized.update({"method_type": False, "kernel_type": False,
                                  "p": False, "lamda": False})

    def initialize(self):
        """Initialize all transformer arguments, needing initialization."""
        super(RandomWalk, self).initialize()

        if not self._initialized["method_type"]:
            # Setup method type and define operation.
            if (self.method_type == "baseline" or
                    (self.method_type == "fast"
                     and self.p is None
                     and self.kernel_type == "geometric")):
                self.add_input_ = idem
            elif self.method_type == "fast":
                # Spectral Decomposition if adjacency matrix is symmetric
                self.add_input_ = sd
            else:
                raise ValueError('unsupported method_type')
            self._initialized["method_type"] = True

        if not self._initialized["kernel_type"]:
            if self.kernel_type not in ["geometric", "exponential"]:
                raise ValueError('unsupported kernel type: either "geometric" '
                                 'or "exponential"')

        if not self._initialized["p"]:
            if self.p is not None:
                if type(self.p) is int and self.p > 0:
                    if self.kernel_type == "exponential":
                        self.mu_ = [1]
                        fact = 1
                        power = 1
                        for k in range(1, self.p + 1):
                            fact *= k
                            power *= self.lamda
                            self.mu_.append(power/fact)
                    else:
                        self.mu_ = [1]
                        power = 1
                        for k in range(1, self.p + 1):
                            power *= self.lamda
                            self.mu_.append(power)
                else:
                    raise TypeError('p must be a positive integer bigger than '
                                    'zero or nonetype')
                self._initialized["kernel_type"] = True

        if not self._initialized["lamda"]:
            if self.lamda <= 0:
                raise TypeError('lambda must be positive bigger than equal')
            self._initialized["lamda"] = True

        # The user's lamda is never modified in place -- the value actually
        # used is _lamda, which parse_input lowers if the walk series would
        # otherwise diverge on the graphs it is given. Every fit starts again
        # from the user's lamda, as an earlier one may have lowered it.
        self._lamda = self.lamda

    # how far below the divergence bound to sit when lamda has to be lowered:
    # right at the bound inv(I - lamda W) is near singular
    _lamda_safety = 0.9

    @staticmethod
    def _spectral_radius(A):
        """Return the largest absolute eigenvalue of an adjacency matrix."""
        if A.shape[0] == 0:
            return 0.
        if np.array_equal(A, A.T):
            return float(np.max(np.absolute(eigvals(A))))

        # The eigenvalues of a directed graph are those of its strongly
        # connected components. If several of these have the same one, such as
        # cycles in a row, it has large rounding errors in the whole matrix.
        n, component = connected_components(A, connection='strong')
        parts = [np.flatnonzero(component == i) for i in range(n)]
        return max(float(np.max(np.absolute(eigvals(A[np.ix_(i, i)])))) for i in parts)

    def _tune_lamda(self, spectral_radii):
        """Keep the walk series convergent on the graphs actually given.

        A geometric random walk sums lamda^k over the walks of the product
        graph, so it converges only while lamda stays below the inverse of that
        product graph's spectral radius -- which is the product of the two
        graphs' radii, making the binding case the largest radius against
        itself. A fixed threshold on lamda alone cannot see that, which is why
        the default of 0.1 still diverged on denser graphs and only surfaced
        much later as a negative self similarity and a bare numpy NaN warning.

        The exponential kernel converges for every lamda and a finite p is a
        plain finite sum, so neither is touched.

        """
        if self.kernel_type != "geometric" or self.p is not None:
            return
        if not spectral_radii:
            return

        rho = max(spectral_radii)
        if rho <= 0:
            return
        limit = 1.0 / (rho ** 2)

        if self._method_calling in (1, 2):
            # fitting: pick a lamda that works, and say so
            if not self._below_limit(rho, rho):
                self._lamda = self._lamda_safety * limit
                warnings.warn(
                    'lamda=' + repr(self.lamda) + ' makes the random walk '
                    'series diverge on these graphs, whose largest spectral '
                    'radius is ' + format(rho, '.4g') + ': convergence needs '
                    'lamda < ' + format(limit, '.4g') + '. Using lamda=' +
                    format(self._lamda, '.4g') + ' instead. Pass a smaller '
                    'lamda, or p=<int> for a fixed number of steps, to '
                    'silence this.', RuntimeWarning)
        else:
            # transforming: the fitted lamda has to stand, or the test kernel
            # would not be the one the model was fitted with
            if not self._below_limit(rho, rho):
                warnings.warn(
                    'the graphs passed to transform have a larger spectral '
                    'radius (' + format(rho, '.4g') + ') than the fitted '
                    'ones, so lamda=' + format(self._lamda, '.4g') + ' no '
                    'longer converges on them (it needs to stay below ' +
                    format(limit, '.4g') + '). Refit with a smaller lamda: it '
                    'cannot be changed now without invalidating the fit.',
                    RuntimeWarning)

    def _below_limit(self, x_radius, y_radius, share=1 - 1e-9):
        """Tell if lamda is below its limit for two graphs, or a share of it.

        The geometric series converges below the limit. The radii have rounding
        errors, so a lamda exactly at the limit can look as if it was just
        below it. This is why the default share is not 1.

        Parameters
        ----------
        x_radius, y_radius : float
            The spectral radii of the adjacency matrices.

        share : float
            The share of the limit.

        Returns
        -------
        below_limit : bool
            True if lamda is below this share of the limit.

        """
        return self._lamda * x_radius * y_radius < share

    def _add_walks(self, Ax, Ay):
        """Add up the common walks of two graphs, one length after the other.

        This is how the kernel is defined, and the fixed-point iteration of
        :cite:`vishwanathan2010graph` s.4.3. The other fast methods need
        symmetric matrices, so undirected graphs.

        Without labels, a common walk is any walk of the first graph together
        with any walk of the same length of the second one. So one vector for
        each graph is enough (Lemma 2 of the same paper).

        Parameters
        ----------
        Ax, Ay : np.arrays
            The adjacency matrices of the graphs.

        Returns
        -------
        kernel : number
            The kernel value.

        """
        x, y = np.ones(Ax.shape[0]), np.ones(Ay.shape[0])
        kernel = x.sum()*y.sum()
        k = 0
        while k != self.p and not negligible(x) and np.isfinite(kernel):
            k += 1
            x, y = Ax.dot(x), Ay.dot(y)
            # Keep the largest number in y at 1, and its size in x. Otherwise,
            # one of the two can overflow while the other one vanishes.
            scale = np.max(np.absolute(y), initial=0)
            if scale == 0:
                break
            y /= scale
            x *= scale*self._lamda
            if self.kernel_type == "exponential":
                x /= k
            kernel += x.sum()*y.sum()
        return kernel

    def parse_input(self, X):
        """Parse and create features for random_walk kernel.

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
            For each graph, the output of `idem` or `sd` for its adjacency
            matrix, and a tuple: the adjacency matrix, a bool that is True for
            an undirected graph, and the spectral radius.

        """
        if not isinstance(X, Iterable):
            raise TypeError('input must be an iterable\n')
        else:
            i = 0
            out = list()
            spectral_radii = list()
            for (idx, x) in enumerate(iter(X)):
                is_iter = isinstance(x, Iterable)
                if is_iter:
                    x = list(x)
                if is_iter and len(x) in [0, 1, 2, 3]:
                    if len(x) == 0:
                        warnings.warn('Ignoring empty element' +
                                      ' on index: '+str(idx))
                        continue
                    else:
                        # the labels only tell which vertices have no edges
                        A = Graph(*x[:2]).get_adjacency_matrix()
                elif type(x) is Graph:
                    A = x.get_adjacency_matrix()
                else:
                    raise TypeError('each element of X must be either a ' +
                                    'graph or an iterable with at least 1 ' +
                                    'and at most 3 elements\n')
                i += 1
                radius = self._spectral_radius(A)
                spectral_radii.append(radius)
                out.append((self.add_input_(A), (A, np.array_equal(A, A.T), radius)))

            if i == 0:
                raise ValueError('parsed input is empty')

            self._tune_lamda(spectral_radii)
            return out

    def pairwise_operation(self, X, Y):
        """Calculate the random walk kernel.

        Fast:
        Spectral demoposition algorithm as presented in
        :cite:`vishwanathan2006fast` p.13, s.4.4, with
        complexity of :math:`O((|E|+|V|)|E||V|^2)` for graphs witout labels.
        If one of the graphs is directed, fixed-point iterations as presented
        in :cite:`vishwanathan2010graph` s.4.3.

        Baseline:
        Algorithm presented in :cite:`kashima2003marginalized`,
        :cite:`gartner2003graph` with complexity of :math:`O(|V|^6)`

        Parameters
        ----------
        X, Y : Objects
            Objects as produced from parse_input.

        Returns
        -------
        kernel : number
            The kernel value.

        """
        X, (Ax, x_undirected, x_radius) = X
        Y, (Ay, y_undirected, y_radius) = Y
        undirected = x_undirected and y_undirected

        if self.method_type == "baseline":
            # calculate the product graph
            XY = np.kron(X, Y)

            # algorithm presented in
            # [Kashima et al., 2003; Gartner et al., 2003]
            # complexity of O(|V|^6)

            # XY is a square matrix
            s = XY.shape[0]

            if self.p is not None:
                P = np.eye(XY.shape[0])
                S = self.mu_[0] * P
                for k in self.mu_[1:]:
                    P = np.matmul(P, XY)
                    S += k*P
            else:
                if self.kernel_type == "geometric":
                    kernel, solved = invert(np.identity(s) - self._lamda*XY)
                    if not solved and self._below_limit(x_radius, y_radius):
                        return add_by_doubling(self._lamda*XY, np.eye(1))
                    return kernel
                elif self.kernel_type == "exponential":
                    S = expm(self._lamda*XY).T

            return np.sum(S)
        elif self.method_type == "fast" and (self.p is not None or self.kernel_type == "exponential"):
            if not undirected:
                return self._add_walks(Ax, Ay)

            # Spectral demoposition algorithm as presented in
            # [Vishwanathan et al., 2006] p.13, s.4.4, with
            # complexity of O((|E|+|V|)|E||V|^2) for graphs
            # witout labels

            # calculate kernel
            qi_Pi, wi = X
            qj_Pj, wj = Y

            # calculate flanking factor
            ff = np.expand_dims(np.kron(qi_Pi, qj_Pj), axis=0)

            # calculate D based on the method
            Dij = np.kron(wi, wj)
            if self.p is not None:
                D = np.ones(shape=(Dij.shape[0],))
                S = self.mu_[0] * D
                for k in self.mu_[1:]:
                    D *= Dij
                    S += k*D

                S = np.diagflat(S)
            else:
                # Exponential
                S = np.diagflat(np.exp(self._lamda*Dij))
            return ff.dot(S).dot(ff.T).item()
        else:
            # Right below the limit, it takes too many steps to add up all walks
            if not undirected and self._below_limit(x_radius, y_radius, 0.99):
                return self._add_walks(Ax, Ay)

            # Random Walk
            # Conjugate Gradient Method as presented in
            # [Vishwanathan et al., 2006] p.12, s.4.2
            xs, ys = Ax.shape[0], Ay.shape[0]
            mn = xs*ys

            def lsf(x, lamda):
                xm = x.reshape((xs, ys), order='F')
                y = np.reshape(multi_dot((Ax, xm, Ay.T)), (mn,), order='F')
                return x - self._lamda * y

            # A*x=b
            A = LinearOperator((mn, mn), matvec=lambda x: lsf(x, self._lamda))
            b = np.ones(mn)
            below_limit = self._below_limit(x_radius, y_radius)
            kernel, solved = solve(A, b, undirected, below_limit)
            if below_limit and not solved:
                # The weight of a step is split so that both have the same radius
                P = Ax * np.sqrt(self._lamda*y_radius/x_radius)
                Q = Ay * np.sqrt(self._lamda*x_radius/y_radius)
                return add_by_doubling(P, Q)
            return kernel


class RandomWalkLabeled(RandomWalk):
    """The labeled random walk kernel class.

    See :cite:`kashima2003marginalized`, :cite:`gartner2003graph`
    and :cite:`vishwanathan2006fast`.

    Parameters
    ----------
    lambda : float
        A lambda factor concerning summation.

    method_type : str, valid_values={"baseline", "fast"}
        The method to use for calculating random walk kernel [geometric]:
            + "baseline" *Complexity*: :math:`O(|V|^6)`
              (see :cite:`kashima2003marginalized`,
              :cite:`gartner2003graph`)
            + "fast" *Complexity*: :math:`O(|E|^{2}rd|V|^{3})`
              (see :cite:`vishwanathan2006fast`)

    kernel_type : str, valid_values={"geometric", "exponential"}
        Defines how inner summation will be applied.

    p : int, optional
        If initialised defines the number of steps.

    Attributes
    ----------
    _lamda : float, default=0.1
        A lambda factor concerning summation.

    _kernel_type : str, valid_values={"geometric", "exponential"},
    default="geometric"
        Defines how inner summation will be applied.

    _method_type : str valid_values={"baseline", "fast"},
    default="fast"
        The method to use for calculating random walk kernel:
            + "baseline" *Complexity*: :math:`O(|V|^6)`
              (see :cite:`kashima2003marginalized`,
              :cite:`gartner2003graph`)
            + "fast" *Complexity*: :math:`O((|E|+|V|)|V||M|)`
              (see :cite:`vishwanathan2006fast`)

    _p : int, default=1
        If not -1, the number of steps of the random walk kernel.

    """

    _graph_format = "adjacency"

    def __init__(self, n_jobs=None,
                 normalize=False, verbose=False,
                 lamda=0.1, method_type="fast",
                 kernel_type="geometric", p=None):
        """Initialise a labeled random_walk kernel."""
        # Initialise from parent
        super(RandomWalkLabeled, self).__init__(
            n_jobs=n_jobs, normalize=normalize, verbose=verbose,
            lamda=lamda, method_type=method_type, kernel_type=kernel_type,
            p=p)

    def parse_input(self, X):
        """Parse and create features for graphlet_sampling kernel.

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
            For each graph, a dictionary from each pair of labels to the
            adjacency matrix of the edges between them, the number of vertices
            and a tuple: the full adjacency matrix, a bool that is True for an
            undirected graph, the spectral radius, and a dictionary from each
            label to its vertices, as a vector of zeros and ones.

        """
        if not isinstance(X, Iterable):
            raise TypeError('input must be an iterable\n')
        else:
            i = 0
            proc = list()
            for (idx, x) in enumerate(iter(X)):
                is_iter = isinstance(x, Iterable)
                if is_iter:
                    x = list(x)
                if is_iter and len(x) in [1, 2, 3]:
                    if len(x) == 0:
                        warnings.warn('Ignoring empty element' +
                                      ' on index: '+str(idx))
                        continue
                    else:
                        x = Graph(x[0], x[1], {}, self._graph_format)
                elif type(x) is not Graph:
                    raise TypeError('each element of X must be either a ' +
                                    'graph or an iterable with at least 2 ' +
                                    'and at most 3 elements\n')
                i += 1
                x.desired_format("adjacency")
                Ax = x.get_adjacency_matrix()
                Lx = x.get_labels(purpose="adjacency")
                Lx = [Lx[idx] for idx in range(Ax.shape[0])]
                proc.append((Ax, Lx, Ax.shape[0]))

            out = list()
            spectral_radii = list()
            for Ax, Lx, s in proc:
                amss = dict()
                labels = set(Lx)
                vertices = {t: np.array([float(label == t) for label in Lx]) for t in labels}
                for t in product(labels, labels):
                    amss[t] = Ax * np.outer(vertices[t[0]], vertices[t[1]])
                radius = self._spectral_radius(Ax)
                spectral_radii.append(radius)
                out.append((amss, s, (Ax, np.array_equal(Ax, Ax.T), radius, vertices)))

            if i == 0:
                raise ValueError('parsed input is empty')

            self._tune_lamda(spectral_radii)
            return out

    def _add_labeled_walks(self, Ax, Ay, x_vertices, y_vertices):
        """Add up the common walks of two graphs, one length after the other.

        As in _add_walks, but both walks have to visit the same labels. This
        takes a number for each pair of vertices.

        Parameters
        ----------
        Ax, Ay : np.arrays
            The adjacency matrices of the graphs.

        x_vertices, y_vertices : dicts
            The vertices with each label, as vectors of zeros and ones.

        Returns
        -------
        kernel : number
            The kernel value.

        """
        same = same_label(x_vertices, y_vertices, (Ax.shape[0], Ay.shape[0]))

        # Walks without a step also count if the labels are different
        kernel = float(same.size)
        walks = same
        while not negligible(walks) and np.isfinite(kernel):
            walks = self._lamda * same * Ax.dot(walks).dot(Ay.T)
            kernel += walks.sum()
        return kernel

    def pairwise_operation(self, X, Y):
        """Calculate the labeled random walk kernel.

        Fast [geometric]:
        Conjugate Gradient method as presented in
        :cite:`vishwanathan2006fast` p.12, s.4.2, with
        complexity of :math:`O(|E|^{2}rd|V|^{3})` for labeled graphs.
        If one of the graphs is directed, fixed-point iterations as presented
        in :cite:`vishwanathan2010graph` s.4.3.

        Baseline:
        Algorithm presented in :cite:`kashima2003marginalized`,
        :cite:`gartner2003graph` with complexity of :math:`O(|V|^6)`

        Parameters
        ----------
        X, Y : tuples
            Objects as produced from parse_input.

        Returns
        -------
        kernel : number
            The kernel value.

        """
        X, xs, (Ax, x_undirected, x_radius, x_vertices) = X
        Y, ys, (Ay, y_undirected, y_radius, y_vertices) = Y
        undirected = x_undirected and y_undirected
        ck = set(X.keys()) & (set(Y.keys()))

        mn = xs * ys

        if self.kernel_type == "exponential" or self.method_type == "baseline" or self.p is not None:
            # Claculate Kronecker product matrix
            XY = np.zeros(shape=(mn, mn))
            for k in ck:
                XY += np.kron(X[k], Y[k])

            # XY is a square matrix
            s = XY.shape[0]

            if self.p is not None:
                P = np.eye(XY.shape[0])
                S = self.mu_[0] * P
                for k in self.mu_[1:]:
                    P = np.matmul(P, XY)
                    S += k*P
            elif self.kernel_type == "exponential":
                S = expm(self._lamda*XY).T
            elif self.kernel_type == "geometric":
                # Baseline Algorithm as presented in
                # [Vishwanathan et al., 2006]
                Id = np.identity(s)
                kernel, solved = invert(Id - self._lamda*XY)
                if not solved and self._below_limit(x_radius, y_radius):
                    return add_by_doubling(self._lamda*XY, np.eye(1))
                return kernel

            return np.sum(S)
        elif self.method_type == "fast" and self.kernel_type == "geometric":
            # Right below the limit, it takes too many steps to add up all walks
            if not undirected and self._below_limit(x_radius, y_radius, 0.99):
                return self._add_labeled_walks(Ax, Ay, x_vertices, y_vertices)

            # Conjugate Gradient Method as presented in
            # [Vishwanathan et al., 2006] p.12, s.4.2
            AxAy = [(X[k], Y[k]) for k in ck]

            if len(ck):
                def lsf(x, lamda):
                    y = 0
                    xm = x.reshape((xs, ys), order='F')
                    for Ax, Ay in AxAy:
                        # (Ay kron Ax) vec(xm) = vec(Ax xm Ay^T). Between two
                        # different labels, Ay is not symmetric.
                        y += np.reshape(multi_dot((Ax, xm, Ay.T)), (mn,), order='F')
                    return x - self._lamda * y
            else:
                def lsf(x, lamda):
                    return x - np.zeros(mn)

            # A*x=b
            A = LinearOperator((mn, mn), matvec=lambda x: lsf(x, self._lamda))
            b = np.ones(mn)
            below_limit = self._below_limit(x_radius, y_radius)
            kernel, solved = solve(A, b, undirected, below_limit)
            if below_limit and not solved:
                # This needs the matrix of the product graph. A pair of vertices
                # with different labels only has the walk without a step.
                i, j = np.nonzero(same_label(x_vertices, y_vertices, (xs, ys)))
                if len(i) <= 2000:
                    W = self._lamda * Ax[np.ix_(i, i)] * Ay[np.ix_(j, j)]
                    return mn - len(i) + add_by_doubling(W, np.eye(1))
                warnings.warn(
                    'lamda is so close to its limit for a pair of large graphs '
                    'that their kernel value is not reliable. Pass a smaller '
                    'lamda, or p=<int> for a fixed number of steps.',
                    RuntimeWarning)
            return kernel


def idem(x):
    """Take an adjacency matrix as it is.

    Parameters
    ----------
    x : np.array
        The adjacency matrix.

    Returns
    -------
    x : np.array
        The same matrix.

    """
    return x


def sd(x):
    """Spectral decomposition of an adjacency matrix.

    The kernel takes the transpose of the eigenvectors for their inverse. So
    they have to be orthonormal, which `eig` does not ensure if an eigenvalue is
    repeated, and which is not possible for a directed graph.

    Parameters
    ----------
    x : np.array
        The adjacency matrix.

    Returns
    -------
    decomposition : tuple
        The sum of each eigenvector and the eigenvalues.
        It is None for a directed graph.

    """
    if not np.array_equal(x, x.T):
        return None
    w, v = eigh(x)
    return np.sum(v, axis=0), w


def negligible(walks):
    """Tell if the walks that are longer than these ones can be left out.

    A longer walk is another walk that leads to the start of one of these,
    followed by it. So all longer ones together add at most max(walks) times
    the kernel value.

    Parameters
    ----------
    walks : np.array
        For all walks of one length, their weight in the kernel by the vertex,
        or pair of vertices, that they start from.

    Returns
    -------
    negligible : bool
        True if the longer walks do not change the kernel value.

    """
    return np.max(np.absolute(walks), initial=0) <= 1e-12


def invert(A):
    """Invert the matrix of the linear system of a geometric random walk kernel.

    Parameters
    ----------
    A : np.array
        The matrix of the linear system.

    Returns
    -------
    kernel : number
        The sum of the inverse.

    solved : bool
        Tells if the sum is close enough to the exact one. For directed graphs,
        the rounding errors can be large.

    """
    S = inv(A).T
    solved = np.allclose(A.dot(np.sum(S, axis=0)), 1, rtol=0, atol=1.0e-8)
    return np.sum(S), solved


def solve(A, b, symmetric, below_limit):
    """Solve A x = b, the linear system of a geometric random walk kernel.

    Parameters
    ----------
    A : LinearOperator
        The matrix of the linear system.

    b : np.array
        The right-hand side of the linear system.

    symmetric : bool
        Defines if A is symmetric, so if both graphs are undirected.

    below_limit : bool
        Defines if lamda is below its limit for the two graphs.

    Returns
    -------
    kernel : number
        The sum of x.

    solved : bool
        Tells if x is close enough to the solution.

    """
    if symmetric:
        # The kernel is the full sum of :cite:`vishwanathan2010graph` eq. 8 and
        # 16, and the paper solves the system up to this tolerance (s.5). The
        # program of its authors also stops after 20 steps, which can be too
        # early if lamda is close to its limit. Beyond it, there is no such sum.
        x, info = cg(A, b, rtol=1.0e-6, maxiter=1000 if below_limit else 20)
    else:
        # The Conjugate Gradient Method needs a symmetric matrix
        x, info = gmres(A, b, rtol=1.0e-10, restart=100, maxiter=2)
    return np.sum(x), info == 0


def add_by_doubling(P, Q):
    """Add up the common walks of two graphs, for a series that converges slowly.

    This is the sum that defines the kernel, :cite:`vishwanathan2010graph` eq. 8.
    Every step doubles the number of lengths in the sum: if S has the walks with
    less than k steps, by the pair of vertices that they start from, then
    P^k S (Q^k)^T has those with k to 2k - 1 steps. For positive weights, all
    numbers are positive. So this stays accurate if the sum is very large, when
    the linear system has too large rounding errors.

    Parameters
    ----------
    P, Q : np.arrays
        The adjacency matrices of the graphs, times the weight of a step.

    Returns
    -------
    kernel : number
        The kernel value. It is infinite if it is too large for a float.

    """
    S = np.ones((P.shape[0], Q.shape[0]))
    while not negligible(np.outer(P.sum(axis=1), Q.sum(axis=1))):
        S = S + P.dot(S).dot(Q.T)
        if not np.all(np.isfinite(S)):
            return np.inf
        P, Q = P.dot(P), Q.dot(Q)
    return np.sum(S)


def same_label(x_vertices, y_vertices, shape):
    """Find all pairs of vertices of two graphs that have the same label.

    Parameters
    ----------
    x_vertices, y_vertices : dicts
        The vertices with each label, as vectors of zeros and ones.

    shape : tuple
        The number of vertices of each graph.

    Returns
    -------
    same : np.array
        A matrix with a one for each pair of vertices with the same label.

    """
    same = np.zeros(shape=shape)
    for label in set(x_vertices.keys()) & set(y_vertices.keys()):
        same += np.outer(x_vertices[label], y_vertices[label])
    return same
