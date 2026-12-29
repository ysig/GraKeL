"""The neighborhood hashing kernel as defined in :cite:`Hido2009ALG`."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import warnings

import numpy as np

from grakel.graph import Graph
from grakel.kernels import Kernel
from grakel.tools import sort_labels

from sklearn.utils import check_random_state
from sklearn.utils.validation import check_is_fitted

from collections import Counter
from collections.abc import Iterable


class NeighborhoodHash(Kernel):
    """Neighborhood hashing kernel as proposed in :cite:`Hido2009ALG`.

    Parameters
    ----------
    R : int, default=3
        The maximum number of neighborhood hash.

    nh_type : str, valid_types={"simple", "count_sensitive"}, default="simple"
        The existing neighborhood hash type as defined in :cite:`Hido2009ALG`.

    bits : int, default=64
        The number of bits of each hash. With too few of them, different neighborhoods
        have the same hash by chance, so the kernel values depend on `random_state`.

    random_state :  RandomState or int, default=None
        A random number generator instance or an int to initialize a RandomState as a seed.

    Attributes
    ----------
    NH_ : function
        The neighborhood hashing function.

    random_state_ : RandomState
        A RandomState object handling all randomness of the class.

    """

    def __init__(self,
                 n_jobs=None,
                 normalize=False,
                 verbose=False,
                 random_state=None,
                 R=3,
                 nh_type='simple',
                 bits=64):
        """Initialize a `neighborhood_hash` kernel."""
        super(NeighborhoodHash, self).__init__(n_jobs=n_jobs,
                                               normalize=normalize,
                                               verbose=verbose)

        self.random_state = random_state
        self.R = R
        self.nh_type = nh_type
        self.bits = bits
        self._initialized.update({"random_state": False, "R": False, "nh_type": False,
                                  "bits": False})

    def initialize(self):
        """Initialize all transformer arguments, needing initialization."""
        super(NeighborhoodHash, self).initialize()

        if not self._initialized["random_state"]:
            self.random_state_ = check_random_state(self.random_state)
            self._initialized["random_state"] = True

        if not self._initialized["R"]:
            if type(self.R) is not int or self.R <= 0:
                raise TypeError('R must be an intger bigger than zero')
            self._initialized["R"] = True

        if not self._initialized["nh_type"]:
            if self.nh_type == 'simple':
                self.NH_ = self.neighborhood_hash_simple
            elif self.nh_type == 'count_sensitive':
                self.NH_ = self.neighborhood_hash_count_sensitive
            else:
                raise TypeError('unrecognised neighborhood hashing type')
            self._initialized["nh_type"] = True

        if not self._initialized["bits"]:
            if type(self.bits) is not int or self.bits <= 0:
                raise TypeError('illegal number of bits for hashing')

            self._max_number = 1 << self.bits
            self._mask = self._max_number-1
            self._initialized["bits"] = True

    def parse_input(self, X):
        """Parse and check the given input for the neighborhood hash kernel.

        Parameters
        ----------
        X : iterable
            For the input to pass the test, we must have:
            Each element must be an iterable with at most three features and at
            least one. The first that is obligatory is a valid graph structure
            (adjacency matrix or edge_dictionary) while the second is
            node_labels and the third edge_labels (that fitting the given graph
            format).

        Returns
        -------
        out : list
            For each graph, a dictionary with the number of its vertices and a
            Counter of their labels, for all levels from 0 up to self.R-1.

        """
        if not isinstance(X, Iterable):
            raise TypeError('input must be an iterable\n')
        else:
            i = 0
            gs = list()
            labels_hash_set = set()
            for (idx, x) in enumerate(iter(X)):
                is_iter = isinstance(x, Iterable)
                if is_iter:
                    x = list(x)
                if is_iter and len(x) in [0, 1, 2, 3]:
                    if len(x) == 0:
                        warnings.warn('Ignoring empty element on index: '
                                      + str(idx))
                        continue
                    elif len(x) == 1:
                        warnings.warn(
                            'Ignoring empty element on index: '
                            + str(idx) + '\nLabels must be provided.')
                        continue
                    else:
                        x = Graph(x[0], x[1], {}, self._graph_format)
                elif type(x) is not Graph:
                    raise TypeError('each element of X must be either '
                                    'a graph object or a list with at '
                                    'least a graph like object and '
                                    'node labels dict \n')

                vertices = list(x.get_vertices(purpose="any"))
                labels = x.get_labels(purpose="any")
                neighbors = {n: x.neighbors(n, purpose="any") for n in vertices}

                # collect all the labels
                labels_hash_set |= set(labels.values())
                gs.append((vertices, labels, neighbors))
                i += 1

            if i == 0:
                raise ValueError('parsed input is empty')

            # Hash labels: in transform, those of fit keep their hash
            if self._method_calling in [1, 2]:
                self._labels_hash_dict = dict()
            self._hash_labels([label for label in sort_labels(labels_hash_set)
                               if label not in self._labels_hash_dict])

            # for all graphs
            out = list()
            for (vertices, labels, neighbors) in gs:
                new_labels = {v: self._labels_hash_dict[label]
                              for (v, label) in labels.items()}
                gr = {0: self.NH_((vertices, new_labels, neighbors))}
                for r in range(1, self.R):
                    gr[r] = self.NH_(gr[r-1])

                # save the number of vertices and the occurrences of each label, for all levels
                out.append({r: (len(vertices), Counter(gr[r][1].values())) for r in range(self.R)})

            return out

    def _hash_labels(self, labels):
        """Give new labels a random hash, that no other label has.

        Parameters
        ----------
        labels : list
            The labels that have no hash yet.

        Returns
        -------
        None.

        """
        if len(labels) == 0:
            return

        nl = list()
        if self.bits <= 24:
            # Choose from a list of all hashes, as in earlier versions
            unused = np.ones(self._max_number, dtype=bool)
            unused[list(self._labels_hash_dict.values())] = False
            unused = np.flatnonzero(unused)
            if len(labels) > len(unused):
                warnings.warn('There are more labels than hashes with ' +
                              str(self.bits) + ' bits, so some labels ' +
                              'will have the same one.')

            while len(nl) < len(labels):
                nl += self.random_state_.choice(unused,
                                                min(len(labels) - len(nl), len(unused)),
                                                replace=False).tolist()
                # If all of them are used, start again
                unused = np.arange(self._max_number)
        else:
            # This list would be too long, but then a random hash is hardly ever used already
            used = set(self._labels_hash_dict.values())
            while len(nl) < len(labels):
                label = int.from_bytes(self.random_state_.bytes((self.bits + 7)//8), 'little') & self._mask
                if label not in used:
                    used.add(label)
                    nl.append(label)

        self._labels_hash_dict.update(zip(labels, nl))

    def pairwise_operation(self, x, y):
        """Calculate a pairwise kernel between two elements.

        Parameters
        ----------
        x, y : dict
            Tuples of len=2, consisting of the number of vertices and a
            Counter of their labels, for all levels from 0 up to self.R-1.

        Returns
        -------
        kernel : number
            The kernel value.

        """
        k = sum(nh_compare_labels(x[r], y[r]) for r in range(self.R))
        return k / (1.0*self.R)

    def diagonal(self):
        """Calculate the kernel matrix diagonal of the fit/transfromed data.

        Parameters
        ----------
        None.

        Returns
        -------
        X_diag : np.array
            The diagonal of the kernel matrix between the fitted data.
            This consists of each element calculated with itself.

        Y_diag : np.array
            The diagonal of the kernel matrix, of the transform.
            This consists of each element calculated with itself.

        """
        # Check is fit had been called
        check_is_fitted(self, ['X'])
        # Output is always normalized
        X_diag = np.ones(len(self.X))
        if self._is_transformed:
            return X_diag, np.ones(len(self._Y))
        else:
            return X_diag

    def ROT(self, n, d):
        """`rot` operation for binary numbers.

        Parameters
        ----------
        n : int
            The value which will be rotated.

        d : int
            The number of rotations.

        Returns
        -------
        rot : int
            The result of a rot operation.

        """
        m = d % self.bits
        n &= self._mask

        if m > 0:
            return (n << m) & self._mask | \
                   (n >> (self.bits-m))
        else:
            return n

    def neighborhood_hash_simple(self, G):
        """(simple) neighborhood hashing as defined in :cite:`Hido2009ALG`.

        Parameters
        ----------
        G : tuple
            A tuple of three elements consisting of vertices,
            vertex label dictionary and edge dictionary.

        Returns
        -------
        vertices_labels_edges : tuple
            A tuple of vertices, new_labels-dictionary and edges.

        """
        vertices, labels, neighbors = G
        new_labels = dict()
        for u in vertices:
            label = self.ROT(labels[u], 1)
            for n in neighbors[u]:
                label ^= labels[n]
            new_labels[u] = label
        return (vertices, new_labels, neighbors)

    def neighborhood_hash_count_sensitive(self, G):
        """Count sensitive neighborhood hash as defined in :cite:`Hido2009ALG`.

        Parameters
        ----------
        G : tuple, len=3
           A tuple of three elements consisting of vertices,
           vertex label dictionary and edge dictionary.

        Returns
        -------
        vertices_labels_edges_noc : tuple
            A tuple of vertices, new_labels-dictionary and edges.

        """
        vertices, labels, neighbors = G
        new_labels = dict()
        for u in vertices:
            label = self.ROT(labels[u], 1)
            label ^= self.radix_sort_rot([labels[n] for n in neighbors[u]])
            new_labels[u] = label

        return (vertices, new_labels, neighbors)

    def radix_sort_rot(self, labels):
        """Combine the labels of the neighbors, depending on how often each of them occurs.

        In :cite:`Hido2009ALG` they are sorted to count them, for example by radix sort. This
        gives the same result, but takes longer with more bits.

        Parameters
        ----------
        labels : list
            The labels of the neighbors.

        Returns
        -------
        result : int
            The XOR of all different labels, each updated by its number of occurrences.

        """
        result = 0
        for (label, occ) in Counter(labels).items():
            result ^= self.ROT(label ^ occ, occ)
        return result


def nh_compare_labels(Gx, Gy):
    """Compare labels function as defined in :cite:`Hido2009ALG`.

    Parameters
    ----------
    G_{x,y} : tuple, len=2
        The number of vertices of each graph, and a Counter with the
        occurrences of each label.

    Returns
    -------
    kernel : Number
        The kernel value.

    """
    (nv_x, Lx), (nv_y, Ly) = Gx, Gy

    # count the labels that the two graphs have in common
    c = sum([min(occ, Ly[label]) for (label, occ) in Lx.items() if label in Ly])

    return c/float(nv_x+nv_y-c)
