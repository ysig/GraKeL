"""A file having general functions and classes usefull insid `grakel`."""

import sys
import operator
import collections

import numpy as np

from collections.abc import Hashable
from itertools import combinations
from math import comb


class priority_dict(dict, object):
    """A priority dictionary.

    This implementation of priority dictionaries using binary heaps
    was implemented by David Eppstein, UC Irvine, 8 Mar 2002
    and was found at:
    http://code.activestate.com/recipes/117228-priority-dictionary/
    """

    def __init__(self):
        """Initialize a priority heap object."""
        self.__heap = []
        dict.__init__(self)

    def smallest(self):
        """Find smallest item after removing deleted items from heap."""
        if len(self) == 0:
            raise IndexError("smallest of empty priorityDictionary")
        heap = self.__heap
        while heap[0][1] not in self or self[heap[0][1]] != heap[0][0]:
            lastItem = heap.pop()
            insertionPoint = 0
            while 1:
                smallChild = 2*insertionPoint+1
                if smallChild+1 < len(heap) and \
                        heap[smallChild] > heap[smallChild+1]:
                    smallChild += 1
                if smallChild >= len(heap) or lastItem <= heap[smallChild]:
                    heap[insertionPoint] = lastItem
                    break
                heap[insertionPoint] = heap[smallChild]
                insertionPoint = smallChild
        return heap[0][1]

    def __iter__(self):
        """Create destructive sorted iterator of priorityDictionary."""
        def iterfn():
            while len(self) > 0:
                x = self.smallest()
                yield x
                del self[x]
        return iterfn()

    def __setitem__(self, key, val):
        """`__setitem__` default method for primary heap.

        Change value stored in dictionary and add corresponding
        pair to heap.  Rebuilds the heap if the number of deleted items grows
        too large, to avoid memory leakage.
        """
        dict.__setitem__(self, key, val)
        heap = self.__heap
        if len(heap) > 2 * len(self):
            self.__heap = [(v, k) for k, v in self.items()]
            self.__heap.sort()  # builtin sort likely faster than O(n) heapify
        else:
            newPair = (val, key)
            insertionPoint = len(heap)
            heap.append(None)
            while insertionPoint > 0 and \
                    newPair < heap[(insertionPoint-1)//2]:
                heap[insertionPoint] = heap[(insertionPoint-1)//2]
                insertionPoint = (insertionPoint-1)//2
            heap[insertionPoint] = newPair

    def setdefault(self, key, val):
        """Reimplement setdefault to call our customized __setitem__."""
        if key not in self:
            self[key] = val
        return self[key]


def nested_dict_add(dictionary, value, *keys):
    """Nested adding in a dictionary.

    Parameters
    ----------
        dictionary : dict
            The dictionary that is going to be parsed.

        value : object
            The value that is going to be added.

        keys : list(hashable)
            A list of keys.
    Returns
    -------
    None.

    """
    address = dictionary
    for k in keys[:-1]:
        if(k not in address):
            address[k] = dict()
        address = address[k]
    address[keys[-1]] = value


def nested_dict_get(dictionary, *keys, **kargs):
    """Get an item from a nested dictionary.

    Checks if an item exists in a nested level by keys in a dictionary and if
    yes returns it. Otherwise return default.

    Parameters
    ----------
        dictionary : dict
            The dictionary that is going to be parsed.

        keys : list(hashable)
            A list of keys.

        default : object, default=None
            The value to return, if the element is not found.

    Returns
    -------
        dict_elem : object
            Returns either the dictionary element or the value in default.

    """
    if len(kargs) == 1 and "default":
        default = kargs["default"]
    elif len(kargs) == 0:
        default = None
    else:
        raise TypeError('optional argument can only be "default"')

    element = dictionary
    for k in keys:
        if (k in element):
            element = element[k]
        else:
            return default
    return element


def inv_dict(d):
    """Calculate the inverse dictionary.

    Parameters
    ----------
        d: dict
            A `surjective` dictionary.

    Returns
    -------
        inv_dict : dict
            The inverse dictionary.

    """
    inv = dict()
    if bool(d):
        for a in d.keys():
            k = d[a]
            if type(k) is list:
                k = tuple(k)
            elif type(k) is set:
                k = frozenset(k)
            else:
                if not isinstance(k, Hashable):
                    raise ValueError('in order to calculate inverse \
                          dictionary, values must be hashable')
            if k not in inv:
                inv[k] = list()
            inv[k].append(a)
        # returns a dictionary of lists
    return inv


def sort_labels(labels):
    """Sort a set of labels, because the order of a set can change from run to run.

    Parameters
    ----------
    labels : set
        A set of labels, that can have different types.

    Returns
    -------
    labels : list
        The sorted labels.

    """
    try:
        return sorted(labels)
    except TypeError:
        # Labels of different types cannot be compared
        return sorted(labels, key=lambda label: (str(type(label)), str(label)))


ops = {
    '>': operator.gt,
    '<': operator.lt,
    '>=': operator.ge,
    '<=': operator.le,
    '==': operator.eq
    }


def matrix_to_dict(matrix, op='==', const_value=0, allow_diagonal=False):
    """Matrix to dictionary transformation based on constraints.

    Parameters
    ----------
        matrix : np.array
            A square to be transformed matrix.
        op : str
            An operator applied as a constraint.
        const_value : object
            The value to be compared with.
        allow_diagonal: bool
            Allows matrix diagonal to be added at input.

    Returns
    -------
        produced_dict : dict
            The produced matrix dictionary.

    """
    if op not in ['>', '<', '>=', '<=', '==']:
        raise ValueError('unsupported operator')

    opr = ops[op]

    s = matrix.shape[0]
    dictionary = dict()
    for i in range(0, s):
        line = matrix[i, :]
        if not allow_diagonal:
            np.delete(line, i)
        w = np.where(opr(line, const_value))
        dictionary[i] = list(w[0])
    return dictionary


def distribute_samples(n, subsets_size_range, n_samples):
    """Distribute samples in a given range.

    A function that is used in order to distribute the amount of samples that
    will be drawn from a range of subset's sizes, from an original set of
    given size. Sizes that have more subsets get more samples, as in
    `mec_kernel.m` of the authors of Johansson et al. (2014).

    Parameters
    ----------
        n : int
            The set size.

        subsets_size_range : tuple
            A touple having the min and the max subset size.

        n_samples : int
            The number of samples.

    Returns
    ------
        samples_on_subsets : dict
            Returns a dictionary of samples, for each subset.

    """
    # Check input
    min_ss, max_ss = subsets_size_range[0], subsets_size_range[1]

    # Distribute samples to subset groups
    maxd = min(max_ss, n)
    if maxd < min_ss:
        # no subset is that small
        return dict()

    # Sizes below the range take part in this as well, but their samples are not drawn
    w = np.array([comb(n, k) for k in range(1, maxd+1)], dtype=float)
    w = w / np.sum(w)

    smpls = np.floor(w * n_samples).astype(int)

    # What is left over goes to the smallest sizes
    for r in range(int(n_samples - np.sum(smpls))):
        smpls[r % maxd] += 1

    return {k: smpls[k-1] for k in range(min_ss, maxd+1) if smpls[k-1] > 0}


def sample_subsets(n, subsets_size_range, n_samples, random_state):
    """Sample subsets of {0, ..., n-1} of every size in a given range.

    Parameters
    ----------
        n : int
            The set size.

        subsets_size_range : tuple
            A tuple having the min and the max subset size.

        n_samples : int
            The number of samples, for all sizes together.

        random_state : RandomState
            The random number generator that draws the subsets.

    Returns
    -------
        subsets : list
            For each size in the range, an array with one subset in each row.
            It has all the subsets of this size, once, if these are not more
            than its samples.

    """
    min_ss, max_ss = subsets_size_range[0], subsets_size_range[1]

    # Subsets that are larger than the set do not exist
    smpls = np.zeros(max_ss-min_ss+1, dtype=int)
    n_sizes = min(max_ss, n)-min_ss+1
    if n_sizes > 0:
        # All other sizes get the same number of samples. What is left over
        # goes to the smallest sizes, because most sets have these.
        smpls[:n_sizes] = n_samples//n_sizes
        smpls[:n_samples % n_sizes] += 1

    subsets = list()
    for (i, size) in enumerate(range(min_ss, max_ss+1)):
        if comb(n, size) <= smpls[i]:
            drawn = list(combinations(range(n), size))
        else:
            drawn = [random_state.choice(n, size, replace=False) for _ in range(smpls[i])]
        subsets.append(np.array(drawn, dtype=int).reshape(len(drawn), size))
    return subsets


def compare_samples(x, y, base_kernel):
    """Compare the samples of two graphs, as in (5) of Johansson et al. (2014).

    Parameters
    ----------
        x, y : list
            The values of the sampled subsets of each graph: an array for each
            size, in the same order.

        base_kernel : function (number, number -> number)
            Compares the values of two subsets.

    Returns
    -------
        kernel : number
            The mean of the base kernel over all pairs of subsets of the same
            size, added up over the sizes that both graphs have.

    """
    base_kernel = np.vectorize(base_kernel, otypes=[float])
    kernel = .0
    for (a, b) in zip(x, y):
        if len(a) > 0 and len(b) > 0:
            # each value of the first graph with each one of the second
            kernel += np.mean(base_kernel(a[:, np.newaxis], b))
    return kernel


def one_class_svm(K):
    """Find the a >= 0 that maximizes 2*sum(a) - a'Ka, as in (8) of Johansson et al. (2014).

    At the maximum, a has two properties: Ka is 1 where a is positive, and at
    least 1 where a is 0. Starting from a guess of which elements are positive,
    this moves all elements that violate one of them to the other side and
    solves again, usually less than 10 times. This is the block principal
    pivoting of Portugal, Judice and Vicente (1994), "A comparison of block
    pivoting and interior-point algorithms for linear least squares problems
    with nonnegative variables", Mathematics of Computation 63, 625-643.

    Both theta kernels use this, but for different problems. In `SvmTheta`, K
    has a row for each vertex of the graph. In `LovaszTheta`, it has the inner
    products of a few vectors, and the maximum gives the smallest cone around
    them.

    Parameters
    ----------
        K : np.array, ndim=2
            A symmetric and positive definite matrix.

    Returns
    -------
        a : np.array, ndim=1
            The maximizer. The maximum is its sum.

    """
    n = K.shape[0]
    ones = np.ones(shape=(n,))
    tolerance = 1e-9

    # Guess that all elements are positive
    positive = ones.astype(bool)
    fewest = n + 1
    while True:
        # Ka is 1 where a is positive
        idx = np.flatnonzero(positive)
        a = np.zeros(shape=(n,))
        a[idx] = np.linalg.solve(K[idx[:, np.newaxis], idx], ones[idx])

        # Find the elements that violate one of the properties
        wrong = np.where(positive, a < -tolerance, K.dot(a) < 1 - tolerance)
        n_wrong = np.count_nonzero(wrong)
        if n_wrong == 0:
            return np.maximum(a, 0)

        if n_wrong < fewest:
            fewest = n_wrong
            tries = 3
        elif tries > 0:
            tries -= 1
        else:
            # Without progress, move only the last one: this cannot go in circles
            wrong[:np.flatnonzero(wrong)[-1]] = False
        positive = np.logical_xor(positive, wrong)

        # Rounding errors must not keep this going forever
        tolerance *= 1.01
