.. _wasserstein_weisfeiler_lehman:

Wasserstein Weisfeiler–Lehman kernel
====================================

The Wasserstein Weisfeiler–Lehman (WWL) kernel compares the distributions of
node embeddings in two graphs. Each node carries mass :math:`1/|V|`, so the
graphs can have different numbers of nodes. The kernel applies a Laplacian
function to the Wasserstein-1 distance :math:`W_1` between the distributions:

.. math::

    k(G, G') = \exp\bigl(-\gamma W_1(G, G')\bigr).

``n_iter`` is the number of refinement steps. The initial node values are
included in the embedding, even when ``n_iter=0``.

* **Categorical labels (default).** Each step replaces a node's color with a
  color determined by its current color and the multiset of neighboring
  colors. The ground cost is the fraction of steps at which two nodes have
  different colors. The color classes are nested, so the exact transport
  distance is the average, over steps, of one minus the overlap of the two
  normalized color histograms. The Gram matrix is always positive semidefinite
  (Theorem 1 of the paper). A sparse adjacency matrix supplied in a graph
  tuple is processed without converting it to a dense matrix.
* **Continuous attributes (``with_attributes=True``).** Each step averages
  a node's current vector with the sum of its neighbors' vectors weighted
  by edge weights and divided by the number of neighbors. An isolated node
  has a zero neighbor contribution. WWL concatenates the vectors from all
  steps, uses Euclidean ground costs, and solves the exact transport problem
  using SciPy: a one-to-one assignment for graphs of the same size, or a
  linear program for different sizes. The linear program uses floating-point
  tolerances, so costs on very different scales can reduce accuracy. This mode
  can be costly for large graphs and is not guaranteed to give a positive
  semidefinite Gram matrix.

Supply node values as the second item of a GraKeL graph tuple or as a
``Graph`` object's node labels. Values must cover every node if supplied;
for unlabeled graphs, the node degrees are used. Continuous attributes must
be finite and have a common dimension across graphs. They are used in their
original units; apply any desired feature scaling consistently to training
and test data. Edge weights affect continuous propagation; zero entries
denote absent edges. Separate edge labels are ignored.

``gamma`` has to fit the scale of the distances. With labels, no distance is
larger than 1. With attributes, the distances grow with the scale of the
attributes, and if they are large, all values between different graphs are
close to zero. In the paper, attributes with several dimensions are normalized
first, unless they are coordinates, and ``gamma`` is selected between
:math:`10^{-4}` and :math:`10` by cross-validation.

.. doctest::

    >>> from grakel import WassersteinWeisfeilerLehman
    >>> train = [([[0]], {0: "red"}), ([[0]], {0: "blue"})]
    >>> kernel = WassersteinWeisfeilerLehman(n_iter=0)
    >>> kernel.fit_transform(train).round(3).tolist()
    [[1.0, 0.368], [0.368, 1.0]]
    >>> kernel.transform([([[0]], {0: "blue"})]).round(3).tolist()
    [[0.368, 1.0]]

The same kernel is available as ``GraphKernel(kernel="WWL")`` or under the
full name ``"wasserstein_weisfeiler_lehman"``. For continuous attributes use
``GraphKernel(kernel={"name": "WWL", "with_attributes": True})``.

See Togninalli et al., `Wasserstein Weisfeiler–Lehman Graph Kernels
<https://arxiv.org/abs/1906.01277>`_ (NeurIPS 2019), and the
`authors' reference implementation <https://github.com/BorgwardtLab/WWL>`_.

.. currentmodule:: grakel

.. autosummary::

   WassersteinWeisfeilerLehman

The paper and the program of its authors
----------------------------------------

* The paper: `Togninalli, Ghisu, Llinares-López, Rieck and Borgwardt (NeurIPS 2019) <https://arxiv.org/abs/1906.01277>`__, equations 4 to 10.
* The program: `wwl.py <https://github.com/BorgwardtLab/WWL/blob/master/src/wwl/wwl.py>`__
  in the `code of the authors <https://github.com/BorgwardtLab/WWL>`__.

They differ in one point, and the program also does something that the paper leaves to the user:

* **The last step.** The paper takes :math:`\exp(-\gamma W_1)` of each distance, and so does the authors' script for its experiments.
  The function :code:`wwl` of the program compares the rows of the distance matrix instead, which gives a different kernel. **GraKeL does what the paper says.**
* **Attributes.** The program always standardizes the attributes over all graphs. GraKeL uses them as they are, so scale them first if they need it.

.. versionadded:: 0.2.1
