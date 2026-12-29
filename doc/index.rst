.. grakel documentation master file, created by
   sphinx-quickstart on Mon Jan 18 14:44:12 2016.

========
Overview
========

*GraKeL* is a Python package which provides implementations of several graph kernels, a family of powerful methods which allow kernel-based learning approaches such as SVMs to work directly on graphs.

.. toctree::
   :maxdepth: 2

   documentation

==========
What's New
==========

- Version **0.2.1**

  .. important::

     **Many kernel values change in this version, because errors were
     corrected.** Do not compare them with those of earlier versions. The
     default parameters stay the same, except for :code:`bits` in
     :code:`NeighborhoodHash`. :ref:`upgrading` explains every error, with links
     to the papers and to the programs of their authors. We compared every
     kernel with its definition in the literature.

  .. note::

     **How GraKeL is developed from now on.** We expect more of the library to
     be optimized and maintained with AI. We will try to keep its quality as
     high as we can, measured by the papers and the existing literature. We
     will give less priority to readability than before, although the code
     should stay readable. Our aim is a library that is fast and close to the
     existing implementations.

  **New kernel**

  + :code:`WassersteinWeisfeilerLehman` (WWL) compares the vertices of two
    graphs by optimal transport, for graphs with node labels or attributes: see
    :ref:`its page <wasserstein_weisfeiler_lehman>`. Contributed by
    `@SneachChea <https://github.com/SneachChea>`__
    (`#151 <https://github.com/ysig/GraKeL/pull/151>`_).

  **Kernels for which all or many values change**

  + :code:`PyramidMatch` added up the matches several times, found and fixed by
    `@Egbertjing <https://github.com/Egbertjing>`__
    (`#149 <https://github.com/ysig/GraKeL/pull/149>`_). Some values were also
    different in every run.
  + :code:`OddSth` did not count many of the trees, and its values depended on
    the order of the graphs. With the new parameter :code:`lamda`, large trees
    can count less. It is 1 by default, so all trees count the same.
  + :code:`LovaszTheta` used the complement of each graph, its cones were often
    not the smallest ones, and it ignored its :code:`base_kernel`.
  + :code:`SvmTheta` did not solve the optimization problem of its paper. By
    default, all values were 0 for graphs with 12 or more vertices.
  + :code:`NeighborhoodSubgraphPairwiseDistance` gave other values if the
    vertices were numbered differently, and a radius or a distance of 3 or more
    was too large.
  + :code:`MultiscaleLaplacian` missed a factor of 1/2 in its formula, so its
    normalized values were wrong too.
  + :code:`NeighborhoodHash` had only 256 hashes for thousands of different
    neighborhoods, so many values depended on chance. The default of
    :code:`bits` is now 64 instead of 8, and every :code:`random_state` gives the
    same values. With :code:`bits=8`, they are as before.

  **Kernels whose values change in some cases**

  + :code:`RandomWalkLabeled`: graphs with more than one label. The two labels
    of an edge were compared in the wrong order.
  + :code:`RandomWalk` and :code:`RandomWalkLabeled`: directed graphs, a
    :code:`lamda` very close to its limit, and a second :code:`fit`.
    :code:`RandomWalk` also with :code:`p` or
    :code:`kernel_type="exponential"`.
  + :code:`GraphletSampling`: directed graphs. The same graphlet was often taken
    for a different one.
  + :code:`HadamardCode`, :code:`NeighborhoodHash` and :code:`Propagation`:
    :code:`transform`, for graphs with node labels that :code:`fit` has not
    seen. :code:`HadamardCode` could return only zeros.
  + :code:`NeighborhoodHash` and :code:`Propagation`: graphs with text as labels.
    The values were different in every run, even with a fixed
    :code:`random_state`.
  + Most kernels: graphs that are given as a set of edges, and have vertices
    without edges. These vertices were ignored, and now count.
  + :code:`GraphHopper`, :code:`GraphletSampling` and
    :code:`RandomWalkLabeled`: SciPy sparse matrices.
  + :code:`WeisfeilerLehmanOptimalAssignment`: :code:`transform` with
    :code:`sparse=True`.
  + :code:`CoreFramework`: :code:`min_core`, which was ignored.
  + :code:`GraphHopper`: some values were NaN with :code:`kernel_type="bridge"`.
  + Kernels that get the same :code:`Graph` objects as another kernel before
    them, for example :code:`WeisfeilerLehman` after :code:`ShortestPath`.

  **Where a paper and the program of its authors differ**

  + Like the program: :code:`PyramidMatch`, :code:`OddSth` and
    :code:`LovaszTheta`.
  + Like the paper: :code:`RandomWalk`, :code:`RandomWalkLabeled`,
    :code:`NeighborhoodSubgraphPairwiseDistance`, :code:`MultiscaleLaplacian`
    and :code:`WassersteinWeisfeilerLehman`.

  :ref:`upgrading` shows every difference.

  **Speed**

  + On MUTAG, :code:`LovaszTheta` is more than 10 times as fast as before,
    :code:`OddSth` and :code:`SvmTheta` are about 3 times as fast,
    :code:`PyramidMatch` and :code:`MultiscaleLaplacian` almost twice as fast,
    and :code:`NeighborhoodHash` 1.5 to 2 times as fast. The other kernels take
    about the same time as before, or less.

  **Datasets**

  + :code:`fetch_dataset` can now load all of its datasets. Before,
    :code:`IMDB-MULTI`, :code:`FIRSTMM_DB`, :code:`Cuneiform` and
    :code:`FINGERPRINT` failed. The last one is now called :code:`Fingerprint`.
  + Several processes can now load the same dataset at the same time.

  **Other corrections**

  + :code:`CoreFramework` and :code:`MultiscaleLaplacian` are only defined for
    undirected graphs, and now raise an error for directed ones.
  + :code:`set_params` returns the kernel, as in scikit-learn, and every change
    takes effect.
  + :code:`GraphKernel` passes its :code:`random_state` on to
    :code:`NeighborhoodHash`, as it does for the other kernels.
  + :code:`GraphHopper` can use your own function to compare vertices, for
    example by labels and attributes together: see :ref:`the example
    <graph_hopper>` (`#118 <https://github.com/ysig/GraKeL/issues/118>`_).
    Before, this always failed.
  + Several kernels no longer fail for graphs without edges, or with only one
    vertex. :code:`from grakel.kernels import *` no longer fails either.
  + All kernels accept the sparse arrays of SciPy, and not only its sparse
    matrices.
  + :code:`normalize=True` no longer fails in :code:`CoreFramework` with its
    default base kernel, and in some other cases.
  + Before :code:`fit`, all kernels raise the :code:`NotFittedError` of
    scikit-learn.

- Version **0.1.12**

  .. note::

     Python support is now **3.10 to 3.14**: wheels are built for 3.13 and
     3.14 as well, and Python 3.9 is dropped. On 3.9, pip keeps installing
     0.1.11. Building from source needs Cython 3.2 or newer.

  + A fixed-corpus numerical regression suite under :code:`tests/regression/`
    freezes the kernel matrices of seven kernels, captured from GraKeL 0.1.10
    (for :code:`GraphletSampling`, after the fixes below).
    :code:`RandomWalk` and :code:`RandomWalkLabeled` are deliberately absent:
    their behaviour differs between versions, so no single reference matrix
    represents them. In 0.1.10 the initialisation of :code:`self.mu_` in the
    random walk kernel was fixed (`#71
    <https://github.com/ysig/GraKeL/issues/71>`_), where
    :code:`RandomWalkLabeled` had returned an all ones matrix (`#96
    <https://github.com/ysig/GraKeL/issues/96>`_), so 0.1.10 no longer behaves
    like 0.1.8; in 0.1.11 the geometric :code:`RandomWalk` kernel keeps its
    series convergent: the decay factor is checked against the spectral
    radius of the graphs it is given and lowered, with a warning, when it
    would diverge. Previously this produced negative self similarities and
    NaNs once normalized.
  + :code:`networkx_from_graph` converts a :code:`grakel.Graph` back into a
    NetworkX graph, completing the round trip with
    :code:`graph_from_networkx`. NetworkX is now an optional dependency,
    installable with :code:`pip install grakel[networkx]`, and support is
    pinned to NetworkX >= 3.0.
  + Fixed a label-conversion bug in :code:`Graph` that silently dropped edge
    labels when converting an adjacency-format graph with edge-only labels to
    the dictionary format.
  + Refitting an estimator no longer reuses state from its previous fit
    (`#138 <https://github.com/ysig/GraKeL/pull/138>`_). With
    :code:`normalize=True`, :code:`transform` after a second :code:`fit`
    normalized against the diagonal of the first training set: a shape error
    when the two training sets differ in size, and silently wrong values when
    they have the same size. :code:`ShortestPath`, :code:`GraphletSampling`
    and :code:`NeighborhoodSubgraphPairwiseDistance` carried their own
    feature caches across a refit in the same way, and :code:`OddSth` crashed
    in a normalized :code:`transform` that followed :code:`fit` rather than
    :code:`fit_transform`.
  + :code:`RandomWalk` with the default :code:`method_type="fast"` no longer
    fails for the exponential kernel or for a finite :code:`p` (`#140
    <https://github.com/ysig/GraKeL/pull/140>`_). It returned a 1x1 array
    instead of a number, which recent numpy refuses to store in the kernel
    matrix (:code:`ValueError: setting an array element with a sequence`).
  + :code:`GraphletSampling` was checked against the original paper,
    `Shervashidze et al. (2009)
    <https://proceedings.mlr.press/v5/shervashidze09a.html>`_, and corrected,
    so **its kernel values change**:

    * Graphlets were counted wrongly. Every graphlet type already seen in an
      earlier graph was counted once too often, and with the default
      :code:`sampling=None` some connected subgraphs were skipped, depending
      on how the vertices were numbered. Both errors were spotted by
      `@Egbertjing <https://github.com/Egbertjing>`__, who also fixed the
      first one (`#143 <https://github.com/ysig/GraKeL/pull/143>`_). Accuracies
      can change as well: on MUTAG, with normalized kernels and :code:`k=4`,
      the errors had raised the accuracy from 67% to 76%, where the paper
      reports 69%.
    * With :code:`epsilon` and :code:`delta`, it drew 2 to 5 times fewer
      samples than the bound in the paper requires for :code:`k` up to 5, and
      fewer still for larger :code:`k`. It now draws as many as required, which
      is slower by the same factor. Set :code:`n_samples` to choose the number
      yourself.
    * The new option :code:`connected_only=False` counts all graphlets of size
      :code:`k`, as in the paper, and not only the connected ones. The default
      still counts only the connected ones.
    * With :code:`sampling=None`, a fitted kernel can now be pickled. Changing
      :code:`k` with :code:`set_params` after a fit is no longer ignored.

  + The test suite moved from :code:`grakel/tests` to :code:`tests/` at the
    root of the repository, so it no longer ships inside the package.

- Version **0.1.11**

  .. note::

     From this release onwards **GraKeL is Python 3 only**. The last release
     that carried any Python 2 support was 0.1.10; if you are still on Python
     2, pin ``grakel<=0.1.10``. Supported versions are 3.9 to 3.12.

  + The Python 2 compatibility layer is gone: :code:`six` and :code:`future`
    are no longer dependencies, the :code:`__future__` imports and the
    :code:`six.moves` shims have been replaced by their standard library
    equivalents, and the Python 2 C-API wrapper for BLISS has been removed
    along with it. No behaviour changes beyond the fix below.
  + Fixed a latent error in :code:`priority_dict.smallest`, which used the
    Python 2 :code:`raise(IndexError, ...)` form. On Python 3 that raises
    :code:`TypeError: exceptions must derive from BaseException` instead of
    the intended :code:`IndexError`. The path is reached through the Dijkstra
    and shortest-path kernels on an empty queue.
  + :code:`setup.py` no longer imports :code:`distutils`, which was dropped
    from the standard library in 3.12.
  + Python support is now **3.9 to 3.12**; wheels are built for all of them on
    Linux, macOS and Windows. Python 2 is gone from CI, the docs and the conda
    recipe.
  + Dependency minimums raised to the first versions supporting 3.9: numpy
    1.19, scikit-learn 0.24, Cython 0.29.21 and scipy 1.12. **scipy** is now a
    declared dependency rather than one picked up transitively.
  + Fixes for modern numpy and scipy, which the kernels had stopped working
    against: big-endian sparse dtypes in :code:`VertexHistogram`, the removed
    :code:`eigvals` keyword in :code:`SvmTheta` and :code:`LovaszTheta`, and
    scalar extraction under numpy 2 in :code:`SubgraphMatching`.
  + :code:`WeisfeilerLehman` no longer fails on a node with no outgoing edges
    (`#119 <https://github.com/ysig/GraKeL/issues/119>`_). Note that it
    relabels from outgoing edges, so on directed graphs incoming edges do not
    take part.
  + :code:`NeighborhoodSubgraphPairwiseDistance` can be used as a base kernel
    of a framework again (`#120
    <https://github.com/ysig/GraKeL/issues/120>`_): its :code:`diagonal()`
    returned a scalar where one value per graph was expected.
  + Printing a :code:`Graph` works again (`#102
    <https://github.com/ysig/GraKeL/issues/102>`_).
  + The geometric :code:`RandomWalk` kernel keeps its series convergent: the
    decay factor is checked against the spectral radius of the graphs it is
    given and lowered, with a warning, when it would diverge. Previously this
    produced negative self similarities and NaNs once normalized.
  + :code:`GraphHopper` says when it has been handed discrete labels instead of
    continuous node attributes (`#106
    <https://github.com/ysig/GraKeL/issues/106>`_), rather than failing with a
    shape mismatch.
  + Tooling: the project builds with **uv**, CI runs on github actions with the
    docs built and published from there, and the release is a single manual
    workflow. CircleCI is gone.

- Version **0.1.10**

  + Fixes for a batch of reported bugs: :code:`EdgeHistogram` errors (`#97
    <https://github.com/ysig/GraKeL/issues/97>`_), one against many comparison
    with :code:`WeisfeilerLehman.transform` (`#95
    <https://github.com/ysig/GraKeL/issues/95>`_),
    :code:`RandomWalkLabeled` returning an all ones matrix (`#96
    <https://github.com/ysig/GraKeL/issues/96>`_),
    :code:`NeighborhoodSubgraphPairwiseDistance` diagonals below one (`#94
    <https://github.com/ysig/GraKeL/issues/94>`_), missing arguments on
    :code:`fit_transform` (`#75
    <https://github.com/ysig/GraKeL/issues/75>`_) and the initialisation of
    :code:`self.mu_` in the random walk kernel (`#71
    <https://github.com/ysig/GraKeL/issues/71>`_).
  + :code:`Graph.copy()` and a :code:`__repr__` for graphs (`#90
    <https://github.com/ysig/GraKeL/issues/90>`_).
  + Newer python and **cvxopt** versions; cp312 wheels were not yet buildable
    at the time of this release.

- Version **0.1.9**

  + Wheels are built and published from CI for every supported python, with
    win32 dropped following scipy, and musllinux skipped.
  + :code:`LovaszTheta` warns on windows, where the underlying solver is
    unreliable.

- Version **0.1a8**

  + Added a new kernel:
    `Weisfeiler-Lehman-Optimal-Assignment
    <https://ysig.github.io/GraKeL/0.1a8/kernels/weisfeiler_lehman_optimal_assignment.html>`_.
  + Removed :code:`MultiScaleLaplacian` as being really slow, and renamed
    :code:`MultiScaleLaplacianFast` to :code:`MultiScaleLaplacian`.
  + Fixed minor issues carried over from 0.1a7 (joblib deprecation, skbunch and
    the like).

- Version **0.1a7**

  + Detailed installation instructions for the c++ extensions on windows.
  + Renamed the :code:`base_kernel` argument of the frameworks to
    :code:`base_graph_kernel`, to disambiguate it from the vectorial kernels.
  + Faster floyd-warshall calculation in :code:`graph.py`.
  + Large update throughout the documentation.

- Version **0.1a6**

  + More scikit-learn compatibility: kernels can be initialised by name and
    alias on :code:`GraphKernel`, fitting and instantiation work from the
    default parameters, the random number generator is standardised on
    :code:`check_random_state` so :code:`random_seed` arguments are now
    :code:`random_state`, and the docstrings carry doctests.
  + More detailed output when a kernel is unsupported.
  + More detailed licensing information covering **cvxopt** and **BLISS**.
  + Bugfix in the (count sensitive) neighborhood hash kernel.
  + Sparse input support for :code:`VertexHistogram` and :code:`EdgeHistogram`.

- Version **0.1a5**

  + Various bugfixes in the kernel implementations.
  + Added :code:`utils` functions for external operations: converting existing
    *graph formats* (csv, pandas, networkx) to the grakel native one, *k-fold
    cross validation* with an SVM, and a *kernel matrix transformer* for
    manipulating precomputed kernel matrices in a :code:`Transformer` fashion.
  + **Conda** compatibility: visit `anaconda.org/ysig/grakel-dev
    <https://anaconda.org/ysig/grakel-dev>`_.

==========
Benchmarks
==========

To demonstrate the efficiency of the algorithms implemented in *GraKeL*, we present a comparison of the running times of the implementations of some graph kernels from *GraKeL* and from other packages. We also compare the running times of the different kernels to each other.

.. toctree::
   :maxdepth: 2

   benchmarks

=================
Package Reference
=================

A collection of all classes and functions important for the use and understanding of the *GraKeL* package.

.. toctree::
   :maxdepth: 2

   api
   classes
   auto_examples/index
   tutorials


================
Acknowledgements
================

We would like to thank `@Egbertjing <https://github.com/Egbertjing>`__ for spotting the errors in the graphlet counts of :code:`GraphletSampling`, and for contributing a fix.

We would like to thank `@SneachChea <https://github.com/SneachChea>`_ for a round of tooling, CI, and docs modernization.

We would like to thank `@eddiebergman <https://github.com/eddiebergman>`_ for modernizing our CI and extending our python support.

==================
Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
