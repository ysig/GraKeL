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
     corrected.** Do not compare them with those of earlier versions.
     :ref:`upgrading` shows for every change what was wrong, what the paper
     says, what the program of its authors does, where these two differ, and
     which one GraKeL follows, with links to both.

  .. note::

     **How GraKeL is developed from now on.** We expect more of the library to
     be optimized and maintained with AI. We will try to keep its quality as
     high as we can, measured by the papers and the existing literature. We
     will give less priority to readability than before, although the code
     should stay readable. Our aim is a library that is fast and close to the
     existing implementations.

  **New kernel**

  + :code:`WassersteinWeisfeilerLehman` (WWL), from
    `Togninalli et al. (2019) <https://arxiv.org/abs/1906.01277>`_. It compares
    the vertices of two graphs by optimal transport, for graphs with node
    labels or with node attributes: see
    :ref:`its page <wasserstein_weisfeiler_lehman>`. Contributed by
    `@SneachChea <https://github.com/SneachChea>`__
    (`#151 <https://github.com/ysig/GraKeL/pull/151>`_).

    The function :code:`wwl` of the authors' program differs from their paper in
    the last step. GraKeL follows the paper: see :ref:`the comparison
    <wasserstein_weisfeiler_lehman>`.

  **Corrected kernel values**

  + The kernel values of :code:`PyramidMatch` change:

    * The matches were added up once for every level of the pyramid, and not
      once in total. Found and fixed by
      `@Egbertjing <https://github.com/Egbertjing>`__
      (`#149 <https://github.com/ysig/GraKeL/pull/149>`_).
    * Graphs with one vertex more than the dimension :code:`d`, so 7 vertices
      by default, were embedded with the wrong eigenvectors: the most negative
      eigenvalue was dropped, and not the one that is smallest in magnitude.
    * Some values were different in every run (about 8% of them on MUTAG),
      because the eigenvectors depended on random numbers.
    * Rounding errors decided the cell of a vertex on the boundary of two
      cells. This is common in small graphs: for graphs with 5 or 6 vertices,
      most of the values change.
    * Graphs without edges, or without vertices, no longer fail.

    The paper and the program of its authors count the levels differently.
    GraKeL follows the program, as before: see :ref:`the comparison
    <pyramid_match>`.

  + The kernel values of :code:`OddSth` change. They now agree with the code of
    its authors, and no longer depend on the order of the graphs or of their
    vertices:

    * The weight of a tree was the number of times that it is found in the first
      graph that contains it. It is now :code:`lamda ** n` for a tree with n
      vertices. The decay factor :code:`lamda` is a new parameter. It is 1 by
      default, so all trees count the same.
    * Only the breadth first searches up to the maximum depth :code:`h` were
      used. The kernel also needs those that stop at every smaller depth,
      starting from 0.
    * Equal trees were taken for different ones if their edges were listed in
      another order, and different labels could be mixed up, such as :code:`1`
      and :code:`"1"`.
    * It is faster, needs far less memory for large graphs, and no longer fails
      in :code:`CoreFramework` with :code:`normalize=True`.

    **The paper and the program of its authors do not count in the same way.**
    GraKeL does what the program does: see :ref:`the comparison <odd_sth>`.

  + :code:`LovaszTheta` and :code:`SvmTheta` were checked against the original
    paper, `Johansson et al. (2014)
    <https://proceedings.mlr.press/v32/johansson14.html>`_, and the `code of the
    authors <https://github.com/oddrose/lovasz-theta-kernel>`_, and corrected,
    so **their kernel values change**. The default parameters stay the same.
    These were errors. Neither the paper nor the code of the authors has them,
    except for the tolerance of the cones:

    * :code:`LovaszTheta` used the complement of each graph.
    * The cones of :code:`LovaszTheta` were often not the smallest ones: their
      centers were wrong, and vectors could be outside by 0.1. The code of the
      authors has the same tolerance, although it describes its cones as the
      smallest.
    * :code:`LovaszTheta` ignored its :code:`base_kernel`. This function and the
      :code:`metric` of :code:`SvmTheta` now get the values of two subsets, so
      two numbers, as documented. Before, :code:`metric` got two arrays.
    * :code:`SvmTheta` did not solve the optimization problem of the paper: the
      values of the vertices added up to half their number in every graph.
    * With the default :code:`metric`, only the subsets of 2 vertices counted in
      :code:`SvmTheta`, and graphs with 12 vertices or more had no samples of
      these. All their kernel values were 0, for example for 172 of the 188
      graphs of MUTAG. Now all sizes in :code:`subsets_size_range` count, and
      the values are exact.
    * With another :code:`metric`, :code:`SvmTheta` draws the same number of
      subsets of every size. Before, large graphs had none of the smaller sizes.

    In two points, the code of the authors defines the kernel in another way
    than the paper. :code:`LovaszTheta` follows their code there, as before:

    * The value of a subset is the cosine :math:`t` of the angle of its cone.
      The paper has :math:`1/t^2`.
    * Sizes that have more subsets get more samples. The paper draws the same
      number of every size. What is left over now goes to the smallest sizes, as
      in the code of the authors, and not to the largest.

    Neither the paper nor the code mentions directed graphs. For these, the
    values of :code:`LovaszTheta` depended on how the vertices are numbered, and
    :code:`SvmTheta` never returned for some. The direction of edges is now
    ignored, which is a choice of GraKeL.

    Accuracies change as well. On MUTAG, with the default settings, that of
    :code:`LovaszTheta` rises from 68-74% to 81-83%, depending on the samples,
    and that of :code:`SvmTheta` drops from 75% to 72%. With the subsets of all
    sizes, as in the paper, :code:`SvmTheta` reaches 82%: this is
    :code:`subsets_size_range=(1, 28)` on MUTAG. The default is still 2 to 8.

    See :ref:`the comparison for LovaszTheta <lovasz_theta>` and :ref:`the one
    for SvmTheta <svm_theta>`.

  + The default method of :code:`RandomWalkLabeled` compared the two labels of
    an edge in the wrong order, so the values were wrong for graphs with more
    than one label (by up to 1.6% on MUTAG). For undirected graphs, they are
    now the same as with :code:`method_type="baseline"`.

  + The kernel values of :code:`RandomWalk` and :code:`RandomWalkLabeled`
    change for directed graphs, and in some cases also for undirected ones. The
    default parameters stay the same, and all changes come from these errors:

    * The methods of both kernels were only right for undirected graphs. With
      the default settings, the values of directed ones were wrong unless
      :code:`lamda` was small. With :code:`p` or
      :code:`kernel_type="exponential"`, nearly all values of
      :code:`RandomWalk` were wrong.
    * With :code:`p` or :code:`kernel_type="exponential"`, :code:`RandomWalk`
      was also wrong for undirected graphs whose adjacency matrix has repeated
      eigenvalues (35% of the values on MUTAG, by up to 3.8%).
    * The default method stopped after 20 steps, even if it was not done. This
      matters if :code:`lamda` is very close to the limit that the graphs allow.
      For paths with 50 to 150 vertices, the values were too small by up to
      0.13% at 99% of the limit, and by up to 15% at 99.9%. On MUTAG, the error
      was only about 1e-9. The `program of the authors
      <https://web.archive.org/web/20220929194452/https://ethz.ch/content/dam/ethz/special-interest/bsse/borgwardt-lab/Projects/GraphKernels/graph_kernels.zip>`__
      also stops after 20 steps. In the `paper
      <https://www.jmlr.org/papers/v11/vishwanathan10a.html>`__, the kernel is
      the full sum (equations 8 and 16), and GraKeL now follows the paper.
    * If :code:`lamda` was exactly at this limit, the values could be NaN. It is
      now lowered, as it is beyond the limit.
    * If :code:`fit` had to lower :code:`lamda`, the same object also used the
      lower value for all graphs that it was fitted to later.

    :code:`CoreFramework` and :code:`MultiscaleLaplacian` are only defined for
    undirected graphs. For directed ones, they now raise an error that says so.

    The program of the authors compares the labels in the wrong order too, and
    its method is only right for undirected graphs. GraKeL follows the paper:
    see :ref:`the comparison <random_walk>`.

  + :code:`GraphletSampling` now handles directed graphs correctly, so its
    kernel values change for them. The same graphlet was often taken for a
    different one, depending on how its vertices were numbered. With the
    default settings, it was also skipped unless one of its vertices could
    reach all the others. Results for undirected graphs do not change.

    The paper only treats undirected graphs, so GraKeL follows the literature on
    directed graphlets: see :ref:`the comparison <graphlet_sampling>`.

  + Vertices without edges now count in every kernel. If a graph is written as
    a set of edges, only its labels show these vertices, and most kernels
    ignored them. The kernel values of such graphs are now the same as for the
    adjacency matrix. They change in most kernels, but not in
    :code:`VertexHistogram`, :code:`EdgeHistogram`, :code:`ShortestPath`,
    :code:`ShortestPathAttr`, :code:`GraphletSampling` with its default
    settings, and :code:`WeisfeilerLehman` with one of these.

    * A label now always adds its vertex to the graph, so the labels of
      vertices that do not belong to it have to be left out.
    * In a dataset without node labels, :code:`fetch_dataset` returns these
      graphs as dictionaries from each node to its neighbors, because a set of
      edges would not show all the nodes.

  + SciPy sparse matrices gave wrong values in :code:`GraphHopper`,
    :code:`GraphletSampling`, :code:`MultiscaleLaplacian` and
    :code:`RandomWalkLabeled`, and could fail in :code:`HadamardCode`,
    :code:`Propagation`, :code:`RandomWalk` and :code:`SvmTheta`. They now give
    the same values as arrays.

  + :code:`WeisfeilerLehmanOptimalAssignment` with :code:`sparse=True` failed
    when it transformed fewer graphs than it was fitted on, and gave wrong
    values for as many or more.

  + A kernel no longer depends on the kernels that used the same :code:`Graph`
    objects before. After :code:`ShortestPath`, for example,
    :code:`WeisfeilerLehman` gave wrong values or failed, unless the vertices
    were named 0, 1, 2 and so on: :code:`Graph.get_edge_dictionary` returned
    positions instead of names if the graph also had an adjacency matrix.

  + :code:`CoreFramework` ignored the :code:`min_core` given to its
    constructor and always used all the cores. It now has an effect.

  **Datasets**

  + Several processes can now load the same dataset with :code:`fetch_dataset`
    at the same time. Before, they deleted each other's files, and could read
    a download that was not complete yet. A download that stops early is no
    longer kept either, and the working directory no longer changes.

  + :code:`fetch_dataset` can now load all of its datasets:

    * :code:`IMDB-MULTI` and :code:`FIRSTMM_DB` could not be downloaded,
      because their links were wrong.
    * :code:`Cuneiform` could not be read with the default options. Its nodes
      have two labels, a vertex type and a glyph type. Together they count as
      one label: :code:`3 * vertex type + glyph type`.
    * :code:`FINGERPRINT` could not be read at all. It is now called
      :code:`Fingerprint`, like its files, and does not contain the 651 graphs
      without nodes.
    * Large datasets, such as :code:`COLLAB`, need about half the memory.

  **Other corrections**

  + :code:`set_params` now returns the kernel, as in scikit-learn, and changes
    apply to a fitted kernel as they do to a new one. Before, a new :code:`M`
    was ignored by :code:`Propagation`, and :code:`RandomWalk` and
    :code:`SubgraphMatching` could fail after a change.

  + These no longer fail: vertices without edges in :code:`GraphHopper`, graphs
    without edges in :code:`LovaszTheta` and in the kernels that need edge
    labels, graphs with one vertex in :code:`SvmTheta`, :code:`Graph` objects
    in :code:`HadamardCode`, and :code:`from grakel.kernels import *`.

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
