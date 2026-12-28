.. _upgrading:

==================
Upgrading to 0.2.1
==================

Several kernels returned wrong values in version 0.1.12 and in earlier ones. Version 0.2.1 corrects them, so **the same code can give other results than before**.

* **Compute the values again** if you use a kernel from the first table, and choose the parameters of your model again too, for example the :code:`C` of an SVM.
* **Do not mix** values from 0.2.1 with those from earlier versions.
* **Published results** with one of these kernels can change. The errors in :code:`PyramidMatch`, :code:`OddSth`, :code:`LovaszTheta` and :code:`SvmTheta` are in every version on PyPI since 2020.
* **To repeat an old experiment exactly**, install the version that you used then, for example with :code:`pip install grakel==0.1.12`.

All default parameters are as before. The values only change because errors were corrected.

Which values change
===================

.. list-table::
   :header-rows: 1
   :widths: 26 30 44

   * - Kernel
     - Which values change
     - What was wrong
   * - :ref:`PyramidMatch <pyramid_match>`
     - All
     - The matches were added up several times. Some values also changed from run to run, or with the numbering of the vertices.
   * - :ref:`OddSth <odd_sth>`
     - All
     - Many trees were not counted, and the values depended on the order of the graphs.
   * - :ref:`LovaszTheta <lovasz_theta>`
     - All
     - It used the complement of each graph, so a complete graph got the value of a graph without edges. The centers of its cones were wrong, and the :code:`base_kernel` was ignored.
   * - :ref:`SvmTheta <svm_theta>`
     - All
     - It did not solve the optimization problem of the paper. With the default settings, all values were 0 for graphs with 12 or more vertices.
   * - :ref:`RandomWalkLabeled <random_walk>`
     - Graphs with more than one label, and directed graphs. For all others, only with a :code:`lamda` very close to its limit, or after a second :code:`fit`
     - It compared the two labels of an edge in the wrong order, and its method was only right for undirected graphs. Close to the limit, it stopped too early. A second :code:`fit` could use the :code:`lamda` that an earlier one had lowered.
   * - :ref:`RandomWalk <random_walk>`
     - Directed graphs. For undirected ones, only with :code:`p`, with :code:`kernel_type="exponential"`, with a :code:`lamda` very close to its limit, or after a second :code:`fit`
     - Its methods were only right for undirected graphs, and not even for all of these. Close to the limit, it stopped too early. A second :code:`fit` could use the :code:`lamda` that an earlier one had lowered.
   * - :ref:`GraphletSampling <graphlet_sampling>`
     - Directed graphs
     - The same graphlet was often taken for a different one.
   * - :ref:`WeisfeilerLehmanOptimalAssignment <weisfeiler_lehman_optimal_assignment>`
     - Those of :code:`transform` with :code:`sparse=True`
     - It mixed up the number of the new graphs with that of the fitted ones.
   * - :ref:`CoreFramework <core_framework>`
     - Those with :code:`min_core`
     - This parameter was ignored, so all cores were used.
   * - Most other kernels
     - Graphs that are given as a set of edges, and have vertices without edges
     - These vertices were ignored. If the same graph was given as an adjacency matrix, they were not.
   * - :code:`GraphHopper`, :code:`GraphletSampling`, :code:`MultiscaleLaplacian` and :code:`RandomWalkLabeled`
     - Graphs that are given as SciPy sparse matrices
     - The matrices were not read correctly.

The other kernels give the same values as before, and so do the ones in the lower part of the table for all other graphs and settings.
:doc:`What's New </index>` describes every error in more detail.

The papers, the programs of their authors, and GraKeL
=====================================================

For every change, we compared GraKeL with the paper that defines the kernel, and with the program that its authors published.
**These two do not always agree.** The table shows where they differ, and which one GraKeL follows. The page of each kernel explains it in more detail.

.. list-table::
   :header-rows: 1
   :widths: 18 28 28 26

   * - Kernel
     - The paper
     - The program of its authors
     - GraKeL
   * - :ref:`OddSth <odd_sth>`
     - `SDM 2012 <https://doi.org/10.1137/1.9781611972825.84>`__ (`free copy <https://www.math.unipd.it/~dasan/papers/a-tree-based-kernel-for-graphs-proceedings-SDM-2012.pdf>`__):
       if a deeper search only finds the same trees again, it counts them again.
     - `ODDSTGraphKernel.py <https://github.com/nickgentoo/scikit-learn-graph/blob/b2d3455513bdf7653efa535342d5d1bdf39a31a6/skgraph/kernel/ODDSTGraphKernel.py>`__:
       it stops at the farthest vertex, so it does not count them again.
     - **Like the program.** By default, the depth has no limit, so the paper's way of counting would never end.
   * - :ref:`PyramidMatch <pyramid_match>`
     - `AAAI 2017 <https://ojs.aaai.org/index.php/AAAI/article/view/10839>`__:
       the levels go from 0 to :math:`L`. It does not say to which cell a point on a border belongs.
     - :code:`pmkernel.m` (`archived copy <https://web.archive.org/web/20220223162659/http://www.db-net.aueb.gr/nikolentzos/code/matchingnodes.zip>`__):
       :code:`L` is the number of levels. Such a point belongs to the lower cell.
     - **Like the program**: :code:`L` is the number of levels. A point on a border belongs to the upper cell, as in earlier versions.
   * - :ref:`LovaszTheta <lovasz_theta>`
     - `ICML 2014 <https://proceedings.mlr.press/v32/johansson14.html>`__:
       the value of a subset is :math:`1/t^2`, where :math:`t` is the cosine of the angle of its smallest cone. Every size gets the same number of samples.
     - `mec_kernel.m <https://github.com/oddrose/lovasz-theta-kernel/blob/master/kernels/general/mec_kernel.m>`__:
       the value of a subset is :math:`t`. Sizes with more subsets get more samples. The smallest cone is only found with a tolerance of 0.1.
     - **Like the program** in the first two points, as in earlier versions. The smallest cone is exact, **like in the paper**.
   * - :ref:`SvmTheta <svm_theta>`
     - `ICML 2014 <https://proceedings.mlr.press/v32/johansson14.html>`__:
       the mean over random subsets of all sizes.
     - `svm_theta_kernel_subgraph.m <https://github.com/oddrose/lovasz-theta-kernel/blob/master/kernels/svm_theta/svm_theta_kernel_subgraph.m>`__:
       the same.
     - **Like both**, but with the exact mean, which needs no random subsets. The default sizes are 2 to 8, as in earlier versions.
   * - :ref:`RandomWalk and RandomWalkLabeled <random_walk>`
     - `JMLR 2010 <https://www.jmlr.org/papers/v11/vishwanathan10a.html>`__:
       a step from label a to label b matches the steps from a to b. Directed graphs are allowed, and the result is accurate to a tolerance.
     - :code:`RWkernel.m` and :code:`lRWkernel.m` (`archived copy <https://web.archive.org/web/20220929194452/https://ethz.ch/content/dam/ethz/special-interest/bsse/borgwardt-lab/Projects/GraphKernels/graph_kernels.zip>`__):
       a step from a to b matches the steps from b to a. The method is only right for undirected graphs, and stops after 20 steps.
     - **Like the paper**, because the program does not compute the kernel of the paper here.
   * - :ref:`GraphletSampling <graphlet_sampling>`
     - `AISTATS 2009 <https://proceedings.mlr.press/v5/shervashidze09a.html>`__:
       only undirected graphs.
     - The folder :code:`unlabeled` (`archived copy <https://web.archive.org/web/20220929194452/https://ethz.ch/content/dam/ethz/special-interest/bsse/borgwardt-lab/Projects/GraphKernels/graph_kernels.zip>`__):
       only undirected graphs.
     - Undirected graphs: as before. Directed graphs: **like the literature on directed graphlets** (`Trpevski et al. <https://arxiv.org/abs/1603.05843>`__, `Aparício et al. <https://arxiv.org/abs/1511.01964>`__).
   * - :ref:`WassersteinWeisfeilerLehman <wasserstein_weisfeiler_lehman>` (new)
     - `NeurIPS 2019 <https://arxiv.org/abs/1906.01277>`__:
       it takes :math:`\exp(-\gamma W_1)` of each distance.
     - `wwl.py <https://github.com/BorgwardtLab/WWL/blob/master/src/wwl/wwl.py>`__:
       it compares the rows of the distance matrix instead. The authors' script for their `experiments <https://github.com/BorgwardtLab/WWL/blob/master/experiments/main.py>`__ does what the paper says.
     - **Like the paper.**
   * - :ref:`WeisfeilerLehmanOptimalAssignment <weisfeiler_lehman_optimal_assignment>`
     - `NIPS 2016 <https://arxiv.org/abs/1606.01141>`__
     - `optimal_assignment_kernels <https://github.com/nlskrg/optimal_assignment_kernels>`__:
       the same kernel.
     - **Like both.**
   * - :ref:`GraphHopper <graph_hopper>`
     - `NIPS 2013 <https://papers.nips.cc/paper/2013/hash/a2557a7b2e94197ff767970b67041697-Abstract.html>`__
     - `GraphHopper_dataset.m <https://github.com/BorgwardtLab/graphhopper-kernels/blob/master/CodeAndData/GraphHopper_dataset.m>`__:
       the same kernel. A vertex without edges is a path with one vertex.
     - **Like both.** Such vertices no longer make it fail.
   * - :ref:`CoreFramework <core_framework>`
     - `IJCAI 2018 <https://www.ijcai.org/proceedings/2018/0360.pdf>`__:
       only undirected graphs.
     - GraKeL itself: the `download of the authors <https://www.lix.polytechnique.fr/~nikolentzos/code/core_framework.zip>`__ points to it.
     - **Like the paper**: directed graphs raise an error.
   * - :ref:`MultiscaleLaplacian <multiscale_laplacian>`
     - `NIPS 2016 <https://papers.nips.cc/paper/6135-the-multiscale-laplacian-graph-kernel>`__:
       only undirected graphs.
     - `MLGkernel <https://github.com/horacepan/MLGkernel>`__:
       only undirected graphs.
     - **Like both**: directed graphs raise an error.
   * - Vertices without edges, in every kernel
     - The papers define a graph by its vertices and its edges, so every vertex belongs to it.
     - The MATLAB programs above read the whole adjacency matrix, so they count every vertex.
     - **Like both**, however the graph is given.

In one point, neither the paper nor the program has an answer, so we had to choose: :code:`LovaszTheta` and :code:`SvmTheta` now ignore the direction of edges. Before, the values of a directed graph depended on the numbering of its vertices, or :code:`SvmTheta` never returned.

What else can affect your code
==============================

* A label now always adds its vertex to the graph. Leave out the labels of vertices that do not belong to the graph.
* :code:`CoreFramework` and :code:`MultiscaleLaplacian` raise an error for directed graphs. Before, they failed without a clear reason or gave wrong values.
* The :code:`base_kernel` of :code:`LovaszTheta` and the :code:`metric` of :code:`SvmTheta` now get two numbers, as documented. Before, the first one was ignored, and the second one got two arrays.
* For a dataset without node labels, :code:`fetch_dataset` now returns each graph as a dictionary from each node to its neighbors, and no longer as a set of edges.
