.. _upgrading:

==================
Upgrading to 0.2.1
==================

Several kernels returned wrong values in version 0.1.12 and in earlier ones. Version 0.2.1 corrects them, so **the same code can give other results than before**.

* **Compute the values again** if you use a kernel from the first table, and choose the parameters of your model again too, for example the :code:`C` of an SVM.
* **Do not mix** values from 0.2.1 with those from earlier versions.
* **Published results** with one of these kernels can change. The errors in the first seven kernels of the table are in every version on PyPI since 2020.
* **To repeat an old experiment exactly**, install the version that you used then, for example with :code:`pip install grakel==0.1.12`.

One default parameter changes: :code:`bits` of :code:`NeighborhoodHash` is now 64 instead of 8, because its values depended on chance. All others are as before.
The values only change because errors were corrected.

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
   * - :ref:`NeighborhoodSubgraphPairwiseDistance <nspdk>`
     - Nearly all
     - They changed if the vertices were numbered differently. Different neighborhoods could count as equal. A radius or a distance of 3 or more was too large.
   * - :ref:`MultiscaleLaplacian <multiscale_laplacian>`
     - All
     - A factor of 1/2 was missing in its formula. So normalized values were wrong too, and most of them much too high.
   * - :ref:`NeighborhoodHash <neighborhood_hash>`
     - Many, because the default of :code:`bits` is now 64 instead of 8
     - With 8 bits, different neighborhoods often counted as equal by chance, so the values depended on the :code:`random_state`. In :code:`transform`, vertices with a node label that :code:`fit` had not seen, and their neighbors, never counted as equal to any other vertex.
   * - :ref:`RandomWalkLabeled <random_walk>`
     - Graphs with more than one label, and directed graphs. For all others, only with a :code:`lamda` very close to its limit, or after a second :code:`fit`
     - It compared the two labels of an edge in the wrong order, and its method was only right for undirected graphs. Close to the limit, it stopped too early. A second :code:`fit` could use the :code:`lamda` that an earlier one had lowered.
   * - :ref:`RandomWalk <random_walk>`
     - Directed graphs. For undirected ones, only with :code:`p`, with :code:`kernel_type="exponential"`, with a :code:`lamda` very close to its limit, or after a second :code:`fit`
     - Its methods were only right for undirected graphs, and not even for all of these. Close to the limit, it stopped too early. A second :code:`fit` could use the :code:`lamda` that an earlier one had lowered.
   * - :ref:`GraphletSampling <graphlet_sampling>`
     - Directed graphs
     - The same graphlet was often taken for a different one.
   * - :ref:`HadamardCode <hadamard_code>`
     - Those of :code:`transform`, if the new graphs bring so many new node labels that the codes have to be longer
     - All values were 0, even for equal graphs.
   * - :ref:`Propagation <propagation>`
     - Those of :code:`transform`, if the new graphs bring node labels that :code:`fit` has not seen
     - A vertex could count for two graphs, and some of the new labels were ignored.
   * - :ref:`NeighborhoodHash <neighborhood_hash>` and :ref:`Propagation <propagation>`
     - Those for labels that are text, or numbers with gaps, such as 1, 6 and 7
     - With text as labels, the values were different in every run, even with a fixed :code:`random_state`.
   * - :ref:`WeisfeilerLehmanOptimalAssignment <weisfeiler_lehman_optimal_assignment>`
     - Those of :code:`transform` with :code:`sparse=True`
     - It mixed up the number of the new graphs with that of the fitted ones.
   * - :ref:`CoreFramework <core_framework>`
     - Those with :code:`min_core`
     - This parameter was ignored, so all cores were used.
   * - :ref:`GraphHopper <graph_hopper>`
     - A few of those with :code:`kernel_type="bridge"`
     - They were NaN, because of a rounding error for vertices with equal attributes.
   * - Most other kernels
     - Graphs that are given as a set of edges, and have vertices without edges
     - These vertices were ignored. If the same graph was given as an adjacency matrix, they were not.
   * - :code:`GraphHopper`, :code:`GraphletSampling` and :code:`RandomWalkLabeled`
     - Graphs that are given as SciPy sparse matrices
     - The matrices were not read correctly.

The other kernels give the same values as before, and so do the ones in the lower part of the table for all other graphs and settings.
The last section, :ref:`upgrading_details`, explains each of them.

The papers, the programs of their authors, and GraKeL
=====================================================

For every change, we compared GraKeL with the paper that defines the kernel, and with the program that its authors published, wherever these are available.
**These two do not always agree.** The table shows where they differ, and which one GraKeL follows. The page of each kernel explains it in more detail.

We also compared all other kernels with their definitions in the literature, for small random graphs. They already had the right values.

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
   * - :ref:`HadamardCode <hadamard_code>`
     - `ICPRAM 2016 <https://www.scitepress.org/Papers/2016/56347/56347.pdf>`__:
       every label has a code, and a longer code of the same label is the shorter one, repeated.
     - We did not find a published program.
     - **Like the paper**, now also for new labels in :code:`transform`. As in earlier versions, :code:`n_iter` is one more than the :math:`h` of the paper.
   * - :ref:`Propagation <propagation>`
     - `Machine Learning 2016 <https://doi.org/10.1007/s10994-015-5517-9>`__ (`free copy <https://arxiv.org/abs/1410.3314>`__):
       one random vector, with a number for every label, gives the bins of all vertices.
     - `calculate_hashes.m <https://github.com/marionmari/propagation_kernels/blob/master/calculate_hashes.m>`__:
       the same.
     - **Like both**, now also for new labels in :code:`transform`. As in earlier versions, :code:`t_max` is one more than :code:`num_iterations` in the program, and the default bin width is 0.01. The paper recommends at most 0.001.
   * - :ref:`NeighborhoodHash <neighborhood_hash>`
     - `ICDM 2009 <https://doi.org/10.1109/ICDM.2009.30>`__ is not freely available, so we used the `patent of its authors <https://patents.google.com/patent/US8588531B2/en>`__ and our `survey <https://arxiv.org/abs/1904.12218>`__, section 4.6.1:
       every label gets a random hash, with enough bits that two labels hardly ever get the same one by chance.
     - We did not find a published program. `That of another group <https://github.com/hgascon/adagio/blob/ae7e5544c8fad194f87962556904a987bfdd8d4d/adagio/common/ml.py>`__ computes the same hashes for all vertices that have neighbors.
     - **Like the survey**, now also with enough bits by default, and for new labels in :code:`transform`.
   * - :ref:`NeighborhoodSubgraphPairwiseDistance <nspdk>`
     - `ICML 2010 <https://icml.cc/Conferences/2010/papers/347.pdf>`__:
       the two neighborhoods of a pair have an order. It does not say what happens if a graph has no two vertices at a distance, which gives 0 divided by 0.
     - `NSPDK_FeatureGenerator.cc <https://github.com/dmaticzka/GraphProt/blob/780a0b68ae87602961aedfda19f7e9d292fbdde7/EDeN/NSPDK_FeatureGenerator.cc>`__:
       the pairs have no order, and such a distance adds nothing. It takes shortcuts for radius 1 and for vertices with many neighbors.
     - **Like the paper**, and **like the program** for such distances.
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
     - `NIPS 2016 <https://papers.nips.cc/paper/6135-the-multiscale-laplacian-graph-kernel>`__ (`free copy <https://arxiv.org/abs/1603.06186>`__):
       the radius of the neighborhoods doubles from level to level. Only undirected graphs.
     - `MLGkernel <https://github.com/horacepan/MLGkernel>`__:
       by default, the radius grows by the same number at every level. Only undirected graphs.
     - **Like the paper**, as in earlier versions. Directed graphs raise an error.
   * - Vertices without edges, in every kernel
     - The papers define a graph by its vertices and its edges, so every vertex belongs to it.
     - The MATLAB programs above read the whole adjacency matrix, so they count every vertex.
     - **Like both**, however the graph is given.

In one point, neither the paper nor the program has an answer, so we had to choose: :code:`LovaszTheta` and :code:`SvmTheta` now ignore the direction of edges. Before, the values of a directed graph depended on the numbering of its vertices, or :code:`SvmTheta` never returned.

What else can affect your code
==============================

* A label now always adds its vertex to the graph. Leave out the labels of vertices that do not belong to the graph.
* :code:`CoreFramework` and :code:`MultiscaleLaplacian` raise an error for directed graphs. Before, they failed without a clear reason or gave wrong values.
* The levels of :code:`Graph.produce_neighborhoods` now have the radius 1, 2, 3, 4 and so on. Before, it was 1, 2, 4, 8, which the new parameter :code:`double=True` still gives.
* :code:`NeighborhoodSubgraphPairwiseDistance` no longer accepts lists as labels, like the other kernels for labeled graphs.
* The :code:`base_kernel` of :code:`LovaszTheta` and the :code:`metric` of :code:`SvmTheta` now get two numbers, as documented. Before, the first one was ignored, and the second one got two arrays.
* In a dataset without node labels, :code:`fetch_dataset` now returns the graphs that have vertices without edges as dictionaries, from each node to its neighbors. All other graphs are still sets of edges.

.. _upgrading_details:

Every error in detail
=====================

PyramidMatch
------------

The kernel values of :code:`PyramidMatch` change:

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

OddSth
------

The kernel values of :code:`OddSth` change. They now agree with the code of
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

LovaszTheta and SvmTheta
------------------------

:code:`LovaszTheta` and :code:`SvmTheta` were checked against the original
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
  no samples are needed.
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

NeighborhoodSubgraphPairwiseDistance
------------------------------------

Nearly all values of :code:`NeighborhoodSubgraphPairwiseDistance` change. With
the default settings, 870 of the 900 values between the first 30 graphs of MUTAG
were wrong, by up to 68%. The new values agree with the definition in the `paper
<https://icml.cc/Conferences/2010/papers/347.pdf>`__: we compared them with an
exact test for isomorphism. These were the errors:

* The code of a neighborhood depended on how its vertices are numbered, so
  equal neighborhoods were often taken for different ones.
* This code did not contain the distances to the root. The other distances were
  those in the whole graph, and only up to :code:`d`, not those inside the
  neighborhood. So different neighborhoods could be taken for equal ones.
* A radius of 3 also included the vertices at distance 4, and one of 4 all up to
  8. In the same way, the distance 3 also had the pairs at distance 4, and the
  distance 4 had those at 5 to 8.
* With :code:`r=0`, only the distance 0 was used.
* Different labels could be mixed up, such as :code:`1` and :code:`"1"`.
* In a triangle, no two vertices are at distance 2. Such a distance counted for
  the value of a graph with itself, but not for its other values. With
  :code:`normalize=True`, two equal graphs could therefore have a value below 1.
  The value of a graph with itself was also different in :code:`fit_transform`
  and in :code:`transform`.

The paper does not say what happens to a distance that a graph does not have.
GraKeL does what the program of the authors does: see :ref:`the comparison
<nspdk>`.

MultiscaleLaplacian
-------------------

All values of :code:`MultiscaleLaplacian` change. They now agree with the
definition in the `paper <https://arxiv.org/abs/1603.06186>`__. These were the
errors:

* The formula has the mean of two matrices (definitions 2 to 4 of the paper), and
  so does the `program of the authors <https://github.com/horacepan/MLGkernel>`__.
  GraKeL took their sum, so a factor of 1/2 was missing. The value of a graph
  with itself is 1 in this kernel, but it was 0.03 with the default settings.
* Every level uses the values of the level before, so normalized values were wrong
  too. For the first 60 graphs of MUTAG, the mean value of two different graphs
  was 0.10 after normalization, and the right one is 0.03.
* If several labels were equally common, the eigenvectors were often not
  orthogonal, although the method needs this.
* It no longer fails if all graphs together have fewer than :code:`P` vertices,
  which is 10 by default. It is also almost twice as fast.

On MUTAG, the accuracy of an SVM hardly changes with these two kernels. For the
one above it goes from 84% to 83%, and here it stays at 86%.

NeighborhoodHash
----------------

**The default of** :code:`bits` **is now 64 instead of 8, so many kernel values
change.** With 8 bits, they depended on chance.

This kernel gives every node label a random number, its hash. Then it combines
the hash of each vertex with those of its neighbors, and counts how many hashes
two graphs have in common. The hashes are only names, so it should not matter
which random numbers they are. But with 8 bits, there are only 256 of them, and
for example 12,391 different neighborhoods in ENZYMES. So different
neighborhoods often got the same hash by chance, and counted as equal. The
table shows how many values were wrong, from the best to the worst of 12
different :code:`random_state`:

.. list-table::
   :header-rows: 1
   :widths: 30 35 35

   * - Wrong values with 8 bits
     - :code:`nh_type="simple"`, the default
     - :code:`nh_type="count_sensitive"`
   * - MUTAG
     - 6% to 95%
     - 26% to 63%
   * - PTC_MR
     - 20% to 49%
     - 30% to 58%
   * - ENZYMES
     - 10% to 98%
     - 93% to 96%
   * - PROTEINS_full
     - 9% to 94%
     - 82% to 88%
   * - BZR
     - 82% to 99%
     - 84% to 93%
   * - IMDB-MULTI
     - 5% to 11%
     - 6% to 8%

* With 64 bits, all values of these datasets are right, for every
  :code:`random_state` that we tried.
* The authors of the kernel ask for so many bits that two labels hardly ever get
  the same hash by chance. The 8 bits were a choice of GraKeL, in every version
  so far: see :ref:`the comparison <neighborhood_hash>`.
* The kernel is also 1.5 to 3.6 times as fast as before, on MUTAG and on parts of
  ENZYMES and IMDB-MULTI.
* The accuracy of an SVM changed by -0.4 to +1.9 percentage points, in tests on
  MUTAG, PTC_MR, ENZYMES and BZR.

**To get the values of version 0.1.12 again**, set :code:`bits=8` and use the
same :code:`random_state`. Some values still differ, because these errors are
corrected for any number of bits:

* In :code:`transform`, a label that :code:`fit` had not seen had no hash, so
  its vertices and their neighbors never counted as equal to others. By the
  definition, two equal labels can cancel each other, so that such vertices can
  be equal. With 30 graphs of MUTAG for :code:`fit` and 30 others for
  :code:`transform`, 18 of the 900 values were wrong because of a single new
  label.
* With :code:`nh_type="count_sensitive"`, a graph could differ from itself if its
  vertices were numbered differently. This happened if a vertex had as many
  neighbors with the same label as there are hashes, so 256 or more with 8 bits.
* :code:`GraphKernel` did not pass its :code:`random_state` on to this kernel, so
  the values were different in every run.
* Labels that are text, or numbers with gaps, and vertices without edges: see the
  next sections.

RandomWalk and RandomWalkLabeled
--------------------------------

The default method of :code:`RandomWalkLabeled` compared the two labels of
an edge in the wrong order, so the values were wrong for graphs with more
than one label (by up to 1.6% on MUTAG). For undirected graphs, they are
now the same as with :code:`method_type="baseline"`.

The kernel values of :code:`RandomWalk` and :code:`RandomWalkLabeled`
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
  For a path with 100 vertices, the value was 0.16% too small at 99% of the
  limit, and 17% at 99.9%. On MUTAG, the error was only about 1e-9. The
  `program of the authors
  <https://web.archive.org/web/20220929194452/https://ethz.ch/content/dam/ethz/special-interest/bsse/borgwardt-lab/Projects/GraphKernels/graph_kernels.zip>`__
  also stops after 20 steps. In the `paper
  <https://www.jmlr.org/papers/v11/vishwanathan10a.html>`__, the kernel is
  the full sum (equations 8 and 16), and GraKeL now follows the paper.
* If :code:`lamda` was exactly at this limit, the values could be NaN. It is
  now lowered, as it is beyond the limit.
* If :code:`fit` had to lower :code:`lamda`, the same object also used the
  lower value for all graphs that it was fitted to later.

The program of the authors compares the labels in the wrong order too, and
its method is only right for undirected graphs. GraKeL follows the paper:
see :ref:`the comparison <random_walk>`.

GraphletSampling
----------------

:code:`GraphletSampling` now handles directed graphs correctly, so its
kernel values change for them. The same graphlet was often taken for a
different one, depending on how its vertices were numbered. With the
default settings, it was also skipped unless one of its vertices could
reach all the others. Results for undirected graphs do not change.

The paper only treats undirected graphs, so GraKeL follows the literature on
directed graphlets: see :ref:`the comparison <graphlet_sampling>`.

HadamardCode and Propagation
----------------------------

The values of :code:`transform` were wrong if the new graphs had node labels
that :code:`fit` had not seen. They now agree with the definitions in the
literature. The values of :code:`fit_transform` only change because of the last
point below.

* :code:`HadamardCode` needs longer codes for more labels. Longer codes were
  never equal to those from :code:`fit`, so all values were 0. An example is
  MUTAG, with the first 3 graphs for :code:`fit` and the next 40 for
  :code:`transform`.
* In :code:`Propagation`, the first vertex of a graph also counted for the
  graph before it. From the second iteration on, a vertex was also hashed
  without its new labels, unless it had received some of every new label.
* If the labels are text, :code:`Propagation` and :code:`NeighborhoodHash` gave
  different values in every run, even with a fixed :code:`random_state`, because
  Python orders a set of texts differently each time. Now the labels are sorted
  before the random numbers are drawn. So a :code:`random_state` can give other
  values than in earlier versions, but not if the labels are numbers without
  gaps, such as 0 to 6 in MUTAG.

See the comparisons for :ref:`HadamardCode <hadamard_code>` and
:ref:`Propagation <propagation>`.

Vertices without edges
----------------------

Vertices without edges now count in every kernel. If a graph is written as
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

Other kernels
-------------

* SciPy sparse matrices gave wrong values in :code:`GraphHopper`,
  :code:`GraphletSampling`, :code:`MultiscaleLaplacian` and
  :code:`RandomWalkLabeled`, and could fail in :code:`HadamardCode`,
  :code:`Propagation`, :code:`RandomWalk` and :code:`SvmTheta`. They now give
  the same values as arrays. The sparse arrays of SciPy were refused by most
  kernels, and work now too.

* :code:`WeisfeilerLehmanOptimalAssignment` with :code:`sparse=True` failed
  when it transformed fewer graphs than it was fitted on, and gave wrong
  values for as many or more.

* A kernel no longer depends on the kernels that used the same :code:`Graph`
  objects before. After :code:`ShortestPath`, for example,
  :code:`WeisfeilerLehman` gave wrong values or failed, unless the vertices
  were named 0, 1, 2 and so on: :code:`Graph.get_edge_dictionary` returned
  positions instead of names if the graph also had an adjacency matrix.

* :code:`CoreFramework` ignored the :code:`min_core` given to its
  constructor and always used all the cores. It now has an effect.

* :code:`GraphHopper` with :code:`kernel_type="bridge"` returned NaN for a few
  pairs of graphs. The distance between two equal attributes is 0, but rounding
  made it the square root of a negative number. A function as
  :code:`kernel_type` always failed, although the documentation allows it. See
  :ref:`the example <graph_hopper>`, which compares labels and attributes
  together.

* :code:`CoreFramework` and :code:`MultiscaleLaplacian` are only defined for
  undirected graphs. For directed ones, they now raise an error that says so.

Datasets
--------

* Several processes can now load the same dataset with :code:`fetch_dataset`
  at the same time. Before, they deleted each other's files, and could read
  a download that was not complete yet. A download that stops early is no
  longer kept either, and the working directory no longer changes.

* :code:`fetch_dataset` can now load all of its datasets:

  * :code:`IMDB-MULTI` and :code:`FIRSTMM_DB` could not be downloaded,
    because their links were wrong.
  * :code:`Cuneiform` could not be read with the default options. Its nodes
    have two labels, a vertex type and a glyph type. Together they count as
    one label: :code:`3 * vertex type + glyph type`.
  * :code:`FINGERPRINT` could not be read at all. It is now called
    :code:`Fingerprint`, like its files, and does not contain the 651 graphs
    without nodes.
  * Large datasets, such as :code:`COLLAB`, need about half the memory.

* The last line of a data file is now read in full, also if no new line follows it.
  None of the datasets has such a file today.

Other corrections
-----------------

* :code:`set_params` now returns the kernel, as in scikit-learn, and changes
  apply to a fitted kernel as they do to a new one. Before, a new :code:`M`
  was ignored by :code:`Propagation`, and :code:`RandomWalk` and
  :code:`SubgraphMatching` could fail after a change.

* These no longer fail: vertices without edges in :code:`GraphHopper`, graphs
  without edges in :code:`LovaszTheta` and in the kernels that need edge
  labels, graphs with one vertex in :code:`SvmTheta`, :code:`Graph` objects
  in :code:`HadamardCode`, :code:`Graph.neighbors` with
  :code:`with_weights=True`, graphs without labels in
  :code:`NeighborhoodHash`, which ignores them with a warning, and
  :code:`from grakel.kernels import *`.

* :code:`normalize=True` no longer fails in :code:`CoreFramework` with its
  default base kernel, in :code:`WeisfeilerLehmanOptimalAssignment` with
  :code:`sparse=True`, in :code:`EdgeHistogram` if it uses a sparse matrix,
  and with :code:`NeighborhoodHash` as a base kernel. :code:`HadamardCode` can
  now also have :code:`RandomWalkLabeled` as its base kernel.

* Before :code:`fit`, :code:`transform` and :code:`diagonal` raise the
  :code:`NotFittedError` of scikit-learn. Before, the error did not say what
  was wrong. After :code:`fit`, :code:`diagonal` now works in every kernel,
  and returns one value for each graph.

* :code:`NeighborhoodHash` no longer ignores :code:`verbose`.
