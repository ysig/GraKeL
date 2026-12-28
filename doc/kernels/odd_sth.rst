.. _odd_sth:

ODD-STh Kernel
==============

.. important::
    The paper that defines this kernel and the program that its authors published do not count in the same way.
    GraKeL does what the program does. See `The paper and the program of its authors`_ for the difference, an example and links to both.

The ODD-STh kernel is a kernel between labeled graphs. Its approach derives from the idea of utilizing tree-based kernels, i.e. kernels that take as input graphs that are trees. Such kernels are in general more computationally efficient as trees are constrained to interesting properties.  
The idea behind the ODD-STh kernel proposed in :cite:`Martino2012ATK`, has to do with decomposition of two graph to ordered DAGs and adding the kernel values between all pairs of DAGs of the original graphs as:

.. math::

    K_{K_{DAG}}(G_{1}, G_{2}) = \sum_{\substack{D_{1} \in DD(G_{1}) \\ D_{2} \in DD(G_{2})}} K_{DAG}(D_{1}, D_{2})

where :math:`DD(G_{i})` corresponds to a graph decomposition of this graph and :math:`K_{DAG}` is a kernel between DAGs. As a DAG decomposition of each graph they considered the set of all directed BFS explorations starting from each node inside the graph, as follows in the picture:

.. figure:: ../_static/odd_sth_1.png
    :scale: 100 %

    A simple DAG decomposition of a single graph

The picture shows the BFS explorations that reach all the nodes. ODD-STh also uses those that stop earlier: for each node there is one DAG for every depth, from 0 (the node alone) up to the distance of the node that is farthest from it. In order to restrict the size of the produced graphs, a parameter :math:`h` was introduced, which is the maximum depth of the BFS explorations.

Now in order to move from DAGs to trees each :math:`K_{DAG}` kernel was calculated as the sum of tree kernel between derived trees between each of the two DAGs:

.. math::

    K_{DAG}(D_{1}, D_{2}) = \sum_{\substack{v_{1} \in V(D_{1}) \\ v_{2} \in V(D_{2})}} C(root(T(v_{1})), root(T(v_{2})))

where :math:`T()` corresponds to the tree-visits on DAGs (which preserve an essence of *ordering* as found in :cite:`Martino2012ATK`, section 5.2). An example of such tree visits follows:

.. figure:: ../_static/odd_sth_2.png
    :scale: 100 %

    Ordered tree visits on a DAG decomposed from a graph

:math:`C()` is a kernel between trees, where in our case it will be the **S**\ ub-\ **T**\ ree Kernel (as found in :cite:`STKernel`). Its value is zero for two trees that are different. For two equal trees, it depends on their number of nodes :math:`|T(v)|` and on a decay factor :math:`\lambda > 0`:

.. math::

    C(root(T(v_{1})), root(T(v_{2}))) = \begin{cases}
        \lambda^{|T(v_{1})|} & \text{if } T(v_{1}) = T(v_{2}) \\
        0 & \text{otherwise}
    \end{cases}

The order of the nodes and edges of a graph does not matter: two trees are equal if they have the same label at the root and the same trees below it, in any order.

.. note::
    Tree isomorphism can `be decided in linear time on the sum of the number of nodes and the number of edges <https://www.geeksforgeeks.org/tree-isomorphism-problem/>`_

For increasing the efficiency of this algorithm for the new set of DAG decomposition, known as ODD (*Ordered Dag Decomposition*), an aggregation of all the decomposition in a single DAG was proposed notated as :math:`BigDAG`. This method introduced in (:cite:`Martino2006`, MinimalDAG: Figure 2, p. 3), aggregates the nodes that have equal trees to one node with a frequency, while conserves the existence of nodes that cannot be aggregated.

.. figure:: ../_static/odd_sth_3.png
    :scale: 100 %

    Construction of a :math:`BigDAG` from two DAGs

Doing so allows as to replace the kernel computation:

.. math::

    K_{K_{DAG}}(G_{1}, G_{2}) = \sum_{\substack{D_{1} \in DD(G_{1}) \\ D_{2} \in DD(G_{2})}} K_{DAG}(D_{1}, D_{2})

with:

.. math::

    K_{BigDAG}(G_{1}, G_{2}) = \sum_{\substack{u_{1} \in V(BigDAG(G_{1}))\\ u_{2} \in V(BigDAG(G_{2}))}} f_{u_{1}}f_{u_{2}}C(u_{1}, u_{2})

where :math:`f_{u}` is the frequency counter of the node :math:`u` and :math:`C(u_{1}, u_{2})` is the tree kernel from above for the trees of :math:`u_{1}` and :math:`u_{2}`. An even more abstract idea they followed was to created a :math:`Big^{2}DAG` where all the :math:`BigDAGs` created from each graph, would be aggregated to a single one, in the same way as in trees, but instead of incrementing frequencies on common nodes a frequency vector of appended frequencies for each DAG, was constructed.

.. figure:: ../_static/odd_sth_4.png
    :scale: 100 %

    Construction of a :math:`Big^{2}DAG` from two :math:`BigDAGs`

In the final :math:`Big^{2}DAG` graph, the computation of the kernel matrix is all about calculating the following formula:

.. math::

    K_{Big^{2}DAG}(G_{i}, G_{j}) = \sum_{u_{1}, u_{2} \in V(Big^{2}DAG)} F_{u_{1}}[i] * F_{u_{2}}[j] C(u_{1}, u_{2})

which is equivalent to:

.. math::

    K_{Big^{2}DAG}(G_{i}, G_{j}) = \sum_{u \in V(Big^{2}DAG)} F_{u}[i] * F_{u}[j] C(u, u) = \sum_{u \in V(Big^{2}DAG)} F_{u}[i] * F_{u}[j] \lambda^{|T(u)|}

because the subtree kernel will have a match only between identical subtrees, that is:

.. math::

    C(u_{1}, u_{2}) \not= 0 \leftrightarrow T(u_{1}) = T(u_{2})

Finally in order to construct the :math:`Big^{2}DAG` each vertex would be represented by a tuple containing a unique hash (whose uniqueness has to do with the ordering), a frequency vector and the number of nodes of its tree, which where utilized for calculating the kernel value.

In *GraKeL*, the maximum depth :math:`h` is the parameter :code:`h`, without a limit by default, and the decay factor :math:`\lambda` is the parameter :code:`lamda`. By default :code:`lamda` is 1, so all trees count the same. With a smaller value large trees count less, and with a bigger one they count more.

The Ordered Dag Decomposition - Sub-Tree :math:`h` (ODD-STh) kernel can be found implemented below:

.. currentmodule:: grakel

.. autosummary::

   OddSth

The paper and the program of its authors
----------------------------------------

**These two do not count in the same way, and GraKeL does what the program does.**

* The paper: `Da San Martino, Navarin and Sperduti (SDM 2012) <https://doi.org/10.1137/1.9781611972825.84>`__, sections 5.5 and 7
  (`free copy <https://www.math.unipd.it/~dasan/papers/a-tree-based-kernel-for-graphs-proceedings-SDM-2012.pdf>`__).
* The program: `ODDSTGraphKernel.py <https://github.com/nickgentoo/scikit-learn-graph/blob/b2d3455513bdf7653efa535342d5d1bdf39a31a6/skgraph/kernel/ODDSTGraphKernel.py>`__
  in `scikit-learn-graph <https://github.com/nickgentoo/scikit-learn-graph>`__, published by one of the authors.

Both start a search from every vertex, once for every depth from 0 to :code:`h`.
At some depth, a search has reached the whole graph, and a deeper one only finds the same trees again.
The paper counts them again, for every depth up to :code:`h`.
The program stops at the vertex that is farthest away, so it counts them only once.

The smallest example is a graph with two connected vertices A and B, and :code:`h=3`. These are the searches that start at A:

.. list-table::
   :header-rows: 1

   * - Depth
     - Finds
     - The paper
     - The program and GraKeL
   * - 0
     - A
     - counts it
     - count it
   * - 1
     - A--B
     - counts it
     - count it
   * - 2
     - A--B again
     - counts it again
     - have stopped
   * - 3
     - A--B again
     - counts it again
     - have stopped

So the tree A--B counts three times in the paper, and once in the program and in GraKeL.
The kernel value of this graph with itself is 50 with the paper's way of counting, and 10 in GraKeL.

The two ways only differ if a search reaches the end of its graph before the depth :code:`h`.
On MUTAG, for example, all values are the same up to :code:`h=3`.

GraKeL follows the program for two reasons:

* By default, :code:`h` has no limit. The paper's way of counting would then never end.
* The values can be compared with those of the program. They are the same, up to rounding errors.

The choice hardly changes the accuracy: it is 85.2% on MUTAG and 51.8% on ENZYMES, and 85.4% and 50.0% with the paper's way of counting.

.. versionchanged:: 0.2.1
   The kernel was corrected, so its values differ from those of earlier versions (see :doc:`What's New </index>`).

Bibliography
------------
.. bibliography:: graph_kernels.bib
   :filter: docname in docnames
