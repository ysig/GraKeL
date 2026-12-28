.. _graphlet_sampling:

Graphlet Sampling Kernel
========================

The graphlet sampling kernel decomposes graphs into graphlets (i.e. small subgraphs with :math:`k` nodes
where :math:`k \in \{ 3,4,5, \ldots \}`) :cite:`prvzulj2007biological` and counts matching graphlets
in the input graphs. Let :math:`\mathcal{G} = \{ graphlet_1,graphlet_2, \ldots, graphlet_r\}` be the set
of size-:math:`k` graphlets.
Let also :math:`f_G \in \mathbb{N}^r` be a vector such that its :math:`i`-th entry is equal to the
frequency of occurrence of :math:`graphlet_i` in :math:`G`, :math:`f_{G,i} = \#(graphlet_i \sqsubseteq G)`.
Then, the graphlet kernel is defined as follows.

Graphlet of size :math:`k` Kernel
---------------------------------
Let :math:`G_i`, :math:`G_j` be two graphs of size :math:`n \geq k`, and :math:`f_{G_i}, f_{G_j}` vectors
that count the occurrence of each graphlet of size :math:`k` in the two graphs. 
Then the graphlet kernel is defined as

.. math::
    :nowrap:

	\begin{equation}
  		k(G_i,G_j) = f_{G_i}^\top \ f_{G_j}
  	\end{equation}

As is evident from the above definition, the graphlet kernel is computed by explicit feature maps.
First, the representation of each graph in the feature space is computed.
And then, the kernel value is computed as the dot product of the two feature vectors.
The main problem of graphlet kernel is that an exaustive enumeration of graphlets is very expensive.
Since there are :math:`\binom{n}{k}` size-:math:`k` subgraphs in a graph, computing the feature vector
for a graph of size :math:`n` requires :math:`\mathcal{O}(n^k)` time.
To account for that, Shervashidze et al. resorted to sampling :cite:`shervashidze2009efficient`.
Following Weissman et al. :cite:`weissman2003inequalities`, they showed that by sampling a fixed number
of graphlets the empirical distribution of graphlets will be sufficiently close to their actual distribution
in the graph.

The implementation below can compute the feature vectors in three ways:

- By default, it counts all the *connected* graphlets of size :math:`k`.
- With :code:`connected_only=False`, it counts all the graphlets of size :math:`k`, as in the definition
  above. It then goes through all the :math:`\binom{n}{k}` subgraphs, which is slow for large graphs, but the
  disconnected graphlets can matter: on MUTAG, Shervashidze et al. report an accuracy of 82.2% with all the
  graphlets of size 4, and of 69.0% with only the connected ones.
- With :code:`sampling`, it draws random graphlets of size 3 to :math:`k`, connected or not. Their number is
  either given as :code:`n_samples`, or computed such that the estimated distribution is within
  :code:`epsilon` of the actual one with probability at least 1 - :code:`delta`.

.. versionchanged:: 0.2.1
   Directed graphs are handled correctly, so kernel values differ from those of earlier versions for them.

.. versionchanged:: 0.1.12
   The counts were corrected, so kernel values differ from those of earlier versions (see
   :doc:`What's New </index>`). The errors were spotted by `@Egbertjing <https://github.com/Egbertjing>`__.

.. currentmodule:: grakel

.. autosummary::

   GraphletSampling

The paper and the program of its authors
----------------------------------------

* The paper: `Shervashidze, Vishwanathan, Petri, Mehlhorn and Borgwardt (AISTATS 2009) <https://proceedings.mlr.press/v5/shervashidze09a.html>`__.
* The program: the folder :code:`unlabeled` in the `MATLAB code of the authors <https://web.archive.org/web/20220929194452/https://ethz.ch/content/dam/ethz/special-interest/bsse/borgwardt-lab/Projects/GraphKernels/graph_kernels.zip>`__ (archived copy).

GraKeL differs from both in two points:

* **Directed graphs.** The paper and the program only treat undirected graphs. For directed ones, GraKeL follows the literature on directed graphlets.
  Two of them are only the same if the directions of their edges agree as well, and a graphlet counts as connected if it is connected without the directions
  (`Trpevski et al., 2016 <https://arxiv.org/abs/1603.05843>`__).
  This gives 13 connected graphlets with 3 vertices and 199 with 4 (`Aparício et al., 2015 <https://arxiv.org/abs/1511.01964>`__), and GraKeL finds exactly these.
* **Scale.** The paper and the program divide the counts of a graph by their sum (equation 2 of the paper). GraKeL uses the counts themselves (equation 1).
  With :code:`normalize=True` this makes no difference.

Bibliography
------------
.. bibliography:: graph_kernels.bib
   :filter: docname in docnames
