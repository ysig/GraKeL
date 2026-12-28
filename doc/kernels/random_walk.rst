.. _random_walk:

.. raw:: latex

    \newtheorem{definition}{Definition}

Random Walk Kernel
==================
The most well-studied family of graph kernels is probably the *random walk kernels* which quantify the similarity between a pair of graphs based on the number of common walks in the two graphs 
:cite:`kashima2003marginalized`, :cite:`gartner2003graph`, :cite:`mahe2004extensions`, :cite:`borgwardt2005protein`, :cite:`vishwanathan2010graph`, :cite:`sugiyama2015halting`.

Kernels belonging to this family have concentrated mainly on counting matching walks in the two input graphs. There are several variations of random walk kernels. The :math:`k`-step random walk kernel compares random walks up to length :math:`k` in the two graphs. The most widely-used kernel from this family is the geometric random walk kernel :cite:`gartner2003graph` which compares walks up to infinity assigning a weight :math:`\lambda^k` (:math:`\lambda < 1`) to walks of length :math:`k` in order to ensure convergence of the corresponding geometric series. We next give the formal definition of the geometric random walk kernel.
Given two node-labeled graphs :math:`G_i=(V_i,E_i)` and :math:`G_j=(V_j,E_j)`, their direct product
:math:`G_\times=(V_\times,E_\times)` is a graph with vertex set:

.. math::
    :nowrap:   

    \begin{equation}
	    V_{\times} = \{(v_i,v_j) : v_i \in V_i \wedge v_j \in V_j \wedge \ell(v_i) = \ell(v_j) \} 
    \end{equation}

and edge set:

.. math::
    :nowrap:

    \begin{equation}
	    E_{\times} = \{\{(v_i,v_j),(u_i,u_j)\} : \{v_i,u_i\} \in E_i \wedge \{v_j,u_j\} \in E_j\}
    \end{equation}

If the graphs are directed, the edges of :math:`G_{\times}` are the ordered pairs
:math:`((v_i,v_j),(u_i,u_j))` with :math:`(v_i,u_i) \in E_i` and :math:`(v_j,u_j) \in E_j`.

Performing a random walk on :math:`G_{\times}` is equivalent to performing a simultaneous random walk
on :math:`G_i` and :math:`G_j`.
The geometric random walk kernel counts common walks (of potentially infinite length) in two graphs
and is defined as follows.

Definition: Geometric Random Walk Kernel
----------------------------------------

Let :math:`G_i` and :math:`G_j` be two graphs, let :math:`A_\times` denote the adjacency matrix of their
product graph :math:`G_\times`, and let :math:`V_\times` denote the vertex set of the product
graph :math:`G_\times`.

Then, the geometric random walk kernel is defined as

.. math::
   :nowrap:

   \begin{equation}
       	K_{\times}^{\infty}(G_i,G_j) = \sum_{p,q=1}^{|V_{\times}|} \Big[ \sum_{l=0}^{\infty} \lambda^l A_{\times}^l \Big]_{pq} = e^T(I - \lambda A_{\times})^{-1} e
   \end{equation}

where :math:`I` is the identity matrix, :math:`e` is the all-ones vector, and :math:`\lambda`
is a positive, real-valued weight. The geometric random walk kernel converges only if
:math:`\lambda < \frac{1}{\lambda_\times}` where :math:`\lambda_\times` is the largest eigenvalue of
:math:`A_{\times}`.

Direct computation of the geometric random walk kernel requires :math:`\mathcal{O}(n^6)` time.
The computational complexity of the method severely limits its applicability to real-world applications.
To account for this, Vishwanathan et al. proposed in :cite:`vishwanathan2010graph` four efficient 
methods to compute random walk graph kernels which generally reduce the computational complexity from 
:math:`\mathcal{O}(n^6)` to :math:`\mathcal{O}(n^3)`.
For directed graphs, whose adjacency matrices are not symmetric, the implementations below use one of them:
fixed-point iterations.
Mahé et al. proposed in :cite:`mahe2004extensions` some other extensions of random walk kernels.
Specifically, they proposed a label enrichment approach which increases specificity and in most
cases also reduces computational complexity.
They also employed a second order Markov random walk to deal with the problem of "tottering".
Sugiyama and Borgwardt focused in :cite:`sugiyama2015halting` on a different problem of random walk
kernels, a phenomenon referred to as "halting".

Next follow two implementations of this kernel (one for unlabeled graphs and one for graphs with discrete node labels)

.. currentmodule:: grakel

.. autosummary::
   RandomWalk
   RandomWalkLabeled


The paper and the program of its authors
----------------------------------------

* The paper: `Vishwanathan, Schraudolph, Kondor and Borgwardt (JMLR 2010) <https://www.jmlr.org/papers/v11/vishwanathan10a.html>`__, equations 7, 8, 16 and 28, and section 5.
* The program: :code:`RWkernel.m` and :code:`lRWkernel.m`, in the `MATLAB code of the authors <https://web.archive.org/web/20220929194452/https://ethz.ch/content/dam/ethz/special-interest/bsse/borgwardt-lab/Projects/GraphKernels/graph_kernels.zip>`__ (archived copy).

They differ in three points where only the paper is right. **GraKeL does what the paper says** in all of them:

* **Labels.** In the paper, a step from label a to label b matches the steps from a to b in the other graph.
  The program leaves out a transpose of equation 28, so it matches them with the steps from b to a.
  Up to version 0.1.12, the default method of :code:`RandomWalkLabeled` had the same mistake.
* **Directed graphs.** The paper allows them. The program uses conjugate gradients, which need a symmetric matrix, so it is only right for undirected graphs.
* **Accuracy.** The paper solves a linear system up to a tolerance of :math:`10^{-6}` (section 5). The program stops after 20 steps, even if it has not reached it yet.
  This matters for graphs such as long chains, if :code:`lamda` is close to the limit up to which the kernel is defined.

GraKeL does what the program does in one point that only changes the scale. The paper starts and stops the walks with probabilities, for example :math:`1/n` for each of :math:`n` vertices.
The program and GraKeL count every walk once. With :code:`normalize=True` this makes no difference.

In all of them, walks of length 0 count for every pair of vertices, also if the labels of the two vertices differ.

.. versionchanged:: 0.2.1
   The values of :code:`RandomWalkLabeled` were corrected for graphs with more than one label, and those of both kernels for directed graphs.
   So were those of :code:`RandomWalk` with :code:`p` or :code:`kernel_type="exponential"`, and those with a :code:`lamda` very close to its limit (see :doc:`What's New </index>`).

Bibliography
------------
.. bibliography:: graph_kernels.bib
   :filter: docname in docnames
