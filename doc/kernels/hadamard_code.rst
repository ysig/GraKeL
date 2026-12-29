.. _hadamard_code:

Hadamard Code Kernel
====================

A similar framework to the neighborhood-hashing kernel and the Weisfeiler-Lehman kernel was introduced by Tetsuya Kataoka and Akihito Inokuchi in :cite:`icpram16`, known as Hadamard-code kernel.
Given a collection of **labeled** graphs :math:`\mathbf{G}=[G]^{N}_{i=1}` collect the set :math:`\Sigma` of all distinct labels inside :math:`\mathbf{G}`. A :math:`2^{k}`-th Hadamard code matrix :math:`H_{2^{k}}` is defined as follows:

.. math::

    H_{2^{k+1}}= \begin{cases}
    \begin{pmatrix}
        1 & 1\\
        1 & -1
    \end{pmatrix},\text{ if }k = 0
    \\\\
    \begin{pmatrix}
        H_{2^{k}} & H_{2^{k}}\\
        H_{2^{k}} & -H_{2^{k}}
    \end{pmatrix},\text{if } k > 0
    \end{cases}

Now by defining a Hadamard matrix :math:`\mathbb{H} = H_{2^{\lceil \log_{2}|\Sigma|\rceil}}`, then we initially label each node inside a graph:

.. math::

    l^{(0)}(v) = \mathtt{row}_{i}\mathbb{H},\text{ }\textbf{iff}\text{ }label(v) = \Sigma_{i}

Based on this initial labeling the following relabeling rule:

.. math::

    l^{(k+1)}(v) = l^{(k)}(v) + \sum_{u \in N(v)}l^{(k)}(u)

was used. :math:`N(v)` is used to denote the neighborhood of a node :math:`v`.
Following the above scheme, relabeling is applied iteratively for a fixed number of iterations, while each kernel matrix (calculated from a give *base-kernel*) between relabeled graphs is aggregated to a total one, through summation.

.. figure:: ../_static/kataoka1.png

    An example of the relabeling procedure of the Hadamard code kernel for a single graph.

    

The implementation of the hadamard code kernel framework can be found below. Note that use can use :code:`base_kernel` to attach as a base kernel any kernel for **labeled** graphs.

.. currentmodule:: grakel

.. autosummary::

   HadamardCode

The paper and the program of its authors
----------------------------------------

* The paper: `Kataoka and Inokuchi (ICPRAM 2016) <https://www.scitepress.org/Papers/2016/56347/56347.pdf>`__, section 3.
* We did not find a program that its authors published.

**GraKeL does what the paper says.** The paper gives a code to every label of a dataset. In GraKeL, :code:`transform` can bring labels that :code:`fit` has not seen, and then the codes may have to be longer.
This does not change any value, because a longer code of a label from :code:`fit` is the shorter one, repeated (equation 2 of the paper).

**The number of iterations** is counted differently. In the paper, :math:`h` is how often the vertices are relabeled, and the kernel also compares the labels from before. In GraKeL, this first comparison is one of the :code:`n_iter` iterations, as in earlier versions.
So :code:`n_iter=5` is :math:`h=4` in the paper.

.. versionchanged:: 0.2.1
   Before, longer codes in :code:`transform` were never equal to those from :code:`fit` (see :ref:`upgrading`).

Bibliography
------------
.. bibliography:: graph_kernels.bib
   :filter: docname in docnames
