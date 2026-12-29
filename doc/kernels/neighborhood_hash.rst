.. _neighborhood_hash:

Neighborhood Hash Kernel
========================


The neighborhood hash kernel assumes node-labeled graphs :cite:`Hido2009ALG`.
It compares graphs by updating their node labels and counting the number of common labels.
The kernel replaces the discrete node labels with binary arrays of fixed length, and it then employs logical operations to update the labels so that they contain information regarding the neighborhood structure of each vertex.

Let :math:`\ell : \mathcal{V} \rightarrow \Sigma` be a function that maps vertices to an alphabet :math:`\Sigma` which is the set of possible discrete node labels.
Hence, given a vertex :math:`v`, :math:`\ell(v) \in \Sigma` is the label of vertex :math:`v`.
The algorithm first transform each discrete node label to a bit label.
A bit label is a binary array consisting of :math:`d` bits as

.. math::

    s = \{ b_1, b_2, \ldots, b_d \}

where the constant :math:`d` satisfies :math:`2^d - 1 \gg |\Sigma|` and :math:`b_1, b_2, \ldots, b_d \in \{0, 1\}`.

The most important step of the algorithm involves a procedure that updates the labels of the vertices.
To achieve that, the kernel makes use of two very common bit operations: (1) the exclusive or (:math:`XOR`) operation, and (2) the bit rotation (:math:`ROT`) operation.
Let :math:`XOR(s_i, s_j) = s_i \oplus s_j` denote the :math:`XOR` operation between two bit labels :math:`s_i` and :math:`s_j` (\ie the :math:`XOR` operation is applied to all their components).
The output of the operation is a new binary array whose components represent the :math:`XOR` value between the corresponding components of the :math:`s_i` and :math:`s_j` arrays.
The :math:`ROT_o` operation takes as input a bit array and shifts its last :math:`o` bits to the left by :math:`o` bits and moves the first :math:`o` bits to the right end as shown below  

.. math::

    ROT_o(s) = \{ b_{o+1}, b_{o+2}, \ldots, b_d, b_1, \ldots, b_o \}


Below, we present in detail two procedures for updating the labels of the vertices: (1) the simple neighborhood hash, and (2) the count-sensitive neighborhood hash.

Simple Neighborhood Hash
------------------------

Given a graph :math:`G=(V,E)` with bit labels, the simple neighborhood hash update procedure computes a neighborhood hash for each vertex using the logical operations :math:`XOR` and :math:`ROT`.
More specifically, given a vertex :math:`v \in V`, let :math:`\mathcal{N}(v)=\{ u_1,\ldots,u_d \}` be the set of neighbors of :math:`v`.
Then, the kernel computes the neighborhood hash as

.. math::

    NH(v) = ROT_1 \big( \ell(v) \big) \oplus \big( \ell(u_1) \oplus \ldots \oplus \ell(u_d) \big)

The resulting hash :math:`NH(v)` is still a bit array of length :math:`d`, and we regard it as the new label of :math:`v`.
This new label represents the distribution of the node labels around :math:`v`.
Hence, if :math:`v_i` and :math:`v_j` are two vertices that have the same label (\ie :math:`\ell(v_i) = \ell(v_j)`) and the label sets of their neighborhors are also identical, their hash values will be the same (\ie :math:`NH(v_i) = NH(v_j))`.
Otherwise, they will be different except for accidental hash collisions.
The main idea behind this update procedure is that the hash value is independent of the order of the neighborhood values due to the properties of the :math:`XOR` operation.
Hence, one can check whether or not the distributions of neighborhood labels of two vertices are equivalent without sorting or matching these two label sets.

Count-sensitive Neighborhood Hash
---------------------------------

The simple neighborhood hash update procedure described above suffers from some problematic hash collisions.
Specifically, the neighborhood hash values for two independent nodes have a small probability of being the same even if there is no accidental hash collision.
Such problematic hash collisions may affect the positive semidefiniteness of the kernel.
To address that problem, the count-sensitive neighborhood hash update procedure counts the number of occurences of each label in the set.
More specifically, it first uses a sorting algorithm (\eg radix sort) to align the bit labels of the neighbors, and then, it extracts the unique labels (set :math:`\{ \ell_1, \ldots, \ell_l \}` in the case of :math:`l` unique labels) and for each label counts its number of occurences.
Then, it updates each unique label based on its number of occurences as follows

.. math::

    \ell'_i = ROT_o \big( \ell_i \oplus o \big)

where :math:`\ell_i, \ell'_i` is the initial and updated label respectively, and :math:`o` is the number of occurences of that label in the set of neighbors.
The above operation makes the hash values unique by depending on the number of label occurrences.
Then, the count-sensitive neighborhood hash is computed as

.. math::

    CSNH(v) = ROT_1 \big( \ell(v) \big) \oplus \big( \ell'_1 \oplus \ldots \oplus \ell'_l \big)

Both the simple and the count-sensitive neighborhood hash can be seen as general approaches for enriching the labels of vertices based on the label distribution of their neighborhood vertices.


Kernel Calculation
------------------

The neighborhood hash update procedures presented above aggregate the information of the neighborhood vertices to each vertex.
Then, given two graphs :math:`G` and :math:`G'`, the updated labels of their vertices are compared using the following function

.. math::

    \kappa(G, G') = \frac{c}{|V| + |V'| - c}

where :math:`c` is the number of labels the two graphs have in common.
This function is equivalent to the Tanimoto coefficent which is commonly used as a similarity measure between sets of discrete values and which has been proven to be positive semidefinite :cite:`gower1971general`.

The label-update procedures is not necessary to be applied once, but they can be applied iteratively.
By updating the bit labels several times, the new labels can capture high-order relationships between vertices.
For instance, if the procedure is performed :math:`h` times in total, the updated label :math:`\ell(v)` of a vertex :math:`v` represents the label distribution of its :math:`h`-neighbors.
Hence, two vertices :math:`v_i, v_j` with identical labels and connections among their :math:`r`-neighbors will be assigned the same label.
Given a graph :math:`G=(V,E)`, let :math:`G_1, \ldots, G_h` denote the updated graphs where the node labels have been updated :math:`1,\ldots,h` times, respectively.
Then, given two graphs :math:`G` and :math:`G'`, the neighborhood hash kernel is defined as

.. math::

    k(G, G') = \frac{1}{h} \sum_{i=1}^h \kappa(G_i, G'_i)

The computational complexity of the neighborhood hash kernel is :math:`\mathcal{O}(dhn\bar{D})` where :math:`n=|V|` is the number of vertices of the graphs and :math:`\bar{D}` is the average degree of their vertices.

The implementation of the neighborhood hash kernel can be found below

.. currentmodule:: grakel

.. autosummary::

   NeighborhoodHash

What depends on chance, and what does not
-----------------------------------------

At the start, every node label gets a random bit label. The parameter :code:`bits` is its length :math:`d`.
These bit labels are only names, so it does not matter which ones they are, as long as different neighborhoods get different ones.
If two of them get the same one by chance, which is the accidental hash collision from above, they count as equal, and the kernel value is wrong.

* **With 64 bits**, the default, this practically never happens. In six datasets, the values were the same for every :code:`random_state`, and the same as with 1021 bits.
* **With 8 bits**, the default up to version 0.1.12, there are only 256 bit labels, but for example 12,391 different neighborhoods in ENZYMES. So many values were wrong, and which ones depended on the :code:`random_state` (see :ref:`upgrading`).

Some different neighborhoods count as equal with any number of bits. This is not chance, but part of the definition of the kernel:

* In the simple hash, two neighbors with the same label cancel each other, because :math:`\ell \oplus \ell` is always 0. So three neighbors with the same label count like one. The count-sensitive hash was made to avoid this.
* In the count-sensitive hash, a vertex with the label :math:`a` and two neighbors with the labels :math:`b` and :math:`c` gets the same bit label as a vertex with the label :math:`b` and two neighbors with the labels :math:`a` and :math:`c`.
* A rotation by :math:`d` bits changes nothing. So a few more neighborhoods can count as equal in the count-sensitive hash, if a vertex has more than :math:`d` neighbors with the same label.

**The count-sensitive hash distinguishes many more neighborhoods.** On ENZYMES, it finds 12,391 different ones after three updates, and the simple hash only 722. An SVM then classified 57% of these graphs correctly, instead of 41%.
The default is the simple hash, as in earlier versions. For the other one, set :code:`nh_type="count_sensitive"`.

The paper and the program of its authors
----------------------------------------

* The paper: `Hido and Kashima (ICDM 2009) <https://doi.org/10.1109/ICDM.2009.30>`__. It is not freely available, so GraKeL was compared with two other descriptions of the kernel:
  the `patent of the same authors <https://patents.google.com/patent/US8588531B2/en>`__, and
  `Graph Kernels: A Survey <https://arxiv.org/abs/1904.12218>`__, section 4.6.1, equations 27 to 33.
* We did not find a program that its authors published. `adagio <https://github.com/hgascon/adagio/blob/ae7e5544c8fad194f87962556904a987bfdd8d4d/adagio/common/ml.py>`__, the program of another group, computes the same hashes for all vertices that have neighbors.

**GraKeL computes the kernel as the survey describes it.** Two points need an explanation:

* **The number of bits.** The survey and the patent ask for many more bit labels than there are node labels. The patent gives the reason: different labels should not get the same one by chance. Neither of them recommends a number.
  `Another group <https://doi.org/10.1371/journal.pone.0048901>`__ took 24 bits for this reason. GraKeL takes 64 by default, because on large datasets, a few values still depended on chance with 24.
* **The number of occurrences** :math:`o`. The survey, adagio and GraKeL combine it with the label by :math:`XOR`. The patent says that it is added to the label. Then many values would depend on chance with any number of bits: between 8% and 21% on MUTAG.

.. versionchanged:: 0.2.1
   The default of :code:`bits` is 64 instead of 8, so many values change. Labels that :code:`fit` has not seen also get a bit label in :code:`transform`. With text as labels, a fixed :code:`random_state` gives the same values in every run (see :ref:`upgrading`).

Bibliography
------------
.. bibliography:: graph_kernels.bib
   :filter: docname in docnames
