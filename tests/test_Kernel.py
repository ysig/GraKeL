"""A random input test for Kernel Oblects similar to test_estimator."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import inspect
import sys
import warnings
import numpy as np

from grakel.datasets import generate_dataset

import grakel.kernels

from grakel import GraphKernel
from grakel.graph_kernels import sbk
from grakel.kernels import GraphletSampling
from grakel.kernels import RandomWalk
from grakel.kernels import RandomWalkLabeled
from grakel.kernels import ShortestPath
from grakel.kernels import ShortestPathAttr
from grakel.kernels import WeisfeilerLehman
from grakel.kernels import WeisfeilerLehmanOptimalAssignment
from grakel.kernels import NeighborhoodHash
from grakel.kernels import PyramidMatch
from grakel.kernels import SubgraphMatching
from grakel.kernels import NeighborhoodSubgraphPairwiseDistance
from grakel.kernels import LovaszTheta
from grakel.kernels import SvmTheta
from grakel.kernels import OddSth
from grakel.kernels import Propagation
from grakel.kernels import PropagationAttr
from grakel.kernels import HadamardCode
from grakel.kernels import MultiscaleLaplacian
from grakel.kernels import VertexHistogram
from grakel.kernels import EdgeHistogram
from grakel.kernels import GraphHopper
from grakel.kernels import CoreFramework

import pytest

is_windows = sys.platform.lower().startswith("win")

verbose, normalize = False, True
default_eigvalue_precision = float("-1e-5")
rs = np.random.RandomState(42)
warnings.filterwarnings("ignore")

cvxopt = True
try:
    import cvxopt
except ImportError:
    cvxopt = False


def test_random_walk():
    """Random input test for the Simple Random Walk kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(0.01, 12.0),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=None)

    rw_kernel = RandomWalk(verbose=verbose, normalize=normalize)
    try:
        rw_kernel.fit_transform(train)
        rw_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_random_walk_pd():
    """Random input test for the Simple Random Walk kernel [n_jobs=-1/generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(0.01, 12.0),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=None)

    gk = GraphKernel(kernel="RW", verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_random_walk_labels():
    """Random input test for the Labelled Random Walk kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(0.01, 12.0),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    rw_kernel = RandomWalkLabeled(verbose=verbose, normalize=normalize)

    try:
        rw_kernel.fit_transform(train)
        rw_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_random_walk_labels_pd():
    """Random input test for the Labelled Random Walk kernel [n_jobs=-1/generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(0.01, 12.0),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    gk = GraphKernel(kernel={"name": "RW", "with_labels": True},
                     verbose=verbose, normalize=normalize, )

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_shortest_path():
    """Random input test for the Shortest Path kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    sp_kernel = ShortestPath(verbose=verbose, normalize=normalize)

    try:
        sp_kernel.fit_transform(train)
        sp_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    train, test = generate_dataset(n_graphs=50,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=20,
                                   random_state=rs,
                                   features=('na', 5))

    sp_kernel = ShortestPathAttr(verbose=verbose, normalize=normalize)

    try:
        sp_kernel.fit_transform(train)
        sp_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_shortest_path_pd():
    """Random input test for the Shortest Path kernel [n_jobs=-1 (for attributed)/decorator]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    gk = GraphKernel(kernel="SP", verbose=verbose, normalize=normalize)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    train, test = generate_dataset(n_graphs=50,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=20,
                                   random_state=rs,
                                   features=('na', 5))

    gk = GraphKernel(kernel={"name": "SP", "as_attributes": True},
                     verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_graphlet_sampling():
    """Random input test for the Graphlet Sampling Kernel [+ generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    gs_kernel = GraphletSampling(verbose=verbose, normalize=normalize, sampling=dict(n_samples=50))
    gk = GraphKernel(kernel={"name": "GR", "sampling": {"n_samples": 50}},
                     verbose=verbose, normalize=normalize)

    try:
        gs_kernel.fit_transform(train)
        gs_kernel.transform(test)
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_weisfeiler_lehman():
    """Random input test for the Weisfeiler Lehman kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    wl_st_kernel = WeisfeilerLehman(verbose=verbose, normalize=normalize,
                                    base_graph_kernel=VertexHistogram)

    try:
        wl_st_kernel.fit_transform(train)
        wl_st_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_weisfeiler_lehman_optimal_assignment():
    """Random input test for the Weisfeiler Lehman Optimal Assignment kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    wl_oa_kernel = WeisfeilerLehmanOptimalAssignment(
        verbose=verbose, normalize=normalize)

    try:
        wl_oa_kernel.fit_transform(train)
        wl_oa_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_weisfeiler_lehman_pd():
    """Random input test for the Weisfeiler Lehman kernel [n_jobs=-1/generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    gk = GraphKernel(kernel="WL", verbose=verbose, normalize=normalize)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_pyramid_match():
    """Random input test for the Pyramid Match kernel [+ generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    pm_kernel = PyramidMatch(verbose=verbose, normalize=normalize)
    gk = GraphKernel("PM", verbose=verbose, normalize=normalize)

    try:
        pm_kernel.fit_transform(train)
        pm_kernel.transform(test)
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_pyramid_match_no_labels():
    """Random input test for the Pyramid Match kernel with no labels [+ generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=None)

    pm_kernel = PyramidMatch(verbose=verbose, normalize=normalize, with_labels=False)
    gk = GraphKernel(kernel={"name": "PM", "with_labels": False},
                     verbose=verbose, normalize=normalize)

    try:
        pm_kernel.fit_transform(train)
        pm_kernel.transform(test)
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_neighborhood_hash():
    """Random input test for the Neighborhood Hash kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    nh_kernel = NeighborhoodHash(verbose=verbose, normalize=normalize)

    try:
        nh_kernel.fit_transform(train)
        nh_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_neighborhood_hash_pd():
    """Random input test for the Neighborhood Hash kernel [n_jobs=-1/generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3))

    gk = GraphKernel(kernel="NH", verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_subgraph_matching():
    """Random input test for the Subgraph Matching kernel."""
    # node-label/edge-label
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3, 'el', 4))

    sm_kernel = SubgraphMatching(verbose=verbose, normalize=normalize)

    try:
        sm_kernel.fit_transform(train)
        sm_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    # node-label/edge-attribute
    train, test = generate_dataset(n_graphs=50,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=20,
                                   random_state=rs,
                                   features=('nl', 3, 'ea', 5))

    sm_kernel = SubgraphMatching(verbose=verbose, normalize=normalize, ke=np.dot)

    try:
        sm_kernel.fit_transform(train)
        sm_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    # node-attribute/edge-label
    train, test = generate_dataset(n_graphs=50,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=20,
                                   random_state=rs,
                                   features=('na', 4, 'el', 3))

    sm_kernel = SubgraphMatching(verbose=verbose, normalize=normalize, kv=np.dot)

    try:
        sm_kernel.fit_transform(train)
        sm_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    # node-attribute/edge-attribute
    train, test = generate_dataset(n_graphs=50,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=20,
                                   random_state=rs,
                                   features=('na', 4, 'ea', 6))

    sm_kernel = SubgraphMatching(verbose=verbose, normalize=normalize, ke=np.dot, kv=np.dot)

    try:
        sm_kernel.fit_transform(train)
        sm_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_subgraph_matching_pd():
    """Random input test for the Subgraph Matching kernel [n_jobs=-1/generic-wrapper]."""
    # node-label/edge-label
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 3, 'el', 4))

    gk = GraphKernel(kernel={"name": "SM"}, verbose=verbose,
                     normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    # node-label/edge-attribute
    train, test = generate_dataset(n_graphs=50,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=20,
                                   random_state=rs,
                                   features=('nl', 3, 'ea', 5))

    gk = GraphKernel(kernel={"name": "SM", "ke": np.dot},
                     verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    # node-attribute/edge-label
    train, test = generate_dataset(n_graphs=50,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=20,
                                   random_state=rs,
                                   features=('na', 4, 'el', 3))

    gk = GraphKernel(kernel={"name": "SM", "kv": np.dot},
                     verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    # node-attribute/edge-attribute
    train, test = generate_dataset(n_graphs=50,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=20,
                                   random_state=rs,
                                   features=('na', 4, 'ea', 6))

    gk = GraphKernel(kernel={"name": "SM", "kv": np.dot, "ke": np.dot},
                     verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_neighborhood_subgraph_pairwise_distance():
    """Random input test for the Neighborhood Subgraph Pairwise Distance kernel [+ generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(5, 10),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 5, 'el', 4))

    nspd_kernel = NeighborhoodSubgraphPairwiseDistance(verbose=verbose, normalize=normalize)
    gk = GraphKernel(kernel="NSPD", verbose=verbose, normalize=normalize)

    try:
        nspd_kernel.fit_transform(train)
        nspd_kernel.transform(test)
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


if cvxopt:
    @pytest.mark.xfail(
        condition=is_windows,
        reason="See https://github.com/ysig/GraKeL/pull/83#issuecomment-1267069069"
    )
    def test_lovasz_theta():
        """Random input test for the Lovasz-theta distance kernel."""
        train, test = generate_dataset(n_graphs=50,
                                       r_vertices=(5, 10),
                                       r_connectivity=(0.4, 0.8),
                                       r_weight_edges=(1, 1),
                                       n_graphs_test=20,
                                       random_state=rs,
                                       features=None)

        lt_kernel = LovaszTheta(verbose=verbose, normalize=normalize)

        try:
            lt_kernel.fit_transform(train)
            lt_kernel.transform(test)
            assert True
        except Exception as exception:
            assert False, exception

    @pytest.mark.xfail(
        condition=is_windows,
        reason="See https://github.com/ysig/GraKeL/pull/83#issuecomment-1267069069"
    )
    def test_lovasz_theta_pd():
        """Random input test for the Lovasz-theta distance kernel [n_jobs=-1/generic-wrapper]."""
        train, test = generate_dataset(n_graphs=50,
                                       r_vertices=(5, 10),
                                       r_connectivity=(0.4, 0.8),
                                       r_weight_edges=(1, 1),
                                       n_graphs_test=20,
                                       random_state=rs,
                                       features=None)

        gk = GraphKernel(kernel="lovasz_theta",
                         verbose=verbose, normalize=normalize, n_jobs=-1)

        try:
            gk.fit_transform(train)
            gk.transform(test)
            assert True
        except Exception as exception:
            assert False, exception


def test_svm_theta():
    """Random input test for the SVM-theta distance kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=None)

    svm_kernel = SvmTheta(verbose=verbose, normalize=normalize)

    try:
        svm_kernel.fit_transform(train)
        svm_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_svm_theta_pd():
    """Random input test for the SVM-theta distance kernel [n_jobs=-1/generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=None)

    gk = GraphKernel(kernel="svm_theta",
                     verbose=verbose, normalize=normalize)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_odd_sth():
    """Random input test for the ODD-STh kernel [+ generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 4))

    odd_sth_kernel = OddSth(verbose=verbose, normalize=normalize)
    gk = GraphKernel(kernel="ODD",
                     verbose=verbose, normalize=normalize)

    try:
        odd_sth_kernel.fit_transform(train)
        odd_sth_kernel.transform(test)
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_propagation():
    """Random input test for the Propagation kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(float("1e-5"), 10),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 4))

    propagation_kernel = Propagation(verbose=verbose, normalize=normalize)

    try:
        propagation_kernel.fit_transform(train)
        propagation_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(float("1e-5"), 10),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('na', 5))

    propagation_kernel_attr = PropagationAttr(verbose=verbose, normalize=normalize)

    try:
        propagation_kernel_attr.fit_transform(train)
        propagation_kernel_attr.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_propagation_pd():
    """Random input test for the Propagation kernel [n_jobs=-1/generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(float("1e-5"), 10),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 4))

    gk = GraphKernel(kernel="PR", verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception

    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(float("1e-5"), 10),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('na', 5))

    gk = GraphKernel(kernel={"name": "PR", "with_attributes": True},
                     verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_hadamard_code():
    """Random input test for the Hadamard Code kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 5))

    hadamard_code_kernel = HadamardCode(verbose=verbose, normalize=normalize,
                                        base_graph_kernel=VertexHistogram)

    try:
        hadamard_code_kernel.fit_transform(train)
        hadamard_code_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_hadamard_code_pd():
    """Random input test for the Hadamard Code kernel [n_jobs=-1/generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 5))

    gk = GraphKernel(kernel="HC",
                     verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_multiscale_laplacian():
    """Random input test for the Multiscale Laplacian kernel."""
    # Initialise kernel
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('na', 5))

    mlf_kernel = MultiscaleLaplacian(verbose=verbose, normalize=normalize)

    try:
        mlf_kernel.fit_transform(train)
        mlf_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_multiscale_laplacian_pd():
    """Random input test for the Multiscale Laplacian kernel [n_jobs=-1/generic-wrapper]."""
    # Initialise kernel
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('na', 5))

    gk = GraphKernel(kernel="ML", verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_vertex_histogram():
    """Random input test for the Vertex Histogram Kernel [+ generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 5))

    vh_kernel = VertexHistogram(verbose=verbose, normalize=normalize)
    gk = GraphKernel(kernel="VH", verbose=verbose, normalize=normalize)

    try:
        vh_kernel.fit_transform(train)
        vh_kernel.transform(test)
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_edge_histogram():
    """Random input test for the Edge Histogram kernel [+ generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('el', 4))

    eh_kernel = EdgeHistogram(verbose=verbose, normalize=normalize)
    gk = GraphKernel(kernel="EH", verbose=verbose, normalize=normalize)

    try:
        eh_kernel.fit_transform(train)
        eh_kernel.transform(test)
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_graph_hopper():
    """Random input test for the Graph Hopper kernel."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('na', 4))

    gh_kernel = GraphHopper(verbose=verbose, normalize=normalize)

    try:
        gh_kernel.fit_transform(train)
        gh_kernel.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_graph_hopper_pd():
    """Random input test for the Graph Hopper kernel [n_jobs=-1/generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('na', 4))

    gk = GraphKernel(kernel="GH",
                     verbose=verbose, normalize=normalize, n_jobs=-1)

    try:
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def test_core_framework():
    """Random input test for the Core kernel Framework [+ generic-wrapper]."""
    train, test = generate_dataset(n_graphs=100,
                                   r_vertices=(10, 20),
                                   r_connectivity=(0.4, 0.8),
                                   r_weight_edges=(1, 1),
                                   n_graphs_test=40,
                                   random_state=rs,
                                   features=('nl', 4))

    base_graph_kernel = (WeisfeilerLehman, dict(base_graph_kernel=VertexHistogram))
    core_framework = CoreFramework(verbose=verbose, normalize=normalize, base_graph_kernel=base_graph_kernel)

    kernel = ["CORE", "WL"]
    gk = GraphKernel(kernel=kernel, verbose=verbose, normalize=normalize)
    try:
        core_framework.fit_transform(train)
        core_framework.transform(test)
        gk.fit_transform(train)
        gk.transform(test)
        assert True
    except Exception as exception:
        assert False, exception


def _refit_graph(n, off, edge_labels=False, path=False):
    """A small labeled graph as a grakel input tuple.

    Rings by default, or paths with the same number of vertices: two graphs
    of equal size that still differ structurally, so a refit that keeps
    state of the old fit cannot pass for a fresh one on values alone.
    """
    adjacency = np.zeros((n, n))
    for i in range(n - 1):
        adjacency[i, i + 1] = adjacency[i + 1, i] = 1
    if not path:
        adjacency[n - 1, 0] = adjacency[0, n - 1] = 1
    labels = {i: "c%d" % ((i + off) % 3) for i in range(n)}
    if not edge_labels:
        return (adjacency, labels)
    el = dict()
    for i in range(n - 1):
        el[(i, i + 1)] = el[(i + 1, i)] = "e%d" % ((i + off) % 2)
    if not path:
        el[(n - 1, 0)] = el[(0, n - 1)] = "e%d" % ((n - 1 + off) % 2)
    return (adjacency, labels, el)


def _refit_datasets(edge_labels=False):
    """Datasets for the refit regression cases.

    The first fit sees four ring graphs; the refit datasets then hold four
    paths (equally many graphs, so a stale diagonal broadcasts) and three
    paths (one fewer, so a stale diagonal crashes).
    """
    def mk(specs, path=False):
        return [_refit_graph(n, off, edge_labels, path=path)
                for n, off in specs]
    train_first = mk([(3, 0), (4, 1), (5, 0), (6, 2)])
    # Change a label histogram as well as the topology: VertexHistogram
    # ignores edges, and rotating the labels alone leaves its diagonal unchanged.
    train_refit_same = mk([(3, 2), (5, 2), (5, 1), (6, 1)], path=True)
    train_refit_less = mk([(3, 2), (4, 2), (5, 1)], path=True)
    test = mk([(3, 1), (4, 0)])
    return train_first, train_refit_same, train_refit_less, test


def _assert_refit_matches_fresh(make_kernel, train_first, train_refit, test,
                                seed_with_transform):
    """A refit estimator must equal a fresh one fitted on the new dataset."""
    reused = make_kernel()
    if seed_with_transform:
        reused.fit(train_first)
        reused.transform(test)
    else:
        reused.fit_transform(train_first)

    fresh = make_kernel()
    fresh.fit(train_refit)
    expected = fresh.transform(test)

    reused.fit(train_refit)
    got = reused.transform(test)

    assert got.shape == expected.shape
    assert np.allclose(got, expected), \
        "refit diverges from a fresh fit: max diff %f" % \
        np.max(np.abs(got - expected))


def test_refit_transform_normalized():
    """Refit clears the diagonal and target caches of the previous fit.

    Kernel.fit used to leave _X_diag and _Y in place, so a normalized
    transform after a refit divided by the diagonal of the old dataset: a
    broadcast error when the refit set was shorter, silently wrong values
    when the sizes happened to match.
    """
    train_first, train_refit_same, train_refit_less, test = _refit_datasets()
    def make():
        return VertexHistogram(normalize=True)
    for train_refit in (train_refit_same, train_refit_less):
        for seed_with_transform in (True, False):
            _assert_refit_matches_fresh(make, train_first, train_refit,
                                        test, seed_with_transform)

    # A refit without a new transform must also forget _Y: diagonal()
    # reports the training diagonal alone, not a pair with the stale
    # diagonal of the previous transform.
    reused = VertexHistogram(normalize=True)
    reused.fit(train_first)
    reused.transform(test)
    reused.fit(train_refit_less)
    assert np.asarray(reused.diagonal()).shape == (len(train_refit_less),)

    # After a refit and a new transform, diagonal() reports both
    # self-similarity vectors fresh: the training diagonal of the refit
    # set and the test diagonal of the new transform.
    reused.transform(test)
    x_diag, y_diag = reused.diagonal()
    assert np.asarray(x_diag).shape == (len(train_refit_less),)
    assert np.asarray(y_diag).shape == (len(test),)


def test_refit_shortest_path():
    """Refit drops the fitted feature matrix cached for transform.

    ShortestPath.transform reuses _phi_X, which used to survive a refit
    and describe the old training set: a shape error when the refit set
    was shorter, silently wrong values when the sizes happened to match.
    """
    train_first, train_refit_same, train_refit_less, test = _refit_datasets()
    def make():
        return ShortestPath(normalize=True)
    for train_refit in (train_refit_same, train_refit_less):
        for seed_with_transform in (True, False):
            _assert_refit_matches_fresh(make, train_first, train_refit,
                                        test, seed_with_transform)


def test_refit_neighborhood_subgraph_pairwise_distance():
    """Refit drops the fit-level norms cached for transform.

    NSPD.transform reuses _X_level_norm_factor, which used to survive a
    refit and normalize against the norms of the old training set.
    """
    train_first, train_refit_same, train_refit_less, test = \
        _refit_datasets(edge_labels=True)
    def make():
        return NeighborhoodSubgraphPairwiseDistance(normalize=True)
    for train_refit in (train_refit_same, train_refit_less):
        for seed_with_transform in (True, False):
            _assert_refit_matches_fresh(make, train_first, train_refit,
                                        test, seed_with_transform)


def test_refit_odd_sth():
    """OddSth normalizes correctly after fitting without a cached diagonal."""
    train_first, train_refit_same, train_refit_less, test = _refit_datasets()

    # transform after a plain fit takes the recompute path of diagonal()
    km = OddSth(normalize=True).fit(train_first).transform(train_first)
    assert np.allclose(np.diag(km), 1.0)

    def make():
        return OddSth(normalize=True)
    for train_refit in (train_refit_same, train_refit_less):
        for seed_with_transform in (True, False):
            _assert_refit_matches_fresh(make, train_first, train_refit,
                                        test, seed_with_transform)


def test_refit_odd_sth_diagonal():
    """Reading the diagonal after refit uses only the new training data."""
    train_first, train_refit_same, train_refit_less, test = _refit_datasets()
    for train_refit in (train_refit_same, train_refit_less):
        expected_train_diag = np.diag(OddSth().fit_transform(train_refit))
        fresh = OddSth(normalize=True).fit(train_refit)
        expected = fresh.transform(test)
        _, expected_test_diag = fresh.diagonal()

        for refit_method in ("fit", "fit_transform"):
            reused = OddSth(normalize=True)
            reused.fit_transform(train_first)
            reused.transform(test[:1])
            getattr(reused, refit_method)(train_refit)

            train_diag = reused.diagonal()
            assert isinstance(train_diag, np.ndarray)
            np.testing.assert_allclose(train_diag.ravel(), expected_train_diag)

            np.testing.assert_allclose(reused.transform(test), expected)
            train_diag, test_diag = reused.diagonal()
            np.testing.assert_allclose(train_diag.ravel(), expected_train_diag)
            np.testing.assert_allclose(test_diag, expected_test_diag)


def test_refit_weisfeiler_lehman():
    """WeisfeilerLehman manages its own diagonal cleanup and stays correct.

    WL deletes _X_diag in parse_input and gates the transform diagonal on
    _is_transformed rather than _Y, so refits were already safe: this pins
    that contract while the shared Kernel class drops its caches too.
    """
    train_first, train_refit_same, train_refit_less, test = _refit_datasets()
    def make():
        return WeisfeilerLehman(n_iter=2,
                                base_graph_kernel=VertexHistogram,
                                normalize=True)
    for train_refit in (train_refit_same, train_refit_less):
        for seed_with_transform in (True, False):
            _assert_refit_matches_fresh(make, train_first, train_refit,
                                        test, seed_with_transform)


def test_refit_graphlet_sampling():
    """Refit drops the sampled feature matrix cached for transform.

    GraphletSampling.transform reuses _phi_X, which used to survive a
    refit: the matrix no longer fit the freshly sampled graphlet bins and
    the transform crashed on a shape error. The sampled values themselves
    differ from a fresh fit by design, so only the shape is pinned.
    """
    train_first, train_refit_same, train_refit_less, test = _refit_datasets()
    for train_refit in (train_refit_same, train_refit_less):
        for seed_with_transform in (True, False):
            gs = GraphletSampling(normalize=True,
                                   sampling=dict(n_samples=20))
            if seed_with_transform:
                gs.fit(train_first)
                gs.transform(test)
            else:
                gs.fit_transform(train_first)
            gs.fit(train_refit)
            km = gs.transform(test)
            assert km.shape == (len(test), len(train_refit))
            assert np.isfinite(km).all()


def test_refit_graph_kernel_wrapper():
    """The GraphKernel wrapper refits the same wrapped kernel instance."""
    train_first, train_refit_same, train_refit_less, test = _refit_datasets()
    def make():
        return GraphKernel(kernel="VH", normalize=True)
    for train_refit in (train_refit_same, train_refit_less):
        for seed_with_transform in (True, False):
            _assert_refit_matches_fresh(make, train_first, train_refit,
                                        test, seed_with_transform)


@pytest.mark.parametrize("kernel", [GraphKernel] + [
    kernel for _, kernel in inspect.getmembers(grakel.kernels, inspect.isclass)])
def test_constructor_stores_parameters(kernel):
    """Every parameter is stored as it is given, as scikit-learn requires."""
    if kernel is LovaszTheta and not cvxopt:
        pytest.skip("cvxopt is not installed")
    for name in kernel().get_params():
        value = object()
        assert getattr(kernel(**{name: value}), name) is value


@pytest.mark.parametrize("kernel, params, new", [
    (RandomWalk, {}, {"p": 3}),
    (RandomWalk, {}, {"kernel_type": "exponential"}),
    (RandomWalkLabeled, {}, {"kernel_type": "exponential"}),
    (Propagation, {"random_state": 1}, {"M": "H"}),
    (GraphletSampling, {"k": 3}, {"k": 4}),
    (CoreFramework, {}, {"min_core": 1}),
    (GraphKernel, {"kernel": "shortest_path"}, {"kernel": "vertex_histogram"}),
])
def test_set_params_after_fit(kernel, params, new):
    """A change applies to a fitted kernel as it does to a new one."""
    X, _ = generate_dataset(n_graphs=10,
                            r_vertices=(6, 10),
                            r_connectivity=(0.3, 0.7),
                            r_weight_edges=(1, 1),
                            n_graphs_test=2,
                            random_state=np.random.RandomState(1),
                            features=("nl", 3))
    fitted = kernel(**params).fit(X)
    assert fitted.set_params(**new) is fitted
    np.testing.assert_allclose(fitted.fit_transform(X),
                               kernel(**{**params, **new}).fit_transform(X))


@pytest.mark.parametrize("name", [names[0] for names in sbk])
def test_random_state_graph_kernel(name):
    """Every kernel with a random_state gets the one of the GraphKernel."""
    if name == "lovasz_theta" and not cvxopt:
        pytest.skip("cvxopt is not installed")

    gk = GraphKernel(kernel=name, random_state=42)
    gk.initialize()
    params = gk.kernel_.get_params()
    assert params.get("random_state", gk.random_state_) is gk.random_state_


if __name__ == "__main__":
    warnings.filterwarnings("once")
    verbose = True

    test_random_walk()
    test_random_walk_pd()
    test_random_walk_labels()
    test_random_walk_labels_pd()
    test_shortest_path()
    test_shortest_path_pd()
    test_graphlet_sampling()
    test_weisfeiler_lehman()
    test_weisfeiler_lehman_optimal_assignment()
    test_weisfeiler_lehman_pd()
    test_pyramid_match()
    test_pyramid_match_no_labels()
    test_neighborhood_hash()
    test_neighborhood_hash_pd()
    test_subgraph_matching()
    test_subgraph_matching_pd()
    test_neighborhood_subgraph_pairwise_distance()
    if cvxopt:
        test_lovasz_theta()
        test_lovasz_theta_pd()
    test_svm_theta()
    test_svm_theta_pd()
    test_odd_sth()
    test_propagation()
    test_propagation_pd()
    test_hadamard_code()
    test_hadamard_code_pd()
    test_multiscale_laplacian()
    test_multiscale_laplacian_pd()
    test_vertex_histogram()
    test_edge_histogram()
    test_graph_hopper()
    test_graph_hopper_pd()
    test_core_framework()
    test_refit_transform_normalized()
    test_refit_shortest_path()
    test_refit_neighborhood_subgraph_pairwise_distance()
    test_refit_odd_sth()
    test_refit_odd_sth_diagonal()
    test_refit_weisfeiler_lehman()
    test_refit_graphlet_sampling()
    test_refit_graph_kernel_wrapper()
