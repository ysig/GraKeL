"""Tests for utils.py"""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause

import os

from warnings import warn
from numpy import arange
from numpy.random import RandomState
from grakel import Graph
from grakel import graph_from_pandas
from grakel import graph_from_networkx
from grakel import networkx_from_graph
from grakel import graph_from_csv
from grakel import cross_validate_Kfold_SVM
from grakel import graph_from_torch_geometric
from grakel import ShortestPath
from grakel import WeisfeilerLehman
from grakel import VertexHistogram
from grakel.datasets import fetch_dataset
from grakel.datasets.base import dataset_metadata
from grakel.datasets.base import read_data

global verbose

# Add extra arguments for allowing unit testing
if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(
        description='A test file for all `Graph` type objects')
    parser.add_argument(
        '--verbose',
        help='verbose outputs on stdout',
        action="store_true")
    parser.add_argument(
        '--ignore_warnings',
        help='ignore warnings produced by kernel executions',
        action="store_true")

    args = parser.parse_args()
    verbose = bool(args.verbose)

    if bool(args.ignore_warnings):
        import warnings
        warnings.filterwarnings('ignore', category=UserWarning)
else:
    import warnings
    warnings.filterwarnings('ignore', category=UserWarning)
    verbose = False


def test_pandas():
    """Testing Graph object consistency for an adjacency-type initialization object."""
    # Input

    try:
        import pandas as pd
    except ImportError:
        return

    ga = {0: {0: 1., 1: 1., 3: 3.},
          1: {0: 1., 3: 2.},
          2: {0: 2., 1: 3., 3: 1.},
          3: {0: 1.}}

    ganl = {0: 'l1', 1: 'l2', 2: 'l3', 3: 'l4'}

    gael = {(0, 0): 'el1', (0, 1): 'el2', (0, 3): 'el3',
            (1, 0): 'el4', (1, 3): 'el5', (2, 0): 'el6',
            (2, 1): 'el7', (2, 3): 'el8', (3, 0): 'el9'}

    gb = {4: {4: 1., 5: 1., 7: 3.},
          5: {4: 1., 7: 2.},
          6: {4: 2., 5: 3., 7: 1.},
          7: {4: 1.}}

    gbnl = {4: 'l1', 5: 'l2', 6: 'l3', 7: 'l4'}

    gbel = {(4, 4): 'el1', (4, 5): 'el2', (4, 7): 'el3',
            (5, 4): 'el4', (5, 7): 'el5', (6, 4): 'el6',
            (6, 5): 'el7', (6, 7): 'el8', (7, 4): 'el9'}

    nodes_df = pd.DataFrame({'l': ['l1', 'l2', 'l3', 'l4', 'l1', 'l2', 'l3', 'l4'],
                             'g': [0, 0, 0, 0, 1, 1, 1, 1]})

    edges_df = pd.DataFrame({'src': [0, 0, 0, 1, 1, 2, 2, 2, 3, 4, 4, 4, 5, 5, 6, 6, 6, 7],
                             'dst': [0, 1, 3, 0, 3, 0, 1, 3, 0, 4, 5, 7, 4, 7, 4, 5, 7, 4],
                             'w': [1., 1., 3., 1., 2., 2., 3., 1., 1.,
                                   1., 1., 3., 1., 2., 2., 3., 1., 1.],
                             'g': [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1],
                             'l': ['el1', 'el2', 'el3', 'el4', 'el5', 'el6', 'el7', 'el8', 'el9',
                                   'el1', 'el2', 'el3', 'el4', 'el5', 'el6', 'el7', 'el8', 'el9']})
    gs = graph_from_pandas((edges_df, 'g', ('src', 'dst'), 'w', 'l'),
                           (nodes_df, 'g', 'l'), directed=True)

    assert(gs[0][0] == ga and gs[0][1] == ganl and gs[0][2] == gael and
           gs[1][0] == gb and gs[1][1] == gbnl and gs[1][2] == gbel)


def test_networkx():
    """Testing Graph object consistency for an edge-dictionary-type initialization object."""

    try:
        import networkx as nx
    except ImportError:
        return

    ga = {0: {0: 1., 1: 1., 3: 3.},
          1: {0: 1., 3: 2.},
          2: {0: 2., 1: 3., 3: 1.},
          3: {0: 1.}}

    ganl = {0: 'l1', 1: 'l2', 2: 'l3', 3: 'l4'}

    gael = {(0, 0): 'el1', (0, 1): 'el2', (0, 3): 'el3',
            (1, 0): 'el4', (1, 3): 'el5', (2, 0): 'el6',
            (2, 1): 'el7', (2, 3): 'el8', (3, 0): 'el9'}

    g = nx.DiGraph()

    for n in ganl.keys():
        g.add_node(n, nl=ganl[n])

    for e in gael.keys():
        g.add_edge(e[0], e[1], w=ga[e[0]][e[1]], el=gael[e])

    gs = list(graph_from_networkx([g], 'nl', 'el', 'w'))[0]

    assert(gs[0] == ga and gs[1] == ganl and gs[2] == gael)

    # as_Graph=True must yield a Graph with the same labels
    g_graphs = list(graph_from_networkx([g], 'nl', 'el', 'w', as_Graph=True))
    assert(len(g_graphs) == 1)
    G0 = g_graphs[0]
    assert(G0.node_labels == ganl and G0.edge_labels == gael)

    # Undirected graph: each edge is visited from both endpoints
    g_und = nx.Graph()
    for n in range(4):
        g_und.add_node(n, nl=ganl[n])
    g_und.add_edge(0, 1, w=1.0, el='e01')
    g_und.add_edge(1, 2, w=2.0, el='e12')
    g_und.add_edge(2, 3, w=3.0, el='e23')

    expected_ga = {0: {1: 1.0},
                   1: {0: 1.0, 2: 2.0},
                   2: {1: 2.0, 3: 3.0},
                   3: {2: 3.0}}
    expected_ganl = {0: 'l1', 1: 'l2', 2: 'l3', 3: 'l4'}
    expected_gael = {(0, 1): 'e01', (1, 0): 'e01',
                     (1, 2): 'e12', (2, 1): 'e12',
                     (2, 3): 'e23', (3, 2): 'e23'}

    gs_und = list(graph_from_networkx([g_und], 'nl', 'el', 'w'))[0]
    assert(gs_und[0] == expected_ga and gs_und[1] == expected_ganl
           and gs_und[2] == expected_gael)


def test_networkx_roundtrip():
    """Round-trip grakel -> networkx -> grakel preserves structure/labels."""
    try:
        import networkx as nx
    except ImportError:
        return

    # Directed case
    g = nx.DiGraph()
    g.add_node(0, nl='l1')
    g.add_node(1, nl='l2')
    g.add_node(2, nl='l3')
    g.add_edge(0, 1, w=2.0, el='e01')
    g.add_edge(1, 2, w=3.0, el='e12')

    G = list(graph_from_networkx([g], 'nl', 'el', 'w', as_Graph=True))[0]
    netG = networkx_from_graph(G, 'nl', 'el', 'w', directed=True)

    assert netG.is_directed()
    assert netG.number_of_nodes() == 3
    assert netG.number_of_edges() == 2
    assert netG.nodes[0]['nl'] == 'l1'
    assert netG[0][1]['w'] == 2.0
    assert netG[0][1]['el'] == 'e01'

    # Undirected case, including an isolated node with no edges
    g_und = nx.Graph()
    g_und.add_node(0, nl='l1')
    g_und.add_node(1, nl='l2')
    g_und.add_node(2, nl='l3')
    g_und.add_edge(0, 1, w=1.5, el='x')

    G_und = list(graph_from_networkx([g_und], 'nl', 'el', 'w',
                                     as_Graph=True))[0]
    netG_und = networkx_from_graph(G_und, 'nl', 'el', 'w', directed=False)

    assert not netG_und.is_directed()
    assert netG_und.number_of_nodes() == 3
    assert netG_und.number_of_edges() == 1
    assert netG_und[0][1]['w'] == 1.5
    assert netG_und[0][1]['el'] == 'x'

    # Adjacency-format graph with edge labels only (regression: the
    # convert_labels copy-paste bug used to drop edge labels here)
    from numpy import array
    from grakel import Graph as GraKeLGraph
    A = array([[0., 2.], [3., 0.]])
    gk_adj = GraKeLGraph(A, edge_labels={(0, 1): 'a', (1, 0): 'b'})
    netG_adj = networkx_from_graph(gk_adj, directed=True)

    assert netG_adj[0][1]['weight'] == 2.0
    assert netG_adj[0][1]['label'] == 'a'
    assert netG_adj[1][0]['weight'] == 3.0
    assert netG_adj[1][0]['label'] == 'b'


def test_csv():
    """Testing Graph object consistency for an edge-dictionary-type initialization object."""

    ga = {0: {0: 1., 1: 1., 3: 3.},
          1: {0: 1., 3: 2.},
          2: {0: 2., 1: 3., 3: 1.},
          3: {0: 1.}}

    ganl = {0: 'l1', 1: 'l2', 2: 'l3', 3: 'l4'}

    gael = {(0, 0): 'el1', (0, 1): 'el2', (0, 3): 'el3',
            (1, 0): 'el4', (1, 3): 'el5', (2, 0): 'el6',
            (2, 1): 'el7', (2, 3): 'el8', (3, 0): 'el9'}

    node_files = ['temp1_n.csv', 'temp2_n.csv', 'temp3_n.csv']
    edge_files = ['temp1_e.csv', 'temp2_e.csv', 'temp3_e.csv']
    for (nf, ef) in zip(node_files, edge_files):
        with open(nf, 'w+') as f:
            for k in ganl.keys():
                print(str(k) + "," + ganl[k], file=f)
        with open(ef, 'w+') as f:
            for k in gael.keys():
                print(",".join(map(str, [k[0], k[1], ga[k[0]][k[1]], gael[k]])), file=f)

    graphs = list(graph_from_csv(edge_files=(edge_files, True, False), node_files=(node_files, False),
                                 index_type=int, directed=True))

    for f in node_files + edge_files:
        os.remove(f)

    assert(all(gs[0] == ga and gs[1] == ganl and gs[2] == gael for gs in graphs))


def test_KM_Kfold():
    """Testing KFold execution on wl, rw, sp input."""
    def load_mutag():
        try:
            dataset = fetch_dataset("MUTAG", with_classes=True, verbose=verbose)
        except Exception:
            # Offline testing
            warn('MUTAG could not be downloaded: using an offline version..')
            cwd = os.getcwd()
            os.chdir(os.path.join(os.path.dirname(__file__), 'data'))
            dataset = read_data('MUTAG', with_classes=True)
            os.chdir(cwd)
        return dataset.data, dataset.target

    # Input
    X, y = load_mutag()
    K = [ShortestPath(normalize=True).fit_transform(X),
         [WeisfeilerLehman(base_graph_kernel=VertexHistogram, n_iter=3, normalize=True).fit_transform(X),
          WeisfeilerLehman(base_graph_kernel=VertexHistogram, n_iter=5, normalize=True).fit_transform(X)]]

    # Parametrization
    n_splits = 10
    rs = RandomState(42)
    n_iter = 10
    C_grid = list(((10. ** arange(-7, 7, 2)) / len(y)).tolist())
    scoring = "accuracy"

    # Execute Kfold
    cross_validate_Kfold_SVM(K, y,
                             n_iter=n_iter, n_splits=n_splits, C_grid=C_grid,
                             random_state=rs, scoring=scoring, fold_reduce=None)


def test_read_data_isolated_nodes(tmp_path, monkeypatch):
    """The nodes of a dataset are those of its indicator file, with or without edges."""
    # Node 3 has no edges, node 4 is all there is of the second graph, and the
    # only edge of node 5 leads to itself.
    path = tmp_path / 'TINY'
    path.mkdir()
    (path / 'TINY_graph_indicator.txt').write_text('1\n1\n1\n2\n3\n')
    (path / 'TINY_A.txt').write_text('1, 2\n2, 1\n5, 5\n')
    (path / 'TINY_graph_labels.txt').write_text('1\n-1\n1\n')
    monkeypatch.chdir(tmp_path)
    monkeypatch.setitem(dataset_metadata, 'TINY', {})

    def nodes(**kwargs):
        lists = [Graph(*g) for g in read_data('TINY', **kwargs).data]
        graphs = read_data('TINY', as_graphs=True, **kwargs).data
        found, same = ([g.get_vertices(purpose='dictionary') for g in gs] for gs in (lists, graphs))
        assert found == same
        assert [len(g.get_adjacency_matrix()) for g in graphs] == [len(v) for v in found]
        return found

    assert nodes() == [{1, 2, 3}, {4}, {5}]
    assert nodes(produce_labels_nodes=True) == [{1, 2, 3}, {4}, {5}]
    labels = [labels for _, labels, _ in read_data('TINY', produce_labels_nodes=True).data]
    assert labels == [{1: 1, 2: 1, 3: 0}, {4: 0}, {5: 0}]

    (path / 'TINY_node_labels.txt').write_text('7\n8\n9\n7\n8\n')
    assert nodes() == [{1, 2, 3}, {4}, {5}]
    assert [labels for _, labels, _ in read_data('TINY').data] == [{1: 7, 2: 8, 3: 9}, {4: 7}, {5: 8}]
    # Graphs are sets of edges, unless that would hide a node
    assert [type(edges) for edges, _, _ in read_data('TINY').data] == [set, set, set]


def test_read_data_two_labels(monkeypatch):
    """The nodes of Cuneiform have two labels, and every combination of them is one label."""
    monkeypatch.chdir(os.path.join(os.path.dirname(__file__), 'data'))
    with open('Cuneiform/Cuneiform_node_labels.txt') as f:
        pairs = [tuple(map(int, line.split(','))) for line in f]
    graphs = read_data('Cuneiform', with_classes=False).data
    labels = {i: label for _, node_labels, _ in graphs for i, label in node_labels.items()}
    assert labels == {i: 3 * vertex + glyph for i, (vertex, glyph) in enumerate(pairs, 1)}
    assert len(set(labels.values())) == len(set(pairs)) == 12


def test_read_data_no_final_newline(tmp_path, monkeypatch):
    """The last line of a file counts in full, even if it does not end with a new line."""
    # Ten graphs with two nodes and one edge each
    nodes = range(1, 21)
    lines = {
        'graph_indicator': [(n + 1) // 2 for n in nodes],
        'A': ['%d, %d' % (n, n + 1 if n % 2 else n - 1) for n in nodes],
        'graph_labels': range(11, 21),
        'node_labels': [100 + n for n in nodes],
        'edge_labels': [200 + n for n in nodes],
        'node_attributes': ['%d.25, %d.75' % (n, n) for n in nodes],
        'edge_attributes': ['%d.25, %d.75' % (n, n) for n in nodes],
    }
    path = tmp_path / 'TINY'
    path.mkdir()
    for name, values in lines.items():
        (path / ('TINY_%s.txt' % name)).write_text('\n'.join(map(str, values)))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setitem(dataset_metadata, 'TINY', {})

    labels = read_data('TINY')
    assert [len(labels.data), list(labels.target)] == [10, list(range(11, 21))]
    edges = {(19, 20), (20, 19)}
    assert labels.data[-1] == [edges, {19: 119, 20: 120}, {(19, 20): 219, (20, 19): 220}]
    attributes = read_data('TINY', prefer_attr_nodes=True, prefer_attr_edges=True)
    first, last = [19.25, 19.75], [20.25, 20.75]
    assert attributes.data[-1] == [edges, {19: first, 20: last}, {(19, 20): first, (20, 19): last}]


def test_read_data_graphs_without_nodes(tmp_path, monkeypatch):
    """Graphs without nodes are left out together with their classes, as many of them in Fingerprint."""
    # Graphs 1, 3 and 5 are only in the file of the classes
    path = tmp_path / 'TINY'
    path.mkdir()
    (path / 'TINY_graph_indicator.txt').write_text('2\n4\n4\n')
    (path / 'TINY_A.txt').write_text('2, 3\n3, 2\n')
    (path / 'TINY_graph_labels.txt').write_text('6\n7\n8\n9\n10\n')
    monkeypatch.chdir(tmp_path)
    monkeypatch.setitem(dataset_metadata, 'TINY', {})

    graphs = read_data('TINY')
    assert graphs.data == [[{1: []}, {}, {}], [{(2, 3), (3, 2)}, {}, {}]]
    assert list(graphs.target) == [7, 9]
    degrees = read_data('TINY', produce_labels_nodes=True, as_graphs=True)
    assert [g.get_labels(purpose='any') for g in degrees.data] == [{1: 0}, {2: 1, 3: 1}]
    assert list(degrees.target) == [7, 9]


def test_dataset_links():
    """The link of a dataset leads to a zip file with exactly the name of the dataset."""
    site = 'https://www.chrsmrrs.com/graphkerneldatasets/'
    links = {name: info['link'] for name, info in dataset_metadata.items()}
    assert links == {name: site + name + '.zip' for name in dataset_metadata}


def test_torch_geometric():
    """Testing Graph object consistency for a torch geometric initialization object."""
    import numpy as np
    try:
        import torch
        from torch_geometric.data import Data
        from torch_geometric.loader import DataLoader
    except ImportError:
        return

    # Single graph
    edge_index = torch.tensor([[0, 1, 1, 2],
                            [1, 0, 2, 1]], dtype=torch.long)
    x = torch.tensor([[1, 0], [0, 1], [0, 1]], dtype=torch.float)
    edge_attr = torch.tensor([[-1.2, 2.5], [0.4, 1.8], 
                            [-2.4, 5.1], [0.4, -2.2]], dtype=torch.float)
    y = torch.tensor([0])

    data = Data(x=x, edge_index=edge_index, edge_attr=edge_attr, y=y)
    
    d = graph_from_torch_geometric(data, node_one_hot=False)
    gs, y = d['graph'], d['y']
    gs.desired_format('adjacency')

    edge_index = np.array(np.nonzero(gs.adjacency_matrix))
    edge_index = torch.from_numpy(edge_index).float()

    x = np.array([gs.node_labels[n] for n in gs.node_labels])
    x = torch.from_numpy(x)
    
    edge_attr = np.array([gs.edge_labels[e] for e in gs.edge_labels])
    edge_attr = torch.from_numpy(edge_attr)
    
    label_f = data.y.item() == y
    edge_f = torch.norm(data.edge_index.float() - edge_index).item() == 0.
    node_f = torch.norm(data.x - x).item() == 0.
    edge_attr_f = torch.norm(data.edge_attr - edge_attr).item() == 0.
    
    assert(label_f and edge_f and node_f and edge_attr_f)

    # Batch of graphs
    edge_index = torch.tensor([[0, 1, 1, 2],
                                [1, 0, 2, 1]], dtype=torch.long)
    x = torch.tensor([[1, 0], [0, 1], [0, 1]], dtype=torch.float)
    edge_attr = torch.tensor([[-1.2, 2.5], [0.4, 1.8], 
                            [-2.4, 5.1], [0.4, -2.2]], dtype=torch.float)
    y = torch.tensor([0])
    g1 = Data(x=x, edge_index=edge_index, edge_attr=edge_attr, y=y)

    edge_index = torch.tensor([[0, 0, 1, 1, 2, 2],
                                [1, 2, 0, 2, 0, 1]], dtype=torch.long)
    x = torch.tensor([[0, 1], [1, 0], [1, 0]], dtype=torch.float)
    edge_attr = torch.tensor([[-0.4, -4.2], [0.2, -1.5], 
                            [2.3, -2.1], [1.8, -0.1],
                            [-3.5, -0.2], [-2.8, 0.1]], dtype=torch.float)

    y = torch.tensor([1])
    g2 = Data(x=x, edge_index=edge_index, edge_attr=edge_attr, y=y)
    
    loader = DataLoader([g1, g2], batch_size=2, shuffle=False)
    for data in loader:
        d = graph_from_torch_geometric(data, node_one_hot=False, edge_one_hot=False)
    
    gs, y = d['graph'], d['y']
    gs[0].desired_format('adjacency')
    gs[1].desired_format('adjacency')

    edge_index = np.array(np.nonzero(gs[0].adjacency_matrix))
    edge_index = torch.from_numpy(edge_index).float()

    x = np.array([gs[0].node_labels[n] for n in gs[0].node_labels])
    x = torch.from_numpy(x)

    edge_attr = np.array([gs[0].edge_labels[e] for e in gs[0].edge_labels])
    edge_attr = torch.from_numpy(edge_attr)

    label_f = g1.y.item() == y[0]
    edge_f = torch.norm(g1.edge_index.float() - edge_index).item() == 0.
    node_f = torch.norm(g1.x - x).item() == 0.
    edge_attr_f = torch.norm(g1.edge_attr - edge_attr).item() == 0.

    assert(label_f and edge_f and node_f and edge_attr_f)

    edge_index = np.array(np.nonzero(gs[1].adjacency_matrix))
    edge_index = torch.from_numpy(edge_index).float()

    x = np.array([gs[1].node_labels[n] for n in gs[1].node_labels])
    x = torch.from_numpy(x)

    edge_attr = np.array([gs[1].edge_labels[e] for e in gs[1].edge_labels])
    edge_attr = torch.from_numpy(edge_attr)

    label_f = g2.y.item() == y[1]
    edge_f = torch.norm(g2.edge_index.float() - edge_index).item() == 0.
    node_f = torch.norm(g2.x - x).item() == 0.
    edge_attr_f = torch.norm(g2.edge_attr - edge_attr).item() == 0.

    assert(label_f and edge_f and node_f and edge_attr_f)


if __name__ == '__main__':
    test_pandas()
    test_networkx()
    test_csv()
    test_KM_Kfold()
    test_torch_geometric()
