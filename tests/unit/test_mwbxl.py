"""mwbxl: monomer counts between crosslinks."""
import networkx as nx
import pytest

from htpolynet.analysis.utils import mwbxl


def chain(G, start, names):
    """Adds a path of molecules; returns their node ids."""
    ids = list(range(start, start + len(names)))
    for i, n in zip(ids, names):
        G.add_node(i, molecule_name=n)
    G.add_edges_from(zip(ids, ids[1:]))
    return ids


def test_bridges_of_every_length_are_counted_including_the_longest():
    G = nx.Graph()
    chain(G, 0, ['GMA', 'STY', 'GMA'])                 # bridge of 1
    chain(G, 10, ['GMA', 'STY', 'STY', 'STY', 'GMA'])  # bridge of 3
    df = mwbxl(G)
    assert dict(zip(df['n'], df['counts'])) == {0: 0, 1: 1, 2: 0, 3: 1}


def test_a_singleton_reads_its_own_node():
    """A one-monomer component used to take the graph's first node's neighbor count."""
    G = nx.Graph()
    chain(G, 0, ['GMA', 'STY'])                         # dangling STY, neighbor_count 1
    chain(G, 10, ['GMA', 'STY', 'GMA'])                 # bridging STY, neighbor_count 2
    df = mwbxl(G)
    assert dict(zip(df['n'], df['counts']))[1] == 1


def test_no_bridges_gives_an_empty_frame():
    G = nx.Graph()
    chain(G, 0, ['GMA', 'STY'])
    assert mwbxl(G).empty


def test_a_graph_without_the_crosslinker_is_refused():
    G = nx.Graph()
    chain(G, 0, ['DGE', 'PAC'])
    with pytest.raises(ValueError, match='no GMA'):
        mwbxl(G)
