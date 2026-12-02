"""flip_stereocenters, the 3-group case where the two-ligand group rotates.

That branch set l1idx twice and never l2idx, so its axis used a stale l2idx from an
earlier stereocenter, or raised NameError on the first.
"""
import types

import networkx as nx
import numpy as np
import pandas as pd
import pytest

from htpolynet.core.coordinates import Coordinates
from htpolynet.core.topocoord import TopoCoord


def fake(positions, edges):
    """A stand-in TopoCoord: real Coordinates and homog_trans, a graph for the bonds."""
    g = nx.Graph(edges)
    A = pd.DataFrame({'globalIdx': list(positions), 'atomName': [f'A{i}' for i in positions],
                      'posX': [float(p[0]) for p in positions.values()],
                      'posY': [float(p[1]) for p in positions.values()],
                      'posZ': [float(p[2]) for p in positions.values()]})
    C = Coordinates.__new__(Coordinates)
    C.A = A
    bl = types.SimpleNamespace(graph=lambda: g, partners_of=lambda i: sorted(g.neighbors(i)))
    tc = types.SimpleNamespace(Coordinates=C, Topology=types.SimpleNamespace(bondlist=bl))
    tc.get_R = lambda i: A.loc[A.globalIdx == i, ['posX', 'posY', 'posZ']].values[0].astype(float)
    tc.get_gro_attribute_by_attributes = lambda att, d: A.loc[A.globalIdx == d['globalIdx'], att].values[0]
    return tc


def test_the_two_ligand_group_rotates_about_its_own_ligands():
    # center 0; ligands 1 and 2 share a ring through 5 (group of 3 atoms);
    # ligands 3 and 4 each carry one more atom (6, 7): union of 4 >= 3, so the
    # two-ligand group is the one that rotates, about the axis through 0 and the
    # midpoint of 1 and 2 -- the x axis here -- which swaps 1 and 2.
    pos = {0: (0, 0, 0), 1: (1, 1, 0), 2: (1, -1, 0), 5: (2, 0, 0),
           3: (-1, 0, 1), 4: (-1, 0, -1), 6: (-2, 0, 1), 7: (-2, 0, -1)}
    edges = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 5), (2, 5), (3, 6), (4, 7)]
    tc = fake(pos, edges)
    TopoCoord.flip_stereocenters(tc, [0])
    assert np.allclose(tc.get_R(1), [1, -1, 0])
    assert np.allclose(tc.get_R(2), [1, 1, 0])
    assert np.allclose(tc.get_R(3), [-1, 0, 1])   # the other groups stay put
