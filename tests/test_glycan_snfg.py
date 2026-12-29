"""Tests for util/glycan_snfg.py on a synthetic glycan (no GUI, no pDynamo).

Atoms are minimal stand-ins with the attributes the module reads: name, symbol,
residue (name, index), chain (name) and coords(frame)."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from util import glycan_snfg as gs  # noqa: E402


class FakeAtom:
    def __init__(self, index, name, symbol, resn, resi, xyz, chain="A"):
        self.index = index
        self.name = name
        self.symbol = symbol
        self.residue = SimpleNamespace(name=resn, index=resi)
        self.chain = SimpleNamespace(name=chain)
        self._xyz = np.asarray(xyz, dtype=float)

    def coords(self, frame=None):
        return self._xyz


def sugar_atoms(start, resn, resi, origin, anomeric="C1"):
    """Five-ish atoms: anomeric carbon at origin, a ring carbon and the O atoms O1..O6."""
    ox, oy, oz = origin
    atoms = [
        FakeAtom(start, anomeric, "C", resn, resi, (ox, oy, oz)),
        FakeAtom(start + 1, "C5", "C", resn, resi, (ox + 1.0, oy + 0.5, oz)),
    ]
    for k in range(1, 7):
        atoms.append(FakeAtom(start + 1 + k, "O{}".format(k), "O", resn, resi,
                              (ox - 1.2, oy + 0.3 * k, oz + 0.5)))
    return atoms


class FakeVObject:
    def __init__(self, atoms):
        self.atoms = {a.index: a for a in atoms}


def disaccharide():
    """NAG 2 (reducing end, parent) with its O4 next to the C1 of NAG 1 (child): beta 1-4."""
    parent = sugar_atoms(1, "NAG", 2, (10.0, 0.0, 0.0))
    # the child's C1 is 1.4 A from the parent's O4
    o4 = next(a for a in parent if a.name == "O4")
    child_c1 = o4.coords() + np.array([1.4, 0.0, 0.0])
    child = sugar_atoms(20, "NAG", 1, tuple(child_c1))
    return parent + child


def test_sugar_table_lookup():
    assert gs.sugar_info("nag")[0] == "GlcNAc"
    assert gs.sugar_info("SIA")[3] == "C2"
    assert gs.sugar_info("HOH") is None


def test_disaccharide_linkage_and_tree():
    tree = gs.snfg_tree(FakeVObject(disaccharide()))
    assert len(tree["sugars"]) == 2
    assert len(tree["links"]) == 1
    link = tree["links"][0]
    sugars = tree["sugars"]
    assert sugars[link["parent"]]["resi"] == 2       # the reducing end donates the O
    assert sugars[link["child"]]["resi"] == 1
    assert link["position"] == 4                      # O4 -> 1-4
    assert tree["roots"] == [link["parent"]]
    # the root sits above its child in the 2D layout
    root, child = tree["roots"][0], link["child"]
    assert tree["positions"][root][1] > tree["positions"][child][1]


def test_non_sugar_residues_are_ignored():
    atoms = sugar_atoms(1, "NAG", 2, (0, 0, 0)) + [FakeAtom(50, "O", "O", "HOH", 9, (30, 0, 0))]
    tree = gs.snfg_tree(FakeVObject(atoms))
    assert [s["resn"] for s in tree["sugars"]] == ["NAG"]
    assert tree["links"] == []


def test_sialic_acid_uses_c2_as_anomeric_carbon():
    parent = sugar_atoms(1, "GAL", 5, (0.0, 0.0, 0.0))
    o3 = next(a for a in parent if a.name == "O3")
    sia_atoms = sugar_atoms(20, "SIA", 7, tuple(o3.coords() + np.array([1.3, 0.0, 0.0])),
                            anomeric="C2")
    tree = gs.snfg_tree(FakeVObject(parent + sia_atoms))
    assert len(tree["links"]) == 1
    assert tree["links"][0]["position"] == 3


def test_carbon_colour_groups_use_snfg_colours():
    tree = gs.snfg_tree(FakeVObject(disaccharide()))
    groups = gs.carbon_colour_groups(tree)
    assert len(groups) == 2
    for indexes, colour in groups:
        assert all(i in (1, 2, 20, 21) for i in indexes)
        assert colour == [0.00, 0.56, 0.74]           # GlcNAc blue


def test_diagram_is_written(tmp_path):
    tree = gs.snfg_tree(FakeVObject(disaccharide()))
    out = gs.draw_diagram(tree, str(tmp_path / "glycan.png"))
    assert os.path.getsize(out) > 1000
    with open(out, "rb") as handle:
        assert handle.read(8) == b"\x89PNG\r\n\x1a\n"
