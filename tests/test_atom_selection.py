"""Tests for util/atom_selection.py: the EasyHybrid selection criteria for atom indices."""

import os
import sys
from types import SimpleNamespace

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from util import atom_selection as sel  # noqa: E402


def _atom(atom_id, chain, resi, resn, name, symbol):
    return SimpleNamespace(atom_id=atom_id, name=name, symbol=symbol,
                           chain=SimpleNamespace(name=chain),
                           residue=SimpleNamespace(index=resi, name=resn))


@pytest.fixture
def vobject():
    atoms = [
        _atom(0, "A", 1, "ALA", "N", "N"), _atom(1, "A", 1, "ALA", "CA", "C"), _atom(2, "A", 1, "ALA", "HA", "H"),
        _atom(3, "A", 2, "HIS", "N", "N"), _atom(4, "A", 2, "HIS", "CA", "C"), _atom(5, "A", 2, "HIS", "HA", "H"),
        _atom(6, "B", 2, "HIS", "CA", "C"), _atom(7, "B", 15, "HOH", "O", "O"), _atom(8, "B", 16, "HOH", "O", "O"),
    ]
    return SimpleNamespace(atoms={a.atom_id: a for a in atoms})


def test_match_field_values_lists_and_ranges():
    assert sel.match_field("A", "A,B")
    assert sel.match_field("15", "10-20")
    assert sel.match_field("7", "1-5,7,12")
    assert not sel.match_field("6", "1-5,7")
    assert sel.match_field("CA", "CA")
    assert not sel.match_field("ca", "CA")          # case-sensitive


def test_parse_criteria_accepts_spaces_around_equals_and_rejects_bad_keys():
    assert sel.parse_criteria("chain = A  resi=10-20 name=CA") == {"chain": "A", "resi": "10-20", "name": "CA"}
    with pytest.raises(ValueError, match="unknown criterion"):
        sel.parse_criteria("residue=3")
    with pytest.raises(ValueError, match="key=value"):
        sel.parse_criteria("CA")
    with pytest.raises(ValueError, match="no value"):
        sel.parse_criteria("name=")


def test_select_combines_criteria_with_and(vobject):
    atoms = list(vobject.atoms.values())
    ids = [a.atom_id for a in sel.select(atoms, sel.parse_criteria("resn=HIS name=CA"))]
    assert ids == [4, 6]                              # the CA of both HIS residues, in atom_id order
    ids = [a.atom_id for a in sel.select(atoms, sel.parse_criteria("chain=A resi=2"))]
    assert ids == [3, 4, 5]


def test_not_criteria_exclude(vobject):
    atoms = list(vobject.atoms.values())
    ids = [a.atom_id for a in sel.select(atoms, sel.parse_criteria("chain=A not_symbol=H"))]
    assert ids == [0, 1, 3, 4]
    ids = [a.atom_id for a in sel.select(atoms, sel.parse_criteria("not_resn=HOH"))]
    assert 7 not in ids and 8 not in ids and len(ids) == 7


def test_resolve_slots_criteria_one_slot_per_atom(vobject):
    assert sel.resolve_slots("chain=A resi=1 name=CA ; chain=A resn=HIS name=CA", vobject) == [[1], [4]]
    # without chain=A the same HIS CA also matches chain B: the criterion is ambiguous, and the API asks for more
    assert sel.resolve_slots("resn=HIS name=CA", vobject) == [[4, 6]]


def test_resolve_slots_groups_and_plain_indices(vobject):
    assert sel.resolve_slots("chain=A resi=1-2 ; 7-8", vobject) == [[0, 1, 2, 3, 4, 5], [7, 8]]
    assert sel.resolve_slots("1, 4", vobject) == [[1, 4]]


def test_resolve_slots_reports_the_failing_slot(vobject):
    with pytest.raises(ValueError, match="slot 2"):
        sel.resolve_slots("resi=1 ; resi=99", vobject)
    with pytest.raises(ValueError, match="slot 1"):
        sel.resolve_slots("resi=1 foo=2", vobject)


def test_resolve_slots_needs_an_object():
    with pytest.raises(ValueError, match="no object"):
        sel.resolve_slots("resi=1", None)


def test_picked_atoms_keep_the_pick_order_and_skip_empty_slots(vobject):
    atoms = vobject.atoms
    for a in atoms.values():
        a.vm_object = vobject
    vm = SimpleNamespace(picking_selections=SimpleNamespace(
        picking_selections_list=[atoms[4], None, atoms[1], None]))
    assert sel.picked_atoms(vm, vobject) == [4, 1]


def test_viewing_atoms_are_sorted_by_index(vobject):
    atoms = vobject.atoms
    for a in atoms.values():
        a.vm_object = vobject
    selection = SimpleNamespace(selected_atoms=[atoms[5], atoms[1], atoms[3]])   # a list: SimpleNamespace is not hashable
    vm = SimpleNamespace(selections={"sel_00": selection}, current_selection="sel_00")
    assert sel.viewing_atoms(vm, vobject) == [1, 3, 5]


def test_picked_atoms_of_another_object_are_refused(vobject):
    atoms = vobject.atoms
    other = SimpleNamespace(atoms={})
    for a in atoms.values():
        a.vm_object = other
    vm = SimpleNamespace(picking_selections=SimpleNamespace(picking_selections_list=[atoms[0], None, None, None]))
    with pytest.raises(ValueError, match="another object"):
        sel.picked_atoms(vm, vobject)
