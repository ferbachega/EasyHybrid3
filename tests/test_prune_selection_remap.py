"""
Teste de util.system_remap aplicado ao fluxo de "Prune System" do EasyHybrid
(src/ehbackend/pDynamo2EasyHybrid/session.py, pDynamoSession.prune_system()).

Antes desta correcao, PruneByAtom() (pDynamo) so copia para o sistema novo os
atributos que sao, eles proprios, objetos pDynamo com um metodo Prune() --
as colecoes e_* do EasyHybrid (regiao QC, atomos fixos, selecoes nomeadas,
restricoes, cores customizadas) sao dicionarios/listas simples e eram
sempre perdidas. Este teste reproduz, sem GUI, a logica de mapeamento
old->new indice que prune_system() agora usa (kept = sorted(set(selection));
mapping = {old: new for new, old in enumerate(kept)}) e confirma que
util.system_remap.remap_session_data() com esse mapeamento preserva
corretamente selecoes/QC/fixos quando os atomos sobrevivem, e descarta so o
que de fato desaparece.

Precisa do pDynamo3 (PDYNAMO3_HOME ou ~/programs/pDynamo3); sem ele, pulado.
"""
import os
import sys

import pytest

_TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.dirname(_TESTS_DIR)
_PDYNAMO = os.environ.get("PDYNAMO3_HOME", os.path.expanduser("~/programs/pDynamo3"))
for _p in (_PDYNAMO, os.path.join(_REPO_ROOT, "src")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

if not os.getenv("PDYNAMO3_PARAMETERS"):
    os.environ["PDYNAMO3_PARAMETERS"] = os.path.join(_PDYNAMO, "parameters")
if not os.getenv("PDYNAMO3_SCRATCH"):
    os.environ["PDYNAMO3_SCRATCH"] = os.path.join(_PDYNAMO, "scratch")

pytest.importorskip("pCore")

import pBabel                                                   # noqa: E402,F401
from pCore import Selection                                    # noqa: E402
from pMolecule import Atom, Bond, System                        # noqa: E402
from pMolecule.Bond import BondType                             # noqa: E402
from pSimulation import PruneByAtom                             # noqa: E402

from util import system_remap                                  # noqa: E402


def _make_chain_system(n):
    """ A linear chain of `n` carbons, atom i bonded to atom i+1. """
    atoms = [Atom.WithOptions(atomicNumber=6, label="C{}".format(i)) for i in range(n)]
    bonds = [Bond.WithNodes(atoms[i], atoms[i + 1], type=BondType.Single) for i in range(n - 1)]
    return System.FromAtoms(atoms, bonds=bonds)


def _prune(old_system, selection):
    """ Mirrors pDynamoSession.prune_system()'s own mapping logic. """
    kept = sorted(set(selection))
    p_selection = Selection.FromIterable(kept)
    new_system = PruneByAtom(old_system, p_selection)
    mapping = {old_index: new_index for new_index, old_index in enumerate(kept)}
    report = system_remap.remap_session_data(old_system, new_system, mapping)
    return new_system, report


def test_selection_fully_kept_when_all_its_atoms_survive():
    old = _make_chain_system(6)
    old.e_selections = {"qc": [1, 2, 3]}
    old.e_qc_table = [1, 2, 3]
    old.e_fixed_table = [0, 5]

    # . Keep atoms 1,2,3,4 (drop 0 and 5) -- the whole "qc" selection and the
    #   whole QC table survive; the fixed table (0 and 5) is entirely lost.
    new, report = _prune(old, [1, 2, 3, 4])

    assert len(new.atoms) == 4
    assert new.e_selections == {"qc": [0, 1, 2]}
    assert new.e_qc_table == [0, 1, 2]
    assert new.e_fixed_table == []
    assert report["selections"]["qc"] == (3, 0)
    assert report["qc"] == (3, 0)
    assert report["fixed"] == (0, 2)


def test_selection_partially_kept_reports_the_loss():
    old = _make_chain_system(6)
    old.e_selections = {"qc": [1, 2, 3, 4]}

    # . Prune away atom 4 (which belonged to "qc") along with atom 5.
    new, report = _prune(old, [0, 1, 2, 3])

    assert new.e_selections == {"qc": [1, 2, 3]}
    assert report["selections"]["qc"] == (3, 1)


def test_selection_entirely_removed_is_dropped():
    old = _make_chain_system(6)
    old.e_selections = {"qc": [4, 5]}

    new, report = _prune(old, [0, 1, 2, 3])

    assert new.e_selections == {}
    assert report["selections"]["qc"] == (0, 2)


def test_new_bond_connectivity_matches_kept_atoms():
    old = _make_chain_system(5)
    # . Prune atoms 0,1,3,4 (drop the middle atom 2) -- the chain splits into
    #   two disconnected pairs, at new positions (0,1) and (2,3).
    new, _report = _prune(old, [0, 1, 3, 4])
    position = {atom: i for i, atom in enumerate(new.atoms)}
    bonds = {tuple(sorted((position[bond.node1], position[bond.node2]))) for bond in new.connectivity.bonds}
    assert bonds == {(0, 1), (2, 3)}
