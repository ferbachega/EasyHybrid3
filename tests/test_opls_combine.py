"""
Testes de ehbackend.opls.combine: combinar um par Tinker .key/.xyz (formato
usado pelo LigParGen, entre outros) com o conjunto nativo "protein" do
pDynamo, gerando uma pasta nova.

Nao ha nenhum par .key/.xyz real do LigParGen disponivel localmente (ao
contrario do CHARMM, que ja tinha .prm/.psf reais no projeto) -- os
arquivos usados aqui (examples/combine_opls_parameters/, escritos a mao,
seguindo o formato TINKER documentado, estavel ha decadas) usam os simbolos
de tipo REAIS do conjunto nativo "protein" (CT, HC) para testar o caminho de
reaproveitamento, mais um tipo sintetico novo (ZZ) para testar o caminho de
adicao. Precisa ser validado depois com uma molecula real do LigParGen.

Precisam do pDynamo3 (PDYNAMO3_HOME ou ~/programs/pDynamo3); sem ele, os
testes sao pulados.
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

pytest.importorskip("pBabel")
if not os.getenv("PDYNAMO3_PARAMETERS"):
    os.environ["PDYNAMO3_PARAMETERS"] = os.path.join(_PDYNAMO, "parameters")

from ehbackend.opls import combine, prep                         # noqa: E402

_PROTEIN = prep.parameter_set_path("protein")

# . A tiny synthetic fragment (examples/combine_opls_parameters/, see its
#   README.md): C1(CT)-C2(CT), C1 also bonded to Z3 (a brand new "ZZ" type)
#   and two hydrogens (HC); C2 bonded to two more hydrogens (HC) only -- so
#   C2 has exactly 3 neighbours (an out-of-plane candidate centre). CT, HC
#   and the CT-CT/CT-HC/HC-CT-HC/CT-CT-HC terms already exist in pDynamo's
#   native "protein" set (checked by hand against harmonicBondParameters.yaml
#   /harmonicAngleParameters.yaml); ZZ and everything that touches it is
#   brand new.
_EXAMPLES = os.path.join(_REPO_ROOT, "examples", "combine_opls_parameters")
pytestmark = pytest.mark.skipif(not os.path.isdir(_EXAMPLES),
                                reason="example parameter files not in the repository: " + _EXAMPLES)
_KEY_PATH = os.path.join(_EXAMPLES, "ligand.key")
_XYZ_PATH = os.path.join(_EXAMPLES, "ligand.xyz")


@pytest.fixture
def fixture_files():
    return _KEY_PATH, _XYZ_PATH


def _dir_snapshot(path):
    snapshot = {}
    for root, _dirs, files in os.walk(path):
        for name in files:
            full = os.path.join(root, name)
            rel = os.path.relpath(full, path)
            stat = os.stat(full)
            snapshot[rel] = (stat.st_mtime_ns, stat.st_size)
    return snapshot


def test_base_set_is_never_modified(fixture_files, tmp_path):
    key_path, xyz_path = fixture_files
    before = _dir_snapshot(_PROTEIN)
    out_dir = str(tmp_path / "protein_plus_ligand")
    combine.combine_parameters(_PROTEIN, key_path, xyz_path, "LIG", out_dir)
    after = _dir_snapshot(_PROTEIN)
    assert before == after


def test_dry_run_matches_build(fixture_files, tmp_path):
    key_path, xyz_path = fixture_files
    dry = combine.combine_parameters(_PROTEIN, key_path, xyz_path, "LIG", None, dry_run=True)
    out_dir = str(tmp_path / "protein_plus_ligand")
    built = combine.combine_parameters(_PROTEIN, key_path, xyz_path, "LIG", out_dir)
    for key in ("atom_types_added", "atom_types_reused", "bonds_added", "bonds_reused",
                "angles_added", "angles_reused", "dihedrals_added", "outofplane_added",
                "outofplane_reused", "lj_added", "residues_added"):
        assert dry[key] == built[key], key


def test_combine_reuses_native_terms_and_adds_only_new_material(fixture_files, tmp_path):
    key_path, xyz_path = fixture_files
    out_dir = str(tmp_path / "protein_plus_ligand")
    report = combine.combine_parameters(_PROTEIN, key_path, xyz_path, "LIG", out_dir)
    # . Only ZZ is new; CT and HC already exist in "protein".
    assert report["atom_types_added"] == ["ZZ"]
    assert sorted(report["atom_types_reused"]) == ["CT", "HC"]
    assert report["lj_added"] == 1
    # . CT-CT, CT-HC bonds; CT-CT-HC, HC-CT-HC angles all already native ->
    #   reused, not duplicated. Only the CT-ZZ bond and the two ZZ angles
    #   are genuinely new.
    assert report["bonds_added"] == 1
    assert report["bonds_reused"] >= 1
    assert report["bonds_missing"] == []
    assert report["angles_added"] == 2
    assert report["angles_reused"] >= 1
    assert report["angles_missing"] == []
    assert report["residues_added"] == ["LIG"]
    assert report["residues_skipped"] == []
    assert os.path.exists(os.path.join(out_dir, "components", "lig.yaml"))


def test_residue_name_collision_with_existing_component_is_skipped(fixture_files, tmp_path):
    """ pDynamo's native "protein" set has no components/ folder at all
        (OPLS types the 20 standard amino acids by connectivity pattern, not
        a sequence library) -- so the realistic collision case is combining
        a SECOND ligand with the same residue name into an already-extended
        set, which must never overwrite the first one. """
    key_path, xyz_path = fixture_files
    out_dir = str(tmp_path / "protein_plus_lig")
    combine.combine_parameters(_PROTEIN, key_path, xyz_path, "LIG", out_dir)
    with open(os.path.join(out_dir, "components", "lig.yaml")) as handle:
        first_lig = handle.read()
    out_dir_2 = str(tmp_path / "protein_plus_lig_again")
    report = combine.combine_parameters(out_dir, key_path, xyz_path, "LIG", out_dir_2)
    assert report["residues_added"] == []
    assert report["residues_skipped"] == ["LIG"]
    with open(os.path.join(out_dir_2, "components", "lig.yaml")) as handle:
        second_lig = handle.read()
    assert first_lig == second_lig


def test_combined_folder_types_the_fragment_with_no_untyped_atoms(fixture_files, tmp_path):
    from pMolecule.MMModel.MMAtomTyper import MMAtomTyper
    from pMolecule import Sequence, System

    key_path, xyz_path = fixture_files
    out_dir = str(tmp_path / "protein_plus_ligand")
    combine.combine_parameters(_PROTEIN, key_path, xyz_path, "LIG", out_dir)

    mol = combine.ParsedTinkerXYZ(xyz_path)
    atom_paths = [ "A:LIG.1:{}".format(name) for name in mol.names ]
    sequence = Sequence.FromAtomPaths(atom_paths)
    system = System.FromSequence(sequence)
    system.connectivity.BondsFromIterable(mol.bonds())
    system.connectivity.CompleteConnectivity()

    typer = MMAtomTyper.FromPath(out_dir)
    types = [None] * len(system.atoms)
    charges = [0.0] * len(system.atoms)
    untyped = set(system.connectivity.atoms)
    typer.TypeBySequence(system.sequence, types, charges, untyped)
    assert len(untyped) == 0, "atoms left untyped: {}".format(sorted(a.path for a in untyped))
