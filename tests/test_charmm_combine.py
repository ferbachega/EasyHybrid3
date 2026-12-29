"""
Testes de ehbackend.charmm.combine: combinar um par externo .prm/.psf (formato
CHARMM) com o conjunto nativo c36a2 do pDynamo, gerando uma pasta nova.

Usa pares .prm/.psf reais ja existentes no projeto
(examples/dyff_eh_namd_export/output/{theophylline,valacyclovir}/*.{prm,psf},
gerados pelo proprio exportador DYFF->NAMD do EasyHybrid em formato CHARMM
genuino) -- nao precisa de nenhum arquivo externo (CGenFF/ParamChem) para
validar o pipeline.

Precisam do pDynamo3 (PDYNAMO3_HOME ou ~/programs/pDynamo3); sem ele, os
testes sao pulados.
"""
import filecmp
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

from ehbackend.charmm import combine, prep                       # noqa: E402

_EXAMPLES = os.path.join(_REPO_ROOT, "examples", "combine_charmm_parameters")
pytestmark = pytest.mark.skipif(not os.path.isdir(_EXAMPLES),
                                reason="example parameter files not in the repository: " + _EXAMPLES)
THEOPHYLLINE_PSF = os.path.join(_EXAMPLES, "theophylline.psf")
THEOPHYLLINE_PRM = os.path.join(_EXAMPLES, "theophylline.prm")
VALACYCLOVIR_PSF = os.path.join(_EXAMPLES, "valacyclovir.psf")
VALACYCLOVIR_PRM = os.path.join(_EXAMPLES, "valacyclovir.prm")

_C36A2 = prep.parameter_set_path("c36a2")


def _dir_snapshot(path):
    """ ( relative path -> mtime+size ) for every file under `path`, to
        confirm the base set is never touched in place. """
    snapshot = {}
    for root, _dirs, files in os.walk(path):
        for name in files:
            full = os.path.join(root, name)
            rel = os.path.relpath(full, path)
            stat = os.stat(full)
            snapshot[rel] = (stat.st_mtime_ns, stat.st_size)
    return snapshot


def test_base_set_is_never_modified(tmp_path):
    before = _dir_snapshot(_C36A2)
    out_dir = str(tmp_path / "c36a2_plus_theophylline")
    combine.combine_parameters(_C36A2, [THEOPHYLLINE_PRM], THEOPHYLLINE_PSF, out_dir)
    after = _dir_snapshot(_C36A2)
    assert before == after


def test_theophylline_dry_run_matches_build(tmp_path):
    dry = combine.combine_parameters(_C36A2, [THEOPHYLLINE_PRM], THEOPHYLLINE_PSF, None, dry_run=True)
    out_dir = str(tmp_path / "c36a2_plus_theophylline")
    built = combine.combine_parameters(_C36A2, [THEOPHYLLINE_PRM], THEOPHYLLINE_PSF, out_dir)
    for key in ("atom_types_added", "bonds_added", "angles_added", "dihedrals_added",
                "ureybradleys_added", "lj_added", "residues_added"):
        assert dry[key] == built[key], key


def test_theophylline_combine_adds_new_material(tmp_path):
    out_dir = str(tmp_path / "c36a2_plus_theophylline")
    report = combine.combine_parameters(_C36A2, [THEOPHYLLINE_PRM], THEOPHYLLINE_PSF, out_dir)
    # . 21 atoms, all with brand-new DYFF-style type labels (D0..DK): every
    #   one of them must be new (none already in c36a2).
    assert len(report["atom_types_added"]) == 21
    assert report["atom_types_reused"] == []
    assert report["lj_added"] == 21
    assert report["bonds_added"] > 0
    assert report["angles_added"] > 0
    assert report["dihedrals_added"] > 0
    assert report["residues_added"] == ["LIG"]
    assert report["residues_skipped"] == []
    # . Key safety regression: theophylline.prm has psi0 = 180 deg on every
    #   improper (not planar in pDynamo's zero-equilibrium convention) --
    #   none of them may be silently converted. (The 24 raw CHARMM IMPROPERS
    #   lines collapse to 8 unique pDynamo out-of-plane keys -- CHARMM lists
    #   all 3 cyclic-permutation variants per centre explicitly, which is
    #   exactly what pDynamo's own Wilson-angle formalism generates itself
    #   from a single entry.)
    assert report["impropers_converted"] == []
    assert len(report["impropers_needs_review"]) == 8
    assert all(abs(entry["psi0"] - 180.0) < 1.0e-6 for entry in report["impropers_needs_review"])


def test_combined_folder_is_valid_and_additive(tmp_path):
    import yaml
    out_dir = str(tmp_path / "c36a2_plus_theophylline")
    combine.combine_parameters(_C36A2, [THEOPHYLLINE_PRM], THEOPHYLLINE_PSF, out_dir)
    # . Everything c36a2 already had is still there (re-serialized, so not
    #   necessarily byte-identical text, but every original row survives).
    for filename in combine._FILES.values():
        base_file = os.path.join(_C36A2, filename)
        if not os.path.exists(base_file):
            continue
        new_file = os.path.join(out_dir, filename)
        assert os.path.exists(new_file)
        with open(base_file) as handle:
            base_rows = yaml.safe_load(handle).get("Parameter Values", [])
        with open(new_file) as handle:
            new_rows = yaml.safe_load(handle).get("Parameter Values", [])
        assert len(new_rows) >= len(base_rows)
        for row in base_rows:
            assert row in new_rows
    assert os.path.exists(os.path.join(out_dir, "components", "lig.yaml"))
    assert prep.validate_parameter_set_folder(out_dir) == (True, "ok")


def test_combined_folder_types_a_system_built_from_the_psf(tmp_path):
    """ A system built straight from the PSF's own sequence should type
        fully for bonds/angles/dihedrals/LJ against the combined folder
        (impropers are expected to be simply absent, not a crash). """
    from pMolecule.MMModel.MMAtomTyper import MMAtomTyper
    from pMolecule import System
    out_dir = str(tmp_path / "c36a2_plus_theophylline")
    combine.combine_parameters(_C36A2, [THEOPHYLLINE_PRM], THEOPHYLLINE_PSF, out_dir)

    from pBabel import CHARMMPSFFileReader
    raw_reader = CHARMMPSFFileReader.FromPath(THEOPHYLLINE_PSF)
    raw_reader.Parse(isXPLOR=True)
    sequence = raw_reader.ToSequence()
    system = System.FromSequence(sequence)

    typer = MMAtomTyper.FromPath(out_dir)
    types = [None] * len(system.atoms)
    charges = [0.0] * len(system.atoms)
    untyped = set(system.connectivity.atoms)
    typer.TypeBySequence(system.sequence, types, charges, untyped)
    assert len(untyped) == 0, "atoms left untyped: {}".format(sorted(a.path for a in untyped))


def test_valacyclovir_residue_name_collides_with_native_val(tmp_path):
    """ valacyclovir.psf happens to use resname 'VAL' -- which already
        exists in c36a2 as the amino acid valine. This must be detected
        and the PSF's residue skipped, never silently overwritten. """
    out_dir = str(tmp_path / "c36a2_plus_valacyclovir")
    report = combine.combine_parameters(_C36A2, [VALACYCLOVIR_PRM], VALACYCLOVIR_PSF, out_dir)
    assert report["residues"] == ["VAL"]
    assert report["residues_added"] == []
    assert report["residues_skipped"] == ["VAL"]
    with open(os.path.join(_C36A2, "components", "val.yaml")) as handle:
        native_val = handle.read()
    with open(os.path.join(out_dir, "components", "val.yaml")) as handle:
        combined_val = handle.read()
    assert native_val == combined_val
