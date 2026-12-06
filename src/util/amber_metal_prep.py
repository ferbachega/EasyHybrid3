#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: amber_metal_prep
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
"""
amber_metal_prep
================

Pure-Python (no GTK) backend for "Prepare AMBER System (Metalloprotein)":
turns a metal site that plain AMBER/tleap has no parameters for into a
small set of extra files (.mol2 + .frcmod) that util/tleap_runner.py's
`extra_files`/`bonds` already know how to consume, using the same
force-field-agnostic building blocks the "Prepare DYFF System" dialog
uses under the hood (src/dyff-1.0eh/pdynamo/{dyff_prep,subsystem,
seminario,esp_charges}.py -- none of those four modules are actually
DYFF-specific; only dyff_prep.build()'s very last few lines (DYFF type
overrides) are, and this module never reaches them).

Two models per metal site (same choice "Prepare DYFF System" offers):

  - "ionic": the metal keeps its crystallographic position as one of
    AMBER's own standard ions (atomic_ions.lib + a Li & Merz 12-6
    frcmod already shipped with AmberTools) -- a point charge with
    Lennard-Jones, no bonds. Only available for the elements/oxidation
    states AMBER ships (see TRANSITION_METAL_IONS and tleap_runner's
    own COMMON_CATIONS for Mg/Ca).

  - "bonded": explicit metal-donor bonds (tleap `bond` command, same
    mechanism as a disulfide bridge) plus BOND/ANGLE force constants
    fit from a QM Hessian on a capped metal+donor fragment (modified
    Seminario -- "the method behind AMBER's MCPB.py", per
    pdynamo.seminario's own docstring) and a RESP-fit charge on the
    metal atom (pdynamo.esp_charges, xTB or ORCA backend). The metal
    gets a brand-new one-atom AMBER residue/atom type; the donor atoms
    KEEP their standard protein force-field type and charge unchanged
    (same simplification "Prepare DYFF System" makes for anything
    covalently tied to the rest of the structure: only the new atom's
    own parameters are computed, nothing already in ff14SB/ff19SB is
    touched or re-fit).

    The donor atoms' own AMBER atom types (needed to write correct
    BOND/ANGLE lines) are not guessed from a hardcoded table -- they
    are read back from a throwaway tleap pass on the very same
    exported PDB (protein force field only, metal residue present but
    unparametrized) via derive_atom_types()/parse_prmtop_atom_types().
    This self-corrects for whatever protonation tautomer tleap's own
    residue templates actually assigned (e.g. HID vs HIE), which a
    fixed lookup table could not.
"""

import os
import re
import shutil
import subprocess
import tempfile

import numpy as np


# =============================================================================
#  Element data
# =============================================================================

# Atomic masses for the metals "Prepare DYFF System" already has default
# charge/multiplicity tables for (pdynamo.dyff_prep.METALS) -- not meant to
# be exhaustive, just enough to write a MASS line without an extra lookup.
ELEMENT_MASS = {
    "H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06, "P": 30.974,
    "Mg": 24.305, "Ca": 40.078, "Zn": 65.38, "Cu": 63.546, "Fe": 55.845,
    "Mn": 54.938, "Ni": 58.693, "Co": 58.933, "Cd": 112.41, "Hg": 200.59,
    "Mo": 95.95, "W": 183.84, "V": 50.942, "Cr": 51.996, "Pt": 195.08,
    "Ag": 107.87, "Au": 196.97,
}

# PDB/AMBER atom name actually expected in atomic_ions.lib, the lib's own
# unit name (what the matching frcmod.ions234lm_126_<water>'s MASS/NONBON
# sections key their lines on), and the oxidation state it corresponds to.
# Checked directly against $AMBERHOME/dat/leap/lib/atomic_ions.lib on this
# machine (AmberTools25) -- NOT the same string as the element symbol for
# Fe2+ ("FE2", to tell it apart from Fe3+'s plain "FE").
TRANSITION_METAL_IONS = {
    ("Zn", 2): ("ZN",  "Zn2+", 2),
    ("Cu", 2): ("CU",  "Cu2+", 2),
    ("Mn", 2): ("MN",  "Mn2+", 2),
    ("Ni", 2): ("NI",  "Ni2+", 2),
    ("Co", 2): ("CO",  "Co2+", 2),
    ("Cd", 2): ("CD",  "Cd2+", 2),
    ("Fe", 2): ("FE2", "Fe2+", 2),
    ("Fe", 3): ("FE",  "Fe3+", 3),
}

HESSIAN_METHODS = ("GFN2-xTB", "g-xTB", "ORCA (DFT)")
CHARGE_ENGINES  = ("xTB", "ORCA")

# . a Seminario angle force constant this soft at a metal centre is known
#   (pdynamo.seminario.drop_metal_centered_angles' own finding, 1ZNF Zn
#   Cys2His2: fits came out ~100-150 kJ/mol/rad^2 = ~24-36 kcal/mol/rad^2,
#   too soft to hold the site's geometry once the rest of the protein is
#   back in the system) to not be trustworthy as-is for a donor-M-donor
#   angle; AMBER has no DYFF-style geometry-based fallback mechanism, so
#   this module substitutes a literature-typical metal-site angle force
#   constant instead of the raw (too-soft) fit, and flags it in the report.
METAL_ANGLE_K_FLOOR_KCAL    = 30.0     # kcal/mol/rad^2 -- below this, distrust the fit
METAL_ANGLE_K_FALLBACK_KCAL = 50.0     # kcal/mol/rad^2 -- generic chelate-site default

KJ_PER_A2_TO_KCAL_PER_A2 = 1.0 / 4.184     # same unit factor for both bonds and angles


def _element_symbol(atomic_number):
    from pScientific import PeriodicTable
    return PeriodicTable.Symbol(int(atomic_number))


# =============================================================================
#  Ordinary ligands / non-standard residues -- antechamber (AM1-BCC/gaff2)
# =============================================================================

def ligand_atom_groups(vobject, names):
    """ { residue_name: [atom_index, ...] } -- the FIRST occurrence (in
        atom order) of each residue name in `names` found on `vobject`,
        grouped by (residue.name, residue.index). Used to pick one
        representative instance of a ligand to parametrize with
        antechamber; every OTHER residue of the same name reuses the
        same .mol2/.frcmod (tleap matches by residue name, same
        mechanism relied on throughout this module). """
    names = {n.strip().upper() for n in names}
    groups = {}
    order = []
    for index in sorted(vobject.atoms):
        atom = vobject.atoms[index]
        name = atom.residue.name.strip().upper()
        if name not in names:
            continue
        key = (name, atom.residue.index)
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(index)
    picked = {}
    for name, residue_index in order:
        if name not in picked:
            picked[name] = groups[(name, residue_index)]
    return picked


def write_ligand_subset_pdb(vobject, atom_indices, residue_name, output_path, frame=-1):
    """ A standalone PDB of just `atom_indices` (one ligand instance cut
        out of a larger vobject), for antechamber -- over a SUBSET of a
        vobject's atoms instead of a whole one (unlike
        util/antechamber_runner.write_ligand_pdb, which assumes the whole
        vobject IS the ligand; that does not hold for a ligand embedded
        in a protein).

        Keeps each atom's OWN name whenever it already fits the PDB
        format's 4-character atom-name column (true for any name that
        came from parsing a real PDB file, since the format itself never
        allows more -- confirmed on 5P21/GNP: PG, O1G, O5', N3B, ...).
        This matters here in a way it does not for write_ligand_pdb's
        single-ligand case: the resulting .mol2/.frcmod get loaded
        (loadmol2/loadamberparams) ALONGSIDE the separately-exported
        full-structure PDB (export_special_PDB, which also writes each
        atom's own .name) when tleap builds the real system -- tleap
        matches a residue's atoms to its loaded template BY NAME, so a
        renamed ligand here while the main PDB keeps the original names
        makes every single atom in the ligand look "missing" from the
        template (tleap invents garbage coordinates for them, visible as
        multi-angstrom "warning" bonds in leap.log) while the main PDB's
        REAL atoms are rejected as untyped ("Atom ... does not have a
        type") at saveamberparm -- found at scale on a real run (5P21,
        2026-11-22): every one of GNP's 32 atoms affected. Only falls
        back to a synthetic per-element name (same scheme
        write_ligand_pdb uses, and for the same reason: antechamber's PDB
        reader is column-strict) for a name that is empty, too long, or
        a duplicate within this residue -- a vismol-internal name that
        did not come from a real PDB, which export_special_PDB would
        have the identical problem with regardless of what this function
        does. """
    element_counts = {}
    used_names = set()
    lines = []
    for serial, index in enumerate(atom_indices):
        atom = vobject.atoms[index]
        element = (atom.symbol or "X").strip() or "X"
        original_name = (atom.name or "").strip()
        if original_name and len(original_name) <= 4 and original_name not in used_names:
            atom_name = original_name
        else:
            element_counts[element] = element_counts.get(element, 0) + 1
            atom_name = (element + str(element_counts[element]))[:4]
        used_names.add(atom_name)
        x, y, z = atom.coords(frame)
        lines.append(
            "{:<6s}{:5d} {:<4s} {:3s} {:1s}{:>4s}    {:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}          {:<4s}\n".format(
                "HETATM", serial + 1, atom_name, residue_name[:3], "A", "1", x, y, z, 1.0, 1.0, element))
    with open(output_path, "w") as pdb_file:
        pdb_file.writelines(lines)
        pdb_file.write("TER\n")


# =============================================================================
#  Structure analysis / raw-PDB preparation -- thin wrappers over dyff_prep
# =============================================================================

def analyze_structure(system):
    """ Structural analysis (chain breaks, disulfides, truncated residues,
        covalent caps, ligands, metal sites with donors + default charge/
        multiplicity) -- pdynamo.dyff_prep.analyze(), unchanged. Pure
        structural/chemical perception: nothing AMBER- or DYFF-specific
        about the result itself (only dyff_prep's own per-element default
        charge/multiplicity guesses, same as "Prepare DYFF System" shows).
    """
    from pdynamo import dyff_prep as DP
    return DP.analyze(system)


def prepare_structure(info, label=None, complete_truncated=True, ph=7.4, random_seed=1):
    """ ( system, report ) -- a clean, fully-bonded, all-hydrogen pDynamo
        System (metal-donor bonds already included for "bonded" sites,
        from DP.build()'s own model.MakeBonds() step) + a report with
        report["metal_sites"] giving, per site, the FINAL system atom
        index of the metal and of every donor (["metal_index"],
        ["donors"][k]["index"]/["bonded"]).

        DP.build() itself does not do any DYFF typing -- only its very
        last two report entries ("type_overrides", "hapto_sites") are
        DYFF-specific, and this module never reads them. info must have
        had apply_site_protonation() already applied (same as "Prepare
        DYFF System" -- done here, not left to the caller, since both
        tools need it right before build() either way).
    """
    from pdynamo import dyff_prep as DP
    DP.apply_site_protonation(info)
    return DP.build(info, label=label, complete_truncated=complete_truncated, ph=ph, random_seed=random_seed)


# =============================================================================
#  QM fragment around a metal site
# =============================================================================

def metal_fragment(system, metal_index, donor_indices, shell=1):
    """ Capped QM fragment around the metal + its bonded donor atoms --
        pdynamo.subsystem.build_subsystem(), unchanged (graph-only, metal-
        aware: never caps a donor atom in place of its metal, never cuts a
        ring/aromatic/multiple bond). `system` must already have real
        connectivity (system.connectivity.bonds with BondType) -- true for
        whatever prepare_structure() just returned.

        Returns build_subsystem's own dict: atoms (parent indices),
        parent_index, atomic_numbers, coordinates, bonds (subsystem
        indices), selection_local, charge, n_caps, whole.
    """
    from pdynamo import subsystem as SS
    atomic_numbers = [int(a.atomicNumber) for a in system.atoms]
    coordinates = np.array([[system.coordinates3[i, k] for k in range(3)] for i in range(len(system.atoms))])
    bonds = [(int(b.node1.index), int(b.node2.index), int(b.type.bondOrder), bool(b.isAromatic))
             for b in system.connectivity.edges]
    formal_charges = [int(getattr(a, "formalCharge", 0) or 0) for a in system.atoms]
    selection = [int(metal_index)] + [int(i) for i in donor_indices]
    return SS.build_subsystem(atomic_numbers, coordinates, bonds, selection, shell=shell, formal_charges=formal_charges)


# =============================================================================
#  QM Hessian
# =============================================================================

def run_hessian(fragment, method, charge, multiplicity, workdir, xtb_command=None,
                 orca_command=None, fixed=None, log_dir=None):
    """ ( optimized coordinates (fragment order), Hessian kJ/mol/A^2 ) for
        `method` in HESSIAN_METHODS. fixed: subsystem atom indices to hold
        in place (the caps, same reasoning as pdynamo.seminario.xtb_hessian's
        own docstring -- a multi-dentate site anchored by the rest of the
        structure can otherwise drift before the Hessian is taken).
    """
    from pdynamo import seminario as SM
    symbols = [_element_symbol(z) for z in fragment["atomic_numbers"]]
    coordinates = fragment["coordinates"]
    if method == "ORCA (DFT)":
        return _orca_hessian(symbols, coordinates, charge, multiplicity, workdir,
                              orca_command=orca_command, fixed=fixed)
    gfn = "gxtb" if method == "g-xTB" else 2
    xyz, hessian, _freqs = SM.xtb_hessian(symbols, coordinates, charge=charge, multiplicity=multiplicity,
                                           gfn=gfn, xtb=xtb_command, fixed=fixed, log_dir=log_dir)
    return xyz, hessian


def _orca_hessian(symbols, coordinates, charge, multiplicity, workdir, orca_command=None, fixed=None, keywords=None):
    """ ORCA "! Opt Freq" on the fragment -> ( optimized coordinates A,
        Hessian kJ/mol/A^2 ). Not reachable from a Hessian-method combo
        unless the user explicitly picks "ORCA (DFT)" -- slower and
        heavier than the xTB path, offered for a more rigorous bonded-site
        parametrization when the extra cost is worth it.

        Parses ORCA's own output directly (job.xyz for the optimized
        geometry, job.hess for the Hessian) rather than through
        pBabel.ORCAHessianFileReader: confirmed on a real ORCA 6.1.0 run
        (2026-11-21) that reader's ParseHessian() hardcodes 6-column
        blocks, but this ORCA version writes 5-column blocks (and has no
        "$atoms" section at all any more) -- it silently gives up
        (self.data ends up with no "Hessian" key at all) rather than
        raising, so this is read directly here instead of depending on
        that reader for an ORCA version it does not actually support.

        keywords: ORCA route line, default a small/fast DFT level
        appropriate for a transition-metal fragment.
    """
    if orca_command is None:
        orca_command = shutil.which("orca")
    if not orca_command:
        raise RuntimeError("orca was not found.")
    keywords = keywords or "! B3LYP def2-SVP D3BJ Opt Freq"
    tmp = tempfile.mkdtemp(prefix="orca_hessian_")
    try:
        constraints = ""
        if fixed:
            cons = "\n".join("    {{ C {} C }}".format(int(i)) for i in sorted(fixed))
            constraints = "%geom\n  Constraints\n{}\n  end\nend\n".format(cons)
        lines = [keywords, "%pal nprocs 2 end", constraints,
                 "* xyz {} {}".format(int(charge), int(multiplicity))]
        for s, p in zip(symbols, coordinates):
            lines.append("{} {:.8f} {:.8f} {:.8f}".format(s, *p))
        lines.append("*")
        input_path = os.path.join(tmp, "job.inp")
        with open(input_path, "w") as handle:
            handle.write("\n".join(lines) + "\n")
        result = subprocess.run([orca_command, "job.inp"], cwd=tmp, capture_output=True, text=True, timeout=14400)
        out_path = os.path.join(tmp, "job.out")
        with open(out_path, "w") as handle:
            handle.write(result.stdout + result.stderr)
        xyz_path = os.path.join(tmp, "job.xyz")
        hess_path = os.path.join(tmp, "job.hess")
        if not (os.path.isfile(xyz_path) and os.path.isfile(hess_path)):
            raise RuntimeError("ORCA did not produce job.xyz/job.hess:\n" + (result.stdout + result.stderr)[-800:])
        xyz = _read_orca_xyz(xyz_path, len(symbols))
        hessian = _read_orca_hessian(hess_path, len(symbols))
        return xyz, hessian
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _read_orca_xyz(path, n_atoms):
    """ Optimized Cartesian coordinates (A) from ORCA's own plain-XYZ
        output (job.xyz: atom count, a comment line, then "symbol x y z"
        per atom -- already in Angstrom, ORCA's standard .xyz convention,
        unlike its .hess file's atomic units). """
    with open(path) as handle:
        lines = handle.readlines()
    return np.array([[float(x) for x in line.split()[1:4]] for line in lines[2:2 + n_atoms]])


def _read_orca_hessian(path, n_atoms):
    """ The ( 3N, 3N ) Cartesian Hessian (hartree/bohr^2 -> kJ/mol/A^2)
        from ORCA's own ".hess" text format, parsed directly rather than
        through pBabel.ORCAHessianFileReader (see _orca_hessian()'s
        docstring for why -- that reader assumes a fixed 6-column block
        width this ORCA version does not use). Column-block width is read
        from each block's own header row instead of assumed, so this
        does not depend on which width a given ORCA version happens to
        use. """
    from pdynamo import seminario as SM
    with open(path) as handle:
        lines = handle.readlines()
    start = next(i for i, l in enumerate(lines) if l.strip() == "$hessian") + 1
    n = int(lines[start].strip())
    if n != 3 * n_atoms:
        raise ValueError("job.hess declares a {}x{} Hessian, expected {}x{} for {} atoms.".format(
            n, n, 3 * n_atoms, 3 * n_atoms, n_atoms))
    hessian = np.zeros((n, n))
    row = start + 1
    done_columns = 0
    while done_columns < n:
        header_columns = [int(x) for x in lines[row].split()]
        width = len(header_columns)
        row += 1
        for r in range(n):
            tokens = lines[row].split()
            values = [float(x) for x in tokens[1:1 + width]]
            for k, c in enumerate(header_columns):
                hessian[r, c] = values[k]
            row += 1
        done_columns += width
    return hessian * SM.HARTREE_PER_BOHR2_TO_KJ_PER_A2


# =============================================================================
#  Bond/angle force constants -> AMBER frcmod lines
# =============================================================================

def metal_bond_angle_terms(hessian, coordinates, bonds, metal_local_index, donor_local_indices):
    """ ( bond_terms, angle_terms, warnings ). bonds: subsystem bonds as
        (a, b, order, aromatic) (fragment["bonds"]) -- only the pairs
        [(a, b)] are used by modified Seminario itself.

        bond_terms: [ (other_local_index, r0_A, K_kcal_per_A2) ] -- one per
            metal-donor bond (the metal's own local index is implicit,
            given separately to write_metal_frcmod()).
        angle_terms: [ (a_local, b_local, c_local, theta0_deg, K_kcal_per_rad2,
            is_default) ] -- every angle that has the metal in ANY of the
            three positions: b_local == metal_local_index for a donor-M-
            donor angle (the one that can get the is_default fallback,
            see below), or a_local/c_local == metal_local_index for a
            donor-centred angle M-donor-X. Only angles touching the metal
            are reported -- the donors' own existing angles with the rest
            of their residue are untouched, same simplification used for
            charges.
    """
    from pdynamo import seminario as SM
    plain_bonds = [(int(a), int(b)) for a, b, *_ in bonds]
    bond_k = SM.bond_constants(hessian, coordinates, plain_bonds)
    angle_k = SM.angle_constants(hessian, coordinates, plain_bonds)
    warnings = []

    bond_terms = []
    for (a, b), (r0, k) in bond_k.items():
        if metal_local_index not in (a, b):
            continue
        other = b if a == metal_local_index else a
        K = (k / 2.0) * KJ_PER_A2_TO_KCAL_PER_A2
        bond_terms.append((other, round(r0, 4), round(K, 2)))

    angle_terms = []
    for (a, b, c), (theta0, k) in angle_k.items():
        if metal_local_index not in (a, b, c):
            continue
        K = (k / 2.0) * KJ_PER_A2_TO_KCAL_PER_A2
        theta0_deg = round(np.degrees(theta0), 2)
        is_default = False
        if b == metal_local_index and K < METAL_ANGLE_K_FLOOR_KCAL:
            # . donor-M-donor angle, fit too soft to trust (see module docstring) --
            #   substitute a generic chelate-site default, flagged, not the raw fit.
            warnings.append(
                "donor-metal-donor angle (local atoms {}-{}-{}): QM fit {:.1f} kcal/mol/rad^2, below the "
                "{:.0f} reliability floor -- using the default {:.0f} kcal/mol/rad^2 instead (flagged, "
                "not QM-derived).".format(a, b, c, K, METAL_ANGLE_K_FLOOR_KCAL, METAL_ANGLE_K_FALLBACK_KCAL))
            K = METAL_ANGLE_K_FALLBACK_KCAL
            is_default = True
        angle_terms.append((a, b, c, theta0_deg, round(K, 2), is_default))

    return bond_terms, angle_terms, warnings


# =============================================================================
#  RESP/ESP charge of the metal atom
# =============================================================================

def metal_resp_charge(fragment, metal_local_index, charge, multiplicity, engine="xTB",
                       level=None, workdir=None):
    """ ( charge (e), rrms ) -- the metal atom's own fitted RESP charge
        (AMBER's 2-stage RESP, "resp2") from an ESP computed on the whole
        capped fragment (pdynamo.esp_charges.compute_esp_charges). Donor
        atoms keep their standard protein force-field charges untouched
        (see module docstring) -- only this one number is used from the fit.
    """
    from pdynamo import esp_charges as EC
    level = level or ("GFN2-xTB" if engine.lower().startswith("x") else "HF/6-31G*")
    plain_bonds = [(int(a), int(b)) for a, b, *_ in fragment["bonds"]]
    result = EC.compute_esp_charges(
        fragment["atomic_numbers"], fragment["coordinates"], bonds=plain_bonds,
        charge=charge, multiplicity=multiplicity, level=level,
        engine="xtb" if engine.lower().startswith("x") else "orca", log_dir=workdir)
    resp = result["resp2"]
    return float(resp["charges"][metal_local_index]), float(resp["rrms"])


# =============================================================================
#  Donor atom types -- read back from a throwaway tleap pass (no guessing)
# =============================================================================

def parse_prmtop_atom_types(top_path):
    """ [ amber_atom_type, ... ] in the TOPOLOGY's own atom order, read
        from a standard AMBER topology's "%FLAG AMBER_ATOM_TYPE" section.
        Plain text parsing -- no AMBER topology library dependency needed
        for just this one field. NOT the same order as the input PDB:
        tleap keeps residues in the same count/sequence but reorders the
        atoms WITHIN each residue to its own library template order
        (confirmed on a real tleap run, 1ZNF, 2026-11-21) -- see
        derive_atom_types()/pdb_residue_sequence() for how this module
        still matches a specific PDB atom to its topology entry. """
    return _read_prmtop_flag(top_path, "AMBER_ATOM_TYPE")


def parse_prmtop_atom_names(top_path):
    """ Same as parse_prmtop_atom_types() but for "%FLAG ATOM_NAME". """
    return _read_prmtop_flag(top_path, "ATOM_NAME")


def parse_prmtop_residue_pointers(top_path):
    """ [ 1-based ATOM index where each residue starts, ... ] from
        "%FLAG RESIDUE_POINTER" (format 10I8) -- residue r's atoms span
        pointer[r]..pointer[r+1]-1 (1-based; the last residue runs to
        NATOM). Integer width read from the section's own %FORMAT line
        (8, not 4 -- unlike the a4 text fields _read_prmtop_flag's other
        callers use), so this shares that helper rather than hardcoding
        a second chunk width. """
    return [int(v) for v in _read_prmtop_flag(top_path, "RESIDUE_POINTER")]


def _read_prmtop_flag(top_path, flag):
    with open(top_path) as handle:
        text = handle.read()
    match = re.search(r"%FLAG\s+" + re.escape(flag) + r"\s*\n%FORMAT\(\s*\d*[a-zA-Z]+(\d+)[^)]*\)\s*\n"
                       r"((?:.*\n)*?)(?=%FLAG|\Z)", text)
    if not match:
        raise ValueError("{} not found in {}".format(flag, top_path))
    width = int(match.group(1))
    body = match.group(2)
    values = []
    for line in body.splitlines():
        values += [line[i:i + width].strip() for i in range(0, len(line), width) if line[i:i + width].strip()]
    return values


def pdb_residue_sequence(pdb_path):
    """ { flat_atom_index (0-based): residue_position (1-based) }, residue
        boundaries detected by a change in the raw (resname, chain+resSeq+
        icode) text block between consecutive ATOM/HETATM lines -- not by
        parsing chain/resSeq as separate fixed columns, which a one-atom
        metal "residue" can break (see insert_ter_before_atoms()'s
        docstring: export_special_PDB() has been observed writing a
        WIDER-than-standard chain-ID field for one, shifting every column
        after it on that one line). This matches tleap's own residue
        COUNT and ORDER (confirmed: it never drops, adds or reorders
        residues, only atoms within one -- see derive_atom_types()). """
    with open(pdb_path) as handle:
        lines = handle.readlines()
    out = {}
    flat_index = 0
    residue_position = 0
    previous_key = None
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            key = (line[17:20], line[20:27])
            if key != previous_key:
                residue_position += 1
                previous_key = key
            out[flat_index] = residue_position
            flat_index += 1
    return out


def derive_atom_types(pdb_path, protein_ff, gaff_ff, tleap_command, workdir, donor_positions, extra_files=None):
    """ Runs ONE throwaway tleap pass on `pdb_path` AS-IS, with just the
        protein (and gaff, if any ligand .mol2/.frcmod are relevant to
        loading) force field sourced, then reads back the AMBER atom type
        actually assigned to each donor atom, by its FLAT 0-based position
        in the file (donor_positions: [(flat_index, expected_atom_name),
        ...] -- flat_index is the donor's position among ALL atoms of
        pdb_path, in file order, e.g. system.atoms.index(...) for the same
        system export_special_PDB wrote this PDB from).

        extra_files: the metal residue(s) are physically present in
        pdb_path but have no real parameters of their own yet (those are
        what this probe exists to help compute) -- pass a PLACEHOLDER
        one-atom .mol2/.frcmod per metal here (MASS + NONBON only, no
        bonds, any charge) so tleap can still type the metal residue
        itself. This is required, not optional: confirmed on a real tleap
        run (1ZNF, 2026-11-21) that `saveamberparm`'s own "Checking Unit"
        validation refuses to write ANY topology at all -- not even a
        partial one for the atoms it did manage to type -- while even a
        single atom anywhere in the unit has no type, so leaving the metal
        genuinely untyped does not "tolerantly" skip just that residue
        the way a stray unmatched HETATM in an ordinary tleap run might
        suggest; it aborts the whole write.

        Returns { flat_index: amber_type }. flat_index is matched to the
        topology's atoms by (residue position, atom NAME) -- not by flat
        position directly: confirmed on a real tleap run (1ZNF,
        2026-11-21) that tleap reorders the atoms WITHIN a residue to its
        own library template order, which need not match the PDB's own
        per-residue atom order, even though residues themselves stay in
        the same count and sequence. A residue/name combination tleap's
        topology does not have at all raises ValueError (safer to fail
        loudly than to silently mistype a metal bond).
    """
    from util import tleap_runner as TL
    script = TL.build_tleap_script(pdb_path, protein_ff=protein_ff, gaff_ff=gaff_ff, extra_files=extra_files,
                                    output_basename="atom_type_probe")
    result = TL.run_tleap(script, workdir=workdir, tleap_command=tleap_command, output_basename="atom_type_probe")
    top_path = os.path.join(workdir, "atom_type_probe.top")
    if not os.path.isfile(top_path):
        raise RuntimeError("Could not determine the protein force field's atom types (tleap produced no "
                            "topology at all for the probe pass):\n" + (result["stdout"] + result["stderr"])[-800:])
    names = parse_prmtop_atom_names(top_path)
    types = parse_prmtop_atom_types(top_path)
    pointers = parse_prmtop_residue_pointers(top_path)      # 1-based atom index of each residue's first atom
    residue_of = pdb_residue_sequence(pdb_path)              # flat_index (0-based) -> residue position (1-based)

    out = {}
    for flat_index, expected_name in donor_positions:
        residue_position = residue_of.get(flat_index)
        if residue_position is None or residue_position > len(pointers):
            raise ValueError("Atom type probe: position {} has no residue in {} at all.".format(flat_index, pdb_path))
        start = pointers[residue_position - 1] - 1           # 0-based, in topology atom order
        end = pointers[residue_position] - 1 if residue_position < len(pointers) else len(names)
        found = None
        for k in range(start, end):
            if names[k].upper() == expected_name.upper():
                found = k
                break
        if found is None:
            raise ValueError('Atom type probe: residue #{} has no atom "{}" in tleap\'s own topology (atoms '
                              "there: {}).".format(residue_position, expected_name, ", ".join(names[start:end])))
        out[flat_index] = types[found]
    return out


# =============================================================================
#  Metal residue files (.mol2 + .frcmod) for the "bonded" model
# =============================================================================

# =============================================================================
#  AMBER protonation-variant residue names for a donor atom
# =============================================================================

# ( resname, donor atom ) -> the AMBER residue name whose template actually
# has the hydrogen pattern a METAL-BOUND donor needs. A bare "HIS"/"CYS"/
# "LYS" in the PDB does not tell tleap which tautomer/protonation state is
# present -- tleap's own default guess for a plain "HIS" is "HIE" (proton on
# NE2), and for "CYS" is the neutral thiol (HG present) -- WRONG whenever
# the donor atom itself is the one without a proton (the metal takes the
# position of the missing lone pair/proton; apply_site_protonation() already
# removed that hydrogen from the built structure). Confirmed against a real
# tleap run on 1ZNF (2026-11-21): a plain "HIS" donating through NE2 (so HD1
# is present, HE2 is not) loaded as tleap's default HIE and FATAL-ed on the
# unexpected HD1 ("does not have a type") -- renaming to HID (this table)
# fixed it. Asp/Glu/Met/backbone-O/water-O donors need no renaming (their
# AMBER residue has only one protonation state regardless of metal binding).
DONOR_RESIDUE_VARIANT = {
    ("HIS", "NE2"): "HID",     # . NE2 has no proton (bound to the metal) -> the proton is on ND1
    ("HIS", "ND1"): "HIE",     # . ND1 has no proton (bound to the metal) -> the proton is on NE2
    ("CYS", "SG"):  "CYM",     # . thiolate: no HG
    ("LYS", "NZ"):  "LYN",     # . deprotonated amine: no HZ3
}


def donor_residue_variant(resname, donor_atom):
    """ The AMBER residue name to use instead of `resname` for a residue
        donating through `donor_atom` to a bonded metal site, or None when
        no renaming is needed. """
    return DONOR_RESIDUE_VARIANT.get((resname.strip().upper(), donor_atom.strip().upper()))


def fix_malformed_atom_lines(pdb_path, fixes):
    """ In-place: rewrites each given atom's ENTIRE line in strict,
        standard-column PDB format (chain ID forced to its line's own
        first non-space character, columns 22 and 31-54 rebuilt from
        `x`/`y`/`z` directly). fixes: [(atom_index (0-based, -> PDB
        serial atom_index+1), x, y, z, element), ...].

        export_special_PDB() has been observed writing a chain-ID field
        WIDER than the standard single character for some residues (two
        characters on 1ZNF's Zn, 2026-11-21 -- apparently its own segment
        label) -- harmless for the fields BEFORE it (atom name, resname;
        see insert_ter_before_atoms()'s docstring on why those stay safe
        to read by fixed column), but it shifts every column AFTER it,
        including x/y/z, on that one line. tleap's own PDB reader follows
        the strict spec column-for-column and does NOT re-synchronise, so
        it silently reads a GARBLED coordinate there instead of erroring
        -- confirmed on a real tleap run (1ZNF, 2026-11-21): the Zn's
        saved coordinate came back as (x, 0.0, 8.0) instead of its real
        position, traced to columns 39-46/47-54 on that one malformed
        line actually containing "0  -3.40"/"8  -1.34" (leftover digits
        from the real y/z, shifted one column early) rather than clean
        numbers. Column 21 (chain) is the ONLY one assumed broken on
        read; everything from 22 onward is rebuilt, never re-parsed.
    """
    serial_fixes = {int(index) + 1: (x, y, z, element) for index, x, y, z, element in fixes}
    with open(pdb_path) as handle:
        lines = handle.readlines()
    out = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            try:
                serial = int(line[6:11])
            except ValueError:
                serial = None
            if serial in serial_fixes:
                x, y, z, element = serial_fixes[serial]
                chain = next((c for c in line[20:23] if c.strip()), "A")
                line = ("{record:<6s}{serial:>5d} {name:<4s}{alt:1s}{resname:<3s} {chain:1s}{resnum:>4d}{icode:1s}   "
                        "{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bf:6.2f}          {elem:>2s}\n").format(
                    record=line[:6].strip(), serial=serial, name=line[12:16], alt=line[16:17], resname=line[17:20],
                    chain=chain, resnum=serial, icode=" ", x=x, y=y, z=z, occ=1.0, bf=1.0, elem=element[:2])
            out.append(line)
        else:
            out.append(line)
    with open(pdb_path, "w") as handle:
        handle.writelines(out)


def rename_pdb_residue(pdb_path, resnum, new_resname):
    """ In-place: renames the PDB residue-name column (columns 18-20) of
        EVERY atom of residue `resnum` to `new_resname` (<=3 chars) --
        atom names are left untouched (unlike rename_pdb_atom, used for an
        "ionic" metal site's own single atom). """
    with open(pdb_path) as handle:
        lines = handle.readlines()
    out = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            try:
                this_resnum = int(line[22:26])
            except ValueError:
                this_resnum = None
            if this_resnum == int(resnum):
                line = line[:17] + "{:<3s}".format(new_resname[:3]) + line[20:]
        out.append(line)
    with open(pdb_path, "w") as handle:
        handle.writelines(out)


def insert_ter_before_atoms(pdb_path, atom_serials):
    """ In-place: makes sure a PDB "TER" record immediately precedes each
        atom in `atom_serials` (1-based PDB serial numbers, i.e. a system
        atom's 0-based index + 1 -- export_special_PDB() writes serials
        sequentially in atom order, so this is exact regardless of
        anything else about the line's own formatting). Matched by SERIAL
        NUMBER (columns 7-11), not by residue number/chain (columns
        18-26): a one-atom metal "residue" export_special_PDB() writes can
        have a wider chain-ID field than the normal single letter (two
        characters observed on 1ZNF's Zn, 2026-11-21 -- its own segment
        label, not a chain the rest of the structure uses), which shifts
        every column after it on that one line -- serial number is
        unaffected, since it always comes first on the line.

        tleap's loadpdb needs a TER to apply a residue's C-terminal
        variant (the OXT atom), and util.tleap_runner.insert_ter_records()
        only infers that boundary from a chain-ID change or a transition
        into solvent, so a metal or ligand HETATM residue that follows the
        protein in the SAME chain (common once a covalent cap like NH2 is
        removed, see dyff_prep.remove_residues()) gets no TER at all --
        confirmed on a real tleap run (1ZNF, 2026-11-21): "FATAL: Atom
        .R<ASN 25>.A<OXT 15> does not have a type" until this boundary got
        its own TER.
    """
    serials = {int(s) + 1 for s in atom_serials}
    with open(pdb_path) as handle:
        lines = handle.readlines()
    out = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            try:
                serial = int(line[6:11])
            except ValueError:
                serial = None
            if serial in serials and out and out[-1].strip() != "TER":
                out.append("TER\n")
        out.append(line)
    with open(pdb_path, "w") as handle:
        handle.writelines(out)


def ion_nonbon_params(element, oxidation, water_model="tip3p"):
    """ ( radius A, well-depth kcal/mol ) from AMBER's own bundled Li & Merz
        12-6 ion frcmod (frcmod.ions234lm_126_<water_model>) for the given
        element/oxidation state -- reused (not re-derived) for BOTH the
        "ionic" model's own parameters and as the starting Lennard-Jones
        values of a "bonded" metal's brand-new atom type (its bonded terms
        and charge are site-specific/QM-derived; a dedicated metal-site LJ
        parametrization is out of scope here). None if not found (e.g.
        AmberTools too old to ship this file, or an uncovered element).
    """
    key = (element, oxidation)
    if key not in TRANSITION_METAL_IONS:
        return None
    _pdb_name, lib_name, _charge = TRANSITION_METAL_IONS[key]
    path = ion_frcmod_path(water_model)
    if path is None or not os.path.isfile(path):
        return None
    with open(path) as handle:
        text = handle.read()
    match = re.search(r"^NONBON\s*\n((?:.*\n)*)", text, re.MULTILINE)
    if not match:
        return None
    for line in match.group(1).splitlines():
        parts = line.split()
        if len(parts) >= 3 and parts[0] == lib_name:
            return float(parts[1]), float(parts[2])
    return None


def ion_frcmod_path(water_model="tip3p"):
    """ $AMBERHOME/dat/leap/parm/frcmod.ions234lm_126_<water_model> or
        None (AMBERHOME unset, or that water model's ion file not
        shipped by this AmberTools install -- a real possibility only
        for an unusual choice; tip3p/spce/tip4pew/opc/opc3/fb3/fb4 are
        all normally present). """
    amberhome = os.environ.get("AMBERHOME")
    if not amberhome:
        return None
    candidate = os.path.join(amberhome, "dat", "leap", "parm", "frcmod.ions234lm_126_{}".format(water_model))
    return candidate if os.path.isfile(candidate) else None


def atomic_ions_lib_path():
    """ $AMBERHOME/dat/leap/lib/atomic_ions.lib or None -- loaded here as
        an explicit extra_files .lib so an "ionic" metal site resolves
        even when the system isn't being solvated (every leaprc.water.*
        already loads this, but build_tleap_script only sources a
        leaprc.water.* when `solvate` is given). """
    amberhome = os.environ.get("AMBERHOME")
    if not amberhome:
        return None
    candidate = os.path.join(amberhome, "dat", "leap", "lib", "atomic_ions.lib")
    return candidate if os.path.isfile(candidate) else None


def write_metal_mol2(path, residue_name, atom_type, coordinates, charge, atom_name=None):
    """ One-atom Tripos MOL2 for the metal "residue" -- same mechanism
        util/antechamber_runner.py's ligand output already uses (tleap_
        runner.build_tleap_script loads a .mol2 into a variable named
        after the file's own basename, which must equal the PDB residue
        name -- so `path`'s basename must be "<residue_name>.mol2").

        atom_type: this atom's SYBYL/AMBER type column -- MUST be the
        EXACT same string later passed as write_metal_frcmod()'s own
        `atom_type` (tleap matches a mol2 atom's type against its
        MASS/NONBON/BOND/ANGL entries by this string, case-sensitively;
        confirmed on a real tleap run, 1ZNF, 2026-11-21: a mol2 typed
        "Zn" against a frcmod defining "ZN" FATAL-ed with "could not find
        vdW (or other) parameters for type (Zn)" even though "ZN" was
        right there in the same frcmod file).

        atom_name: the PDB atom-name column of this exact atom (defaults
        to `atom_type`) -- tleap's loadpdb matches atoms within a
        residue BY NAME too, so this must equal whatever is actually in
        the PDB at this position, including when the caller has renamed
        a colliding duplicate (two metal sites of the same element). """
    atom_name = (atom_name or atom_type).upper()
    lines = [
        "@<TRIPOS>MOLECULE", residue_name, " 1 0 1 0 0", "SMALL", "USER_CHARGES", "",
        "@<TRIPOS>ATOM",
        "      1 {name:<8s}{x:10.4f}{y:10.4f}{z:10.4f} {elem:<5s}1 {resname:<3s}  {q:.4f}".format(
            name=atom_name, x=coordinates[0], y=coordinates[1], z=coordinates[2],
            elem=atom_type, resname=residue_name[:3], q=charge),
        "@<TRIPOS>BOND",
        "@<TRIPOS>SUBSTRUCTURE",
        "      1 {resname:<3s}         1 RESIDUE           1 A     {resname:<3s}    1 ROOT".format(resname=residue_name[:3]),
    ]
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")


def write_metal_frcmod(path, atom_type, element, bond_terms, angle_terms, vdw_radius, vdw_well, comment=""):
    """ .frcmod for the metal's new atom type: MASS, BOND (metal-other,
        for every bonded donor), ANGL (every angle that includes the
        metal, donor-centred or donor-metal-donor), NONBON. bond_terms /
        angle_terms: the metal_bond_angle_terms() output, but with every
        local atom index already substituted for the REAL AMBER atom
        type string of that atom (done by the caller, via
        derive_atom_types()), the metal's own local index substituted
        for `atom_type` -- i.e. bond_terms here is
        [ (other_type, r0, K) ] (the metal is implicit: a bond always
        has exactly one other atom) and angle_terms is the FULL triple
        [ (type_a, type_b, type_c, theta0_deg, K, is_default) ], since
        the metal is not always the central atom (a donor-centred angle
        M-donor-X has the donor, not the metal, in the middle).
    """
    mass = ELEMENT_MASS.get(element, 0.0)
    lines = ["remark: {}".format(comment) if comment else "remark: metal site, EasyHybrid Prepare AMBER System",
             "MASS", "{:<2s} {:.3f}".format(atom_type, mass), ""]
    if bond_terms:
        lines.append("BOND")
        for other_type, r0, k in bond_terms:
            lines.append("{:<2s}-{:<2s} {:8.2f}  {:6.3f}".format(atom_type, other_type, k, r0))
        lines.append("")
        # . every new bond opens dihedral paths through it (e.g. the donor's own
        #   CB-SG-ZN-NE2 of the OTHER donor) that tleap has no parameters for at
        #   all and FATAL-s on ("No torsion terms for atom types: ...") -- not
        #   reachable by adding ANGL alone, confirmed on a real tleap run (1ZNF,
        #   2026-11-21). A metal-ligand bond has no real torsional preference
        #   (not a rotatable covalent bond in the usual sense), so a flat,
        #   zero-barrier WILDCARD term (standard AMBER frcmod syntax, "X" for
        #   either terminal atom type -- the same convention MCPB.py's own
        #   output uses for this exact situation) covers every such dihedral at
        #   once without claiming any real barrier.
        lines.append("DIHE")
        for other_type in sorted({t for t, _r0, _k in bond_terms}):
            lines.append("X -{:<2s}-{:<2s}-X    1    0.000       0.000           2.000".format(atom_type, other_type))
        # . the two lines above only cover a dihedral whose CENTRAL bond is
        #   directly metal-donor (tleap matches a frcmod DIHE entry by its
        #   own central atom-TYPE PAIR -- always positions 2-3 of the 4-atom
        #   match, wildcards allowed only on positions 1/4, confirmed by
        #   testing: a fully wildcarded "X-X-X-<metal>" tried here first is
        #   simply never matched at all, tleap requires the inner pair
        #   itself). A donor's OTHER substituent can put the metal at the
        #   FAR end of an otherwise perfectly ordinary, already-parametrized
        #   torsion instead -- e.g. a bonded Glu's own carboxylate rotation
        #   (central bond CD-OE2, i.e. "OE1-CD-OE2-ZN": central pair is
        #   "CO-O2", with ZN merely riding on the far oxygen) -- which has
        #   no existing "*-CO-O2-X" wildcard anywhere in ff14SB/gaff2 (every
        #   real entry for that center is apparently fully explicit, fit per
        #   real substituent, so ANY atom type that center has never seen
        #   before -- not just our new metal type -- would fail the same
        #   way). Confirmed on a real tleap run (8TLN, 2026-11-22): "No
        #   torsion terms for atom types: O2-CO-O2-ZN" / "2C-CO-O2-ZN".
        #   angle_terms already has exactly the info needed to generalize
        #   this: a donor-centred angle (metal NOT the apex) names the
        #   donor's own OTHER covalent neighbor as the third type -- reusing
        #   that pair (dropping the metal from the entry entirely) as a
        #   generic "X-<neighbor>-<donor>-X" fallback covers every such
        #   center at once, for any donor residue, not just Glu/Asp.
        covered_centers = {(atom_type, t) for t in {t for t, _r0, _k in bond_terms}}
        covered_centers |= {(t, atom_type) for t, _r0, _k in bond_terms}
        for type_a, type_b, type_c, _theta0, _k, _is_default in angle_terms:
            if type_b == atom_type:
                continue    # . donor-M-donor angle: metal IS the apex, not what we want here
            other = type_c if type_a == atom_type else (type_a if type_c == atom_type else None)
            if other is None:
                continue    # . not an angle touching the metal (shouldn't happen: see metal_bond_angle_terms)
            center = (other, type_b)
            if center in covered_centers:
                continue
            covered_centers.add(center)
            lines.append("X -{:<2s}-{:<2s}-X    1    0.000       0.000           2.000".format(other, type_b))
        lines.append("")
    if angle_terms:
        lines.append("ANGL")
        for type_a, type_b, type_c, theta0, k, _is_default in angle_terms:
            lines.append("{:<2s}-{:<2s}-{:<2s} {:8.2f}  {:7.2f}".format(type_a, type_b, type_c, k, theta0))
        lines.append("")
    if vdw_radius is not None:
        lines.append("NONBON")
        lines.append("{:<2s}  {:.4f}  {:.6f}".format(atom_type, vdw_radius, vdw_well or 0.0))
        lines.append("")
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")
