#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Combine an external Tinker (e.g. LigParGen) ligand into a native
#          pDynamo OPLS parameter-set folder (System > Force Field > Define
#          Force Field > Combine OPLS Parameters).
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Maintainer:
#      Fernando Bachega <ferbachega@gmail.com> or <easyhybrid3@gmail.com>
#
#  Description:
#      The OPLS sibling of pdynamo/charmm/combine.py: pDynamo cannot type/
#      build an MM model from two parameter-set folders at once, so this
#      module copies a native pDynamo OPLS set (default "protein") and
#      appends whatever a user-supplied Tinker .key (parameters) + .xyz
#      (structure) pair adds that the base set does not already have.
#
#      Of LigParGen's many output formats, TINKER is the one reused here:
#      ehbackend.opls.tinker_prm.TinkerPRM already reads Tinker .key records
#      (it is already the OPLS-AA/L and OPLS-AA 2008 class-database source
#      for build_class_database() in pdynamo/opls/parameters.py) and its
#      converted_terms() already returns every term in pDynamo-native key/
#      value conventions -- no new parameter parser is needed, only a small
#      reader for the paired .xyz (Tinker's plain structure format: atom
#      name, x, y, z, Tinker atom-type number, then bonded-neighbour
#      indices). Gromacs is NOT an alternative here: pBabel's own
#      GromacsTopologyFileReader.ProcessForceField explicitly refuses OPLS
#      topologies ("Gromacs topologies with OPLS ForceField cannot be
#      read."). The base folder is never modified in place (always copied
#      first) and nothing already present is ever overwritten -- a name
#      that collides is reported, not replaced.
#
#      Unlike CHARMM's impropers (see pdynamo/charmm/combine.py), OPLS's own
#      out-of-plane parameters are already force-constant-only (no
#      equilibrium-value column in fourierOutOfPlaneParameters.yaml) and
#      TinkerPRM.converted_terms() already collapses Tinker's imptors
#      (which does carry a phase/periodicity) down to a single scaled force
#      constant the same way -- an already-established convention in this
#      codebase (build_class_database's "outofplane" entries), not a new
#      judgement call this module has to make.
#

import os
import json
import shutil

import yaml

from ehbackend.opls.tinker_prm import TinkerPRM
from ehbackend.opls.parameters import ( PDynamoSet, _dump, _FILES, TERMS,
                                      key_bond, key_angle, key_dihedral, key_outofplane )


#=============================================================================
#  Reading the external files
#=============================================================================
class ParsedTinkerXYZ:
    """ name, Tinker atom-type number and 0-based bonded-neighbour indices
        per atom, from a plain TINKER .xyz file: a "natoms [title]" header
        line, then one "index name x y z type n1 n2 ..." line per atom.
        Unlike a CHARMM PSF, this format carries no residue name at all --
        the caller (the GUI) asks the user for one. """

    def __init__ ( self, xyz_path ):
        with open ( xyz_path ) as handle:
            lines = [ line for line in handle if line.strip ( ) ]
        if not lines:
            raise ValueError ( "Empty Tinker .xyz file: {}".format ( xyz_path ) )
        header = lines[0].split ( )
        n = int ( header[0] )
        self.path    = xyz_path
        self.title   = " ".join ( header[1:] )
        self.names, self.tinker_types, self.neighbours = [ ], [ ], [ ]
        for line in lines[1:1 + n]:
            tokens = line.split ( )
            self.names.append        ( tokens[1] )
            self.tinker_types.append ( int ( tokens[5] ) )
            self.neighbours.append   ( [ int ( t ) - 1 for t in tokens[6:] ] )
        if len ( self.names ) != n:
            raise ValueError ( "Expected {} atoms, found {} in {}".format ( n, len ( self.names ), xyz_path ) )

    def bonds ( self ):
        """ Unique ( i, j ) pairs, i < j, from the neighbour lists. """
        pairs = set ( )
        for i, js in enumerate ( self.neighbours ):
            for j in js:
                pairs.add ( ( min ( i, j ), max ( i, j ) ) )
        return sorted ( pairs )


def _angles_from_bonds ( neighbours ):
    """ Every 2-hop path ( i, centre, k ) through each atom's neighbours. """
    angles = set ( )
    for centre, js in enumerate ( neighbours ):
        ordered = sorted ( js )
        for a in range ( len ( ordered ) ):
            for b in range ( a + 1, len ( ordered ) ):
                angles.add ( ( ordered[a], centre, ordered[b] ) )
    return angles

def _dihedrals_from_bonds ( bonds, neighbours ):
    """ Every ( i, j, k, l ) quartet around each bonded ( j, k ) pair. """
    dihedrals = set ( )
    for ( j, k ) in bonds:
        for i in neighbours[j]:
            if i == k: continue
            for l in neighbours[k]:
                if ( l == j ) or ( l == i ): continue
                dihedrals.add ( ( i, j, k, l ) )
    return dihedrals

def _outofplane_centres ( neighbours ):
    """ [ ( central index, ( peripheral1, peripheral2, peripheral3 ) ) ] for
        every atom with exactly 3 neighbours (an out-of-plane/improper
        candidate centre; a key that no source has a parameter for is
        simply reported as missing, so over-generating candidates is
        harmless). """
    return [ ( centre, tuple ( sorted ( js ) ) ) for centre, js in enumerate ( neighbours ) if len ( js ) == 3 ]


#=============================================================================
#  Default names
#=============================================================================
def default_output_name ( base_path, xyz_path ):
    base_name = os.path.basename ( os.path.normpath ( base_path ) )
    stem = os.path.splitext ( os.path.basename ( xyz_path ) )[0]
    return "{}_plus_{}".format ( base_name, stem )

def default_residue_name ( xyz_path ):
    stem = os.path.splitext ( os.path.basename ( xyz_path ) )[0]
    letters = "".join ( c for c in stem.upper ( ) if c.isalnum ( ) )
    return ( letters or "LIG" )[:4]


#=============================================================================
#  Combine
#=============================================================================
def combine_parameters ( base_path, key_path, xyz_path, residue_name, output_dir, dry_run = False, progress = None ):
    """ Copies base_path to output_dir (unless dry_run) and appends whatever
        key_path + xyz_path add that the base OPLS set does not already
        have. -> report dict (used both for the Analyze preview, as a dry
        run, and after a real Build). """
    say = progress or ( lambda text: None )
    report = { "base": os.path.abspath ( base_path ), "key_path": os.path.abspath ( key_path ),
               "xyz_path": os.path.abspath ( xyz_path ), "residue_name": residue_name,
               "output_dir": output_dir, "dry_run": dry_run,
               "residues_added": [ ], "residues_skipped": [ ],
               "atom_types_added": [ ], "atom_types_reused": [ ],
               "bonds_added": 0, "bonds_reused": 0, "bonds_missing": [ ],
               "angles_added": 0, "angles_reused": 0, "angles_missing": [ ],
               "ureybradleys_added": 0,
               "dihedrals_added": 0, "dihedrals_terms_added": 0, "dihedrals_reused": 0, "dihedrals_missing": [ ],
               "outofplane_added": 0, "outofplane_reused": 0, "outofplane_missing": [ ],
               "lj_added": 0, "lj_missing": [ ],
               "warnings": [ ] }

    say ( "Reading the Tinker parameter file..." )
    prm = TinkerPRM ( key_path )
    say ( "Reading the Tinker structure file..." )
    mol = ParsedTinkerXYZ ( xyz_path )
    symbols = prm.class_symbols ( )

    types = [ ]
    for tinker_type in mol.tinker_types:
        data = prm.atoms.get ( tinker_type )
        if data is None:
            raise ValueError ( "Atom type {} (used in {}) has no 'atom' record in {}.".format ( tinker_type, xyz_path, key_path ) )
        types.append ( symbols.get ( data["class"], data["symbol"] ) )

    if dry_run:
        work_dir = base_path
    else:
        if os.path.exists ( output_dir ):
            raise FileExistsError ( "Output folder already exists: {}".format ( output_dir ) )
        say ( "Copying the base parameter set..." )
        shutil.copytree ( base_path, output_dir )
        work_dir = output_dir

    pset = PDynamoSet ( work_dir )

    # . Atom types + Lennard-Jones.
    say ( "Resolving atom types and Lennard-Jones parameters..." )
    new_atom_type_rows, new_lj_rows = [ ], [ ]
    type_of_symbol = { }
    for tinker_type, symbol in zip ( mol.tinker_types, types ):
        type_of_symbol.setdefault ( symbol, tinker_type )
    for symbol in sorted ( set ( types ) ):
        if symbol in pset.atom_types:
            report["atom_types_reused"].append ( symbol )
            continue
        tinker_type = type_of_symbol[symbol]
        data = prm.atoms[tinker_type]
        charge = prm.charges.get ( tinker_type )
        if charge is None:
            report["warnings"].append ( "No charge record for type {} ({}); using 0.0.".format ( tinker_type, symbol ) )
            charge = 0.0
        description = data["description"] or "Imported from {}".format ( os.path.basename ( key_path ) )
        new_atom_type_rows.append ( [ symbol, data["z"], charge, None, description ] )
        report["atom_types_added"].append ( symbol )
        if symbol not in pset.lj:
            lj = prm.type_lj ( tinker_type )
            if lj is None:
                report["lj_missing"].append ( symbol )
            else:
                sigma, epsilon = lj
                new_lj_rows.append ( [ symbol, epsilon, sigma ] )
                report["lj_added"] += 1

    # . TinkerPRM.converted_terms() returns each term in FILE order, not
    #   canonicalized -- re-key every entry through the same key_* functions
    #   used everywhere else here (and in pset.terms), or a bond/angle/
    #   dihedral/outofplane written the "other way round" in the .key file
    #   would silently miss its lookup.
    converted      = prm.converted_terms ( )
    ext_bond       = { key_bond ( *k ): v for k, v in converted["bond"] }
    ext_angle      = { key_angle ( *k ): v for k, v in converted["angle"] }
    ext_ub         = { key_angle ( *k ): v for k, v in converted["ureybradley"] }
    ext_dihedral   = { key_dihedral ( *k ): v for k, v in converted["dihedral"] }
    ext_outofplane = { key_outofplane ( *k ): v for k, v in converted["outofplane"] }

    bonds      = mol.bonds ( )
    neighbours = mol.neighbours

    # . Bonds.
    say ( "Resolving bonds..." )
    new_bond_rows = [ ]
    for key in sorted ( { key_bond ( types[i], types[j] ) for ( i, j ) in bonds } ):
        if key in pset.terms["bond"]:
            report["bonds_reused"] += 1; continue
        value = ext_bond.get ( key )
        if value is None:
            report["bonds_missing"].append ( list ( key ) ); continue
        b0, k = value
        new_bond_rows.append ( [ key[0], key[1], b0, k ] )
        report["bonds_added"] += 1

    # . Angles + Urey-Bradley.
    say ( "Resolving angles..." )
    new_angle_rows, new_ub_rows = [ ], [ ]
    for key in sorted ( { key_angle ( types[i], types[j], types[k] ) for ( i, j, k ) in _angles_from_bonds ( neighbours ) } ):
        if key in pset.terms["angle"]:
            report["angles_reused"] += 1
        else:
            value = ext_angle.get ( key )
            if value is None:
                report["angles_missing"].append ( list ( key ) )
            else:
                t0, k = value
                new_angle_rows.append ( [ key[0], key[1], key[2], t0, k ] )
                report["angles_added"] += 1
        if key not in pset.terms["ureybradley"]:
            ub = ext_ub.get ( key )
            if ub is not None:
                r0, k = ub
                new_ub_rows.append ( [ key[0], key[1], key[2], r0, k ] )
                report["ureybradleys_added"] += 1

    # . Dihedrals (a Fourier series: one key may need several rows).
    say ( "Resolving dihedrals..." )
    new_dihedral_rows = [ ]
    for key in sorted ( { key_dihedral ( types[i], types[j], types[k], types[l] ) for ( i, j, k, l ) in _dihedrals_from_bonds ( bonds, neighbours ) } ):
        if key in pset.terms["dihedral"]:
            report["dihedrals_reused"] += 1; continue
        terms = ext_dihedral.get ( key )
        if terms is None:
            report["dihedrals_missing"].append ( list ( key ) ); continue
        for ( k, n, phase ) in terms:
            new_dihedral_rows.append ( [ key[0], key[1], key[2], key[3], k, n, phase ] )
        report["dihedrals_added"] += 1
        report["dihedrals_terms_added"] += len ( terms )

    # . Out-of-plane (force-constant-only; see module docstring).
    say ( "Resolving out-of-plane terms..." )
    new_outofplane_rows = [ ]
    seen_oop = set ( )
    for ( centre, peripherals ) in _outofplane_centres ( neighbours ):
        key = key_outofplane ( types[centre], *( types[p] for p in peripherals ) )
        if key in pset.terms["outofplane"]:
            report["outofplane_reused"] += 1; continue
        if key in seen_oop: continue
        value = ext_outofplane.get ( key )
        if value is None:
            report["outofplane_missing"].append ( list ( key ) ); continue
        new_outofplane_rows.append ( [ key[0], key[1], key[2], key[3], value ] )
        seen_oop.add ( key )
        report["outofplane_added"] += 1

    # . Residue component (MM sequence library).
    say ( "Resolving the residue..." )
    component_key = residue_name.lower ( )
    components_dir = os.path.join ( pset.path, "components" )
    existing = set ( )
    if os.path.isdir ( components_dir ):
        existing = { os.path.splitext ( name )[0] for name in os.listdir ( components_dir ) if name.endswith ( ( ".yaml", ".yml" ) ) }
    new_component = None
    if component_key in existing:
        report["residues_skipped"].append ( residue_name )
        report["warnings"].append ( "A component named '{}' already exists in the base set -- not added (rename "
                                     "the residue to avoid the clash).".format ( residue_name ) )
    else:
        report["residues_added"].append ( residue_name )
        atoms_rows = [ ]
        for name, tinker_type, symbol in zip ( mol.names, mol.tinker_types, types ):
            atoms_rows.append ( [ name, symbol, prm.charges.get ( tinker_type, 0.0 ) ] )
        new_component = { "Atom Fields": [ "Label", "Type", "Charge" ], "Atoms": atoms_rows, "Label": residue_name }

    if dry_run:
        return report

    # . Write everything.
    say ( "Writing the combined parameter folder..." )
    def _append ( name, rows ):
        if not rows: return
        mapping = dict ( pset.raw.get ( name ) or { } )
        mapping["Parameter Values"] = list ( mapping.get ( "Parameter Values", [ ] ) ) + rows
        _dump ( os.path.join ( work_dir, _FILES[name] ), mapping )
    _append ( "atomTypes",   new_atom_type_rows )
    _append ( "bond",        new_bond_rows )
    _append ( "angle",       new_angle_rows )
    _append ( "ureybradley", new_ub_rows )
    _append ( "dihedral",    new_dihedral_rows )
    _append ( "outofplane",  new_outofplane_rows )
    _append ( "lj",          new_lj_rows )
    if new_component is not None:
        os.makedirs ( components_dir, exist_ok = True )
        with open ( os.path.join ( components_dir, component_key + ".yaml" ), "w" ) as handle:
            handle.write ( "# . !MMSequenceComponent\n" )
            yaml.safe_dump ( new_component, handle, default_flow_style = None, sort_keys = False, width = 200 )
    with open ( os.path.join ( work_dir, "combine_provenance.json" ), "w" ) as handle:
        json.dump ( { k: v for k, v in report.items ( ) }, handle, indent = 1, default = list )
    return report


#=============================================================================
#  Report
#=============================================================================
def report_markdown ( report, title = "Combine OPLS Parameters" ):
    lines = [ "# {}".format ( title ), "",
              "- Base set: `{}`".format ( report["base"] ),
              "- Parameter file: `{}`".format ( os.path.basename ( report["key_path"] ) ),
              "- Structure file: `{}`".format ( os.path.basename ( report["xyz_path"] ) ),
              "- Residue name: `{}`".format ( report["residue_name"] ) ]
    if not report["dry_run"]:
        lines.append ( "- Combined folder: `{}`".format ( report["output_dir"] ) )
    lines.append ( "" )
    lines.append ( "## Residue" )
    if report["residues_added"]:
        lines.append ( "Added: " + ", ".join ( report["residues_added"] ) + "." )
    if report["residues_skipped"]:
        lines.append ( "Skipped (name already in the base set): " + ", ".join ( report["residues_skipped"] ) + "." )
    lines.append ( "" )
    lines.append ( "## Atom types and Lennard-Jones" )
    lines.append ( "New atom types: {}.  Reused from the base set: {}.  New Lennard-Jones entries: {}.".format (
            len ( report["atom_types_added"] ), len ( report["atom_types_reused"] ), report["lj_added"] ) )
    if report["lj_missing"]:
        lines.append ( "Missing Lennard-Jones parameters for: " + ", ".join ( report["lj_missing"] ) + "." )
    lines.append ( "" )
    lines.append ( "## Bonded terms" )
    lines.append ( "- Bonds: {} added, {} already in the base set{}.".format (
            report["bonds_added"], report["bonds_reused"],
            ", {} missing".format ( len ( report["bonds_missing"] ) ) if report["bonds_missing"] else "" ) )
    lines.append ( "- Angles: {} added, {} already in the base set{}.".format (
            report["angles_added"], report["angles_reused"],
            ", {} missing".format ( len ( report["angles_missing"] ) ) if report["angles_missing"] else "" ) )
    lines.append ( "- Urey-Bradley: {} added.".format ( report["ureybradleys_added"] ) )
    lines.append ( "- Dihedrals: {} new angle combinations added ({} terms total), {} already in the base set{}.".format (
            report["dihedrals_added"], report["dihedrals_terms_added"], report["dihedrals_reused"],
            ", {} missing".format ( len ( report["dihedrals_missing"] ) ) if report["dihedrals_missing"] else "" ) )
    lines.append ( "- Out-of-plane: {} added, {} already in the base set{}.".format (
            report["outofplane_added"], report["outofplane_reused"],
            ", {} missing".format ( len ( report["outofplane_missing"] ) ) if report["outofplane_missing"] else "" ) )
    if report["warnings"]:
        lines.append ( "" )
        lines.append ( "## Warnings" )
        for warning in report["warnings"]:
            lines.append ( "- " + warning )
    return "\n".join ( lines ) + "\n"
