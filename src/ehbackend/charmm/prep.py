#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: CHARMM system preparation
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description:
#      Builds on pdynamo/structure_prep.py (analyze_system, build_prepared_
#      system, ...) exactly as pdynamo/opls/prep.py does, but with a much
#      smaller typing-specific tail: pDynamo3's own CHARMM parameter set
#      ($PDYNAMO3_PARAMETERS/forceFields/charmm/c36a2) is a native "MM
#      sequence library" (components/variants/links, matched by residue and
#      variant name -- see pMolecule/MMModel/MMSequenceLibrary.py and
#      MMAtomTyper.py) covering only the 20 standard amino acids, water and
#      Na/K/Cl. Unlike OPLS's tool, there is no ligand/cofactor
#      parametrization step here: a residue without a CHARMM component stays
#      unsupported and blocks preparation (reported clearly instead of
#      guessing parameters for it).
#
#        type_atoms ( system )          -> ( types, charges, untyped )
#        typing_report ( system )        -> dict
#        prepare_charmm_system ( system ) -> ( new System, report )
#

import os
from collections import OrderedDict

from pdynamo.structure_prep import ( analyze_system, build_prepared_system, source_atom_map, \
                                     truncate_residue, PROTONATION_CHOICES )

# . Default CHARMM parameter set (pDynamo3's own).
DEFAULT_PARAMETER_SET = "c36a2"


#=============================================================================
#  Typing
#=============================================================================
def parameter_set_path ( parameter_set = DEFAULT_PARAMETER_SET ):
    """ A parameter set name (pDynamo's charmm/<name>) or a folder path. """
    if os.path.isdir ( parameter_set ):
        return os.path.abspath ( parameter_set )
    return os.path.join ( os.getenv ( "PDYNAMO3_PARAMETERS" ), "forceFields", "charmm", parameter_set )

def list_parameter_sets ( ):
    """ [ ( name, path ) ] of the built-in CHARMM parameter sets (see
        ehbackend.ff_parameter_sets) -- for the "Parameter set:" combobox. """
    from ehbackend.ff_parameter_sets import list_parameter_sets as _list
    return _list ( "charmm" )

def validate_parameter_set_folder ( path ):
    """ -> ( ok, message ); see ehbackend.ff_parameter_sets. """
    from ehbackend.ff_parameter_sets import validate_parameter_set_folder as _validate
    return _validate ( path )

def type_atoms ( system, parameter_set = DEFAULT_PARAMETER_SET ):
    """ ( types [label or None per atom], charges, untyped [Atom] ) without
        building an MM model. """
    from pMolecule.MMModel.MMAtomTyper import MMAtomTyper
    typer = MMAtomTyper.FromPath ( parameter_set_path ( parameter_set ) )
    types   = [ None ] * len ( system.atoms )
    charges = [ 0.0  ] * len ( system.atoms )
    untyped = set ( system.connectivity.atoms )
    typer.TypeBySequence ( system.sequence, types, charges, untyped )
    typer.TypeByPattern  ( system.connectivity, types, charges, untyped )
    return types, charges, sorted ( untyped, key = lambda a: a.index )

def typing_report ( system, parameter_set = DEFAULT_PARAMETER_SET ):
    """ { "ok", "n_atoms", "untyped" [paths], "untyped_by_residue" {residue: [atom names]},
          "types" Counter, "charge" (sum of typed charges), "formal_charge" } """
    from collections import Counter
    types, charges, untyped = type_atoms ( system, parameter_set )
    by_residue = OrderedDict ( )
    for atom in untyped:
        by_residue.setdefault ( atom.parent.path, [ ] ).append ( atom.label )
    return { "ok"                 : len ( untyped ) == 0,
             "n_atoms"            : len ( types ),
             "untyped"            : [ a.path for a in untyped ],
             "untyped_by_residue" : by_residue,
             "types"              : Counter ( t for t in types if t is not None ),
             "charge"             : float ( sum ( charges ) ),
             "formal_charge"      : int ( sum ( getattr ( a, "formalCharge", 0 ) or 0 for a in system.atoms ) ) }


#=============================================================================
#  End to end
#=============================================================================
def copy_symmetry ( source, target ):
    """ The periodic cell (symmetry + parameters) of `source` on `target`
        (nothing when `source` has none). Returns True when a cell was set. """
    symmetry = getattr ( source, "symmetry", None )
    parameters = getattr ( source, "symmetryParameters", None )
    if symmetry is None or parameters is None: return False
    from pScientific.Symmetry import PeriodicBoundaryConditions
    crystal = symmetry.crystalSystem
    unique = crystal.GetUniqueSymmetryParameters ( parameters )
    target.symmetry           = PeriodicBoundaryConditions.WithCrystalSystem ( crystal.__class__ ( ) )
    target.symmetryParameters = target.symmetry.MakeSymmetryParameters ( **unique )
    return True


def prepare_charmm_system ( system, parameter_set = DEFAULT_PARAMETER_SET, work_dir = None, label = None,
                            analysis = None, define_nb_model = True, progress = None, complete_truncated = False ):
    """ Loaded system -> prepared, typed system with a CHARMM MM model.

        analysis: an edited analyze_system() result (protonation choices);
        progress: optional callable ( text ) for status messages. Returns
        ( system, report ) where report = build report + "typing". The MM
        model is NOT defined when atoms stay untyped (residues without a
        CHARMM component -- ligands, cofactors, metals: not supported by
        this tool) or when the input has such residues at all; report["ok"]
        tells. """
    from pMolecule.MMModel import MMModelCHARMM
    from pMolecule.NBModel import NBModelCutOff
    say = progress or ( lambda text: None )
    if analysis is None:
        say ( "Analyzing residues..." )
        analysis = analyze_system ( system )
    report = { "ok": False, "unsupported": sorted ( { analysis.residues[i].name for i in analysis.unsupported } ) }
    if analysis.unsupported:
        return system, report
    say ( "Building hydrogens, termini and links..." )
    new_system, build_report = build_prepared_system ( analysis, label = label, complete_truncated = complete_truncated )
    report.update ( build_report )
    copy_symmetry ( system, new_system )
    report["total_charge"] = report["formal_charge"]
    if report["undefined_atoms"]:
        return new_system, report
    say ( "Typing atoms..." )
    typing = typing_report ( new_system, parameter_set )
    report["typing"] = typing
    report["ok"] = typing["ok"]
    if not report["ok"]:
        return new_system, report
    say ( "Building the MM model..." )
    new_system.DefineMMModel ( MMModelCHARMM.WithParameterSet ( parameter_set ), log = None )
    if define_nb_model:
        new_system.DefineNBModel ( NBModelCutOff.WithDefaults ( ) )
    report["parameter_set"] = parameter_set
    return new_system, report


#=============================================================================
#  Report
#=============================================================================
def report_markdown ( report, analysis = None, title = "CHARMM system preparation" ):
    """ Human-readable report (Markdown) of prepare_charmm_system(). """
    import datetime
    lines = [ "# {}".format ( title ), "", "Generated by EasyHybrid (pdynamo/charmm), {}.".format (
              datetime.datetime.now ( ).strftime ( "%Y-%m-%d %H:%M" ) ), "" ]
    if report.get ( "unsupported" ):
        lines += [ "## Result", "", "- Status: **FAILED**", "",
                   "Residues without a CHARMM (c36a2) template -- not supported by this tool: {}.".format (
                           ", ".join ( report["unsupported"] ) ) ]
        return "\n".join ( lines ) + "\n"
    lines += [ "## Result", "",
               "- Status: **{}**".format ( "ready (CHARMM MM model defined)" if report.get ( "ok" ) else "FAILED" ),
               "- Atoms: {} (input {}, hydrogens built {})".format ( report.get ( "atoms" ), report.get ( "input_atoms" ), report.get ( "added_hydrogens" ) ),
               "- Total charge: {:+d}".format ( report.get ( "total_charge", report.get ( "formal_charge", 0 ) ) ),
               "- Segments: {}".format ( ", ".join ( report.get ( "segments", [ ] ) ) ),
               "- Disulfide bridges: {}; chain breaks: {}".format ( report.get ( "disulfides", 0 ), report.get ( "chain_breaks", 0 ) ) ]
    if report.get ( "parameter_set" ):
        lines.append ( "- Parameter set: `{}` (pDynamo3 native CHARMM library)".format ( report["parameter_set"] ) )
    if analysis is not None:
        summary = analysis.summary ( )
        changed = { k: v for k, v in summary["variants"].items ( ) if v[1] != "library default" or v[0] }
        lines += [ "", "## Protonation states", "", "Library defaults except:", "" ]
        lines += [ "- {}: {} ({})".format ( k, v[0] or "library form", v[1] ) for k, v in changed.items ( ) ] or [ "- none" ]
        if summary["added_atoms"]:
            lines += [ "", "Atoms placed by geometry: " + ", ".join ( "{} {}".format ( k, "/".join ( v ) ) for k, v in summary["added_atoms"].items ( ) ) ]
        truncated = [ r.label for r in analysis.residues if r.variant_source == "truncated" ]
        if truncated:
            lines += [ "", "Truncated residues (incomplete side chains): " + ", ".join ( truncated ) ]
        rebuilt = [ "{} ({})".format ( r.label, " ".join ( r.rebuilt_atoms ) ) for r in analysis.residues if getattr ( r, "rebuilt_atoms", None ) ]
        if rebuilt:
            lines += [ "", "Rebuilt residues (missing heavy atoms placed geometrically -- minimize and check them): " + ", ".join ( rebuilt ) ]
    typing = report.get ( "typing" )
    if typing and not typing["ok"]:
        lines += [ "", "## Untyped atoms", "" ] + [ "- {}: {}".format ( r, ", ".join ( a ) ) for r, a in typing["untyped_by_residue"].items ( ) ]
    lines += [ "", "## Before production", "",
               "Minimize, then equilibrate (NVT, then NPT for periodic boxes)." ]
    return "\n".join ( lines ) + "\n"
