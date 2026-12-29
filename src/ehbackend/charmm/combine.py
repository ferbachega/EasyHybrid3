#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Combine an external CHARMM .prm/.psf pair into a native pDynamo
#          CHARMM parameter-set folder (System > Force Field > Define Force
#          Field > Combine CHARMM Parameters).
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
#      pDynamo cannot type/build an MM model from two parameter-set folders
#      at once (MMAtomTyper.FromPath / MMParameterAssigner.FromPath both take
#      exactly one path). This module does the combining ourselves: copy a
#      native pDynamo CHARMM set (e.g. c36a2) and append, in its own native
#      YAML schema, whatever a user-supplied CHARMM .prm (parameters) +
#      .psf (XPLOR-format structure, giving the exact atom types and bonded
#      terms one external molecule/residue needs) adds that the base set
#      does not already have. The base folder is never modified in place
#      (always copied first) and nothing already present is ever
#      overwritten -- a name that collides is reported, not replaced.
#
#      Impropers need special care: pDynamo's native CHARMM set stores them
#      as "Harmonic Out-Of-Plane" parameters with NO equilibrium-value
#      column at all (HarmonicOutOfPlaneParameterContainer.MakeMMTerms
#      always uses equilibrium = 0, splitting the force constant into three
#      symmetric terms) -- a different formalism than a raw CHARMM .prm
#      IMPROPERS entry, which has its own (possibly non-zero) psi0. An
#      improper is only auto-converted when its source psi0 is (numerically)
#      planar; anything else is left out and listed in the report instead of
#      silently mismatching the physics.
#

import os
import json
import shutil
from collections import OrderedDict, Counter

import yaml

_FILES = { "atomTypes"   : "atomTypes.yaml",
           "bond"        : "harmonicBondParameters.yaml",
           "angle"       : "harmonicAngleParameters.yaml",
           "ureybradley" : "ureyBradleyParameters.yaml",
           "dihedral"    : "fourierDihedralParameters.yaml",
           "outofplane"  : "harmonicOutOfPlaneParameters.yaml",
           "lj"          : "lennardJonesParameters.yaml",
           "lj14"        : "lennardJones14Parameters.yaml" }

_WILD             = "X"
_ANGLE_TOLERANCE  = 1.0e-3    # degrees -- how close to 0 (mod 360) psi0 must be to count as "planar"


#=============================================================================
#  Canonical keys -- mirror pBabel.CHARMMParameterFileReader's own rules
#  (read directly from its Process* methods) and
#  HarmonicOutOfPlaneParameterContainer.MakeKey for out-of-planes.
#=============================================================================
def key_bond ( a, b ):
    return ( a, b ) if a >= b else ( b, a )

def key_angle ( a, b, c ):
    return ( a, b, c ) if a >= c else ( c, b, a )

def key_dihedral ( a, b, c, d ):
    if   b >  c: return ( a, b, c, d )
    elif b == c: return ( max ( a, d ), b, c, min ( a, d ) )
    else:        return ( d, c, b, a )

def key_improper ( a, b, c, d ):
    if   a >  d: return ( a, b, c, d )
    elif a == d: return ( a, max ( b, c ), min ( b, c ), d )
    else:        return ( d, c, b, a )

def key_outofplane ( central, p1, p2, p3 ):
    peripherals = sorted ( [ p1, p2, p3 ] )
    return tuple ( [ central ] + peripherals )


#=============================================================================
#  Reading the external files
#=============================================================================
def read_external_parameters ( prm_paths, log = None ):
    """ A CHARMMParameterContainer in raw CHARMM units (kcal/mol, Angstroms,
        degrees -- matching the Units: block already declared in pDynamo's
        own CHARMM YAML files, so values are copied across unconverted). """
    from pBabel import CHARMMParameterFileReader
    return CHARMMParameterFileReader.PathsToParameters ( list ( prm_paths ), convertUnits = False, log = log )


class ParsedPSF:
    """ The parts of an XPLOR-format CHARMM PSF this tool needs, as plain
        Python data: atom type per atom, residues (for the MM sequence
        component), and bonds/angles/dihedrals/impropers resolved to
        0-based atom indices (see pBabel.CHARMMPSFFileReader, whose own
        ToHarmonicBondContainer/ToHarmonicAngleContainer/
        ToHarmonicUreyBradleyContainer/ToFourierDihedralContainer/
        ToHarmonicImproperContainer show the equivalent index arithmetic). """

    def __init__ ( self, psf_path ):
        from pBabel import CHARMMPSFFileReader
        reader = CHARMMPSFFileReader.FromPath ( psf_path )
        reader.Parse ( isXPLOR = True )
        self.path    = psf_path
        self.n_atoms = reader.counters.get ( "Atoms", 0 )
        self.atoms   = reader.atoms    # ( serial, segid, resid, resname, name, type, charge, mass, imove )
        self.types   = [ str ( a[5] ).upper ( ) for a in self.atoms ]
        if self.types and all ( ( t == "" ) or t.lstrip ( "-" ).isdigit ( ) for t in self.types ):
            raise ValueError ( "This PSF looks like it uses CHARMM-format integer atom-type codes (IAC), not "
                                "XPLOR atom-type labels. Regenerate it in XPLOR format (e.g. VMD's psfgen or "
                                "CHARMM-GUI's PSF output) before combining." )
        self.bonds      = self._pairs ( reader.bonds,     2 )
        self.angles     = self._pairs ( reader.angles,    3 )
        self.dihedrals  = self._pairs ( reader.dihedrals, 4 )
        self.impropers  = self._pairs ( reader.impropers, 4 )
        self.has_cmap   = reader.counters.get ( "Cross Terms", 0 ) > 0
        self.neighbours = [ set ( ) for _ in range ( self.n_atoms ) ]
        for ( i, j ) in self.bonds:
            self.neighbours[i].add ( j )
            self.neighbours[j].add ( i )

    @staticmethod
    def _pairs ( flat, width ):
        return [ tuple ( flat[width*n + k] - 1 for k in range ( width ) ) for n in range ( len ( flat ) // width ) ]

    def residues ( self ):
        """ OrderedDict resname -> { "atoms": [ ( label, type, charge ) ... ], "instances": n }.
            The first (segid, resid) occurrence of each distinct residue
            name is used as its template; other instances of the same name
            are assumed identical and only counted. """
        order, first_key, atoms_by_key = [ ], { }, OrderedDict ( )
        for ( serial, segid, resid, resname, name, atype, charge, mass, imove ) in self.atoms:
            key = ( segid, resid, resname )
            atoms_by_key.setdefault ( key, [ ] ).append ( ( name, atype, charge ) )
            if resname not in first_key:
                first_key[resname] = key
                order.append ( resname )
        instances = Counter ( key[2] for key in atoms_by_key )
        return OrderedDict ( ( resname, { "atoms": atoms_by_key[first_key[resname]], "instances": instances[resname] } )
                              for resname in order )

    def central_atom ( self, quartet ):
        """ The one atom of an improper quartet bonded to the other three
            (its true chemical centre), or None if that is ambiguous. """
        candidates = [ a for a in quartet if all ( ( b in self.neighbours[a] ) for b in quartet if b != a ) ]
        return candidates[0] if len ( candidates ) == 1 else None

    def needed_bond_keys ( self ):
        return { key_bond ( self.types[i], self.types[j] ) for ( i, j ) in self.bonds }

    def needed_angle_keys ( self ):
        return { key_angle ( self.types[i], self.types[j], self.types[k] ) for ( i, j, k ) in self.angles }

    def needed_dihedral_keys ( self ):
        return { key_dihedral ( self.types[i], self.types[j], self.types[k], self.types[l] ) for ( i, j, k, l ) in self.dihedrals }

    def needed_improper_quartets ( self ):
        return [ ( q, tuple ( self.types[a] for a in q ) ) for q in self.impropers ]


#=============================================================================
#  The native (base) set, in the same canonical key spaces
#=============================================================================
def _load_yaml ( path ):
    if not os.path.exists ( path ): return None
    with open ( path ) as handle:
        return yaml.safe_load ( handle )

def _dump ( path, mapping ):
    with open ( path, "w" ) as handle:
        handle.write ( "---\n" )
        yaml.safe_dump ( mapping, handle, default_flow_style = None, sort_keys = False, width = 200 )

def _rows ( mapping ):
    return ( mapping or { } ).get ( "Parameter Values", [ ] ) or [ ]

def _native_keys ( folder ):
    data = { name: _load_yaml ( os.path.join ( folder, filename ) ) for name, filename in _FILES.items ( ) }
    components_dir = os.path.join ( folder, "components" )
    components = set ( )
    if os.path.isdir ( components_dir ):
        components = { os.path.splitext ( name )[0] for name in os.listdir ( components_dir ) if name.endswith ( ( ".yaml", ".yml" ) ) }
    return { "data"        : data,
             "atomTypes"   : { str ( r[0] ) for r in _rows ( data["atomTypes"] ) },
             "bond"        : { key_bond ( str ( r[0] ), str ( r[1] ) ) for r in _rows ( data["bond"] ) },
             "angle"       : { key_angle ( str ( r[0] ), str ( r[1] ), str ( r[2] ) ) for r in _rows ( data["angle"] ) },
             "ureybradley" : { key_angle ( str ( r[0] ), str ( r[1] ), str ( r[2] ) ) for r in _rows ( data["ureybradley"] ) },
             "dihedral"    : { key_dihedral ( *[ str ( x ) for x in r[:4] ] ) for r in _rows ( data["dihedral"] ) },
             "outofplane"  : { key_outofplane ( *[ str ( x ) for x in r[:4] ] ) for r in _rows ( data["outofplane"] ) },
             "lj"          : { str ( r[0] ) for r in _rows ( data["lj"] ) },
             "components"  : components }


#=============================================================================
#  Default output folder name
#=============================================================================
def default_output_name ( base_path, psf_path ):
    base_name = os.path.basename ( os.path.normpath ( base_path ) )
    psf_stem  = os.path.splitext ( os.path.basename ( psf_path ) )[0]
    return "{}_plus_{}".format ( base_name, psf_stem )


#=============================================================================
#  Combine
#=============================================================================
def combine_parameters ( base_path, prm_paths, psf_path, output_dir, dry_run = False, progress = None ):
    """ Copies base_path to output_dir (unless dry_run) and appends whatever
        prm_paths + psf_path add that the base set does not already have.
        -> report dict (see the individual keys below; used both for the
        Analyze preview, as a dry run, and after a real Build). """
    say = progress or ( lambda text: None )
    report = { "base": os.path.abspath ( base_path ), "prm_paths": [ os.path.abspath ( p ) for p in prm_paths ],
               "psf_path": os.path.abspath ( psf_path ), "output_dir": output_dir, "dry_run": dry_run,
               "residues": [ ], "residues_added": [ ], "residues_skipped": [ ],
               "atom_types_added": [ ], "atom_types_reused": [ ],
               "bonds_added": 0, "bonds_reused": 0, "bonds_missing": [ ],
               "angles_added": 0, "angles_reused": 0, "angles_missing": [ ],
               "ureybradleys_added": 0,
               "dihedrals_added": 0, "dihedrals_terms_added": 0, "dihedrals_reused": 0, "dihedrals_missing": [ ],
               "impropers_converted": [ ], "impropers_needs_review": [ ], "impropers_ambiguous": [ ],
               "lj_added": 0, "lj14_added": 0, "lj_missing": [ ],
               "has_cmap": False, "warnings": [ ] }

    say ( "Reading external parameter file(s)..." )
    ext = read_external_parameters ( prm_paths )
    say ( "Reading PSF..." )
    psf = ParsedPSF ( psf_path )
    report["has_cmap"] = psf.has_cmap
    if psf.has_cmap:
        report["warnings"].append ( "The PSF has CMAP cross-terms: this tool does not import them "
                                     "(out of scope) -- add them by hand if the molecule needs them." )

    if dry_run:
        work_dir = base_path
    else:
        if os.path.exists ( output_dir ):
            raise FileExistsError ( "Output folder already exists: {}".format ( output_dir ) )
        say ( "Copying the base parameter set..." )
        shutil.copytree ( base_path, output_dir )
        work_dir = output_dir

    native = _native_keys ( work_dir )

    # . Atom types + Lennard-Jones (main and 1-4).
    say ( "Resolving atom types and Lennard-Jones parameters..." )
    type_mass = { }
    for atom in psf.atoms:
        t = str ( atom[5] ).upper ( )
        if t not in type_mass: type_mass[t] = atom[7]
    new_atom_type_rows, new_lj_rows, new_lj14_rows = [ ], [ ], [ ]
    for t in sorted ( set ( psf.types ) ):
        if t in native["atomTypes"]:
            report["atom_types_reused"].append ( t )
            continue
        from pScientific import PeriodicTable
        z = PeriodicTable.AtomicNumberFromMass ( type_mass[t] )
        if z is None:
            report["warnings"].append ( "Could not determine the atomic number of new type {} (mass {}); skipped.".format ( t, type_mass[t] ) )
            continue
        new_atom_type_rows.append ( [ t, z, "Imported from {}".format ( os.path.basename ( psf_path ) ) ] )
        report["atom_types_added"].append ( t )
        if t not in native["lj"]:
            nb = ext.nonbonds.get ( t )
            if nb is None:
                report["lj_missing"].append ( t )
            else:
                e, r = nb
                new_lj_rows.append ( [ t, e, r ] )
                report["lj_added"] += 1
                nb14 = ext.nonbond14s.get ( t )
                if ( nb14 is not None ) and ( nb14 != nb ):
                    new_lj14_rows.append ( [ t, nb14[0], nb14[1] ] )
                    report["lj14_added"] += 1

    # . Bonds.
    say ( "Resolving bonds..." )
    new_bond_rows = [ ]
    for key in sorted ( psf.needed_bond_keys ( ) ):
        if key in native["bond"]:
            report["bonds_reused"] += 1; continue
        value = ext.bonds.get ( key )
        if value is None:
            report["bonds_missing"].append ( list ( key ) ); continue
        k, b0 = value
        new_bond_rows.append ( [ key[0], key[1], b0, k ] )
        report["bonds_added"] += 1

    # . Angles + Urey-Bradley.
    say ( "Resolving angles..." )
    new_angle_rows, new_ub_rows = [ ], [ ]
    for key in sorted ( psf.needed_angle_keys ( ) ):
        if key in native["angle"]:
            report["angles_reused"] += 1
        else:
            value = ext.angles.get ( key )
            if value is None:
                report["angles_missing"].append ( list ( key ) )
            else:
                k, t0 = value
                new_angle_rows.append ( [ key[0], key[1], key[2], t0, k ] )
                report["angles_added"] += 1
        if key not in native["ureybradley"]:
            ub = ext.ureybradleys.get ( key )
            if ub is not None:
                k, b0 = ub
                new_ub_rows.append ( [ key[0], key[1], key[2], b0, k ] )
                report["ureybradleys_added"] += 1

    # . Dihedrals (a Fourier series: one key may need several rows).
    say ( "Resolving dihedrals..." )
    new_dihedral_rows = [ ]
    for key in sorted ( psf.needed_dihedral_keys ( ) ):
        if key in native["dihedral"]:
            report["dihedrals_reused"] += 1; continue
        terms = ext.dihedrals.get ( key )
        if terms is None:
            wild_key = ( _WILD, max ( key[1], key[2] ), min ( key[1], key[2] ), _WILD )
            terms = ext.dihedralwilds.get ( wild_key )
        if terms is None:
            report["dihedrals_missing"].append ( list ( key ) ); continue
        for ( n, kchi, delta ) in terms:
            new_dihedral_rows.append ( [ key[0], key[1], key[2], key[3], kchi, n, delta ] )
        report["dihedrals_added"] += 1
        report["dihedrals_terms_added"] += len ( terms )

    # . Impropers -- only auto-converted when the source psi0 is planar
    #   (see module docstring); central atom identified from the PSF's own
    #   bond graph, never from the raw file's column order.
    say ( "Resolving impropers..." )
    new_outofplane_rows = [ ]
    seen_additions, seen_reviews, seen_ambiguous = set ( ), set ( ), set ( )
    for ( quartet, types4 ) in psf.needed_improper_quartets ( ):
        central = psf.central_atom ( quartet )
        if central is None:
            signature = tuple ( sorted ( types4 ) )
            if signature not in seen_ambiguous:
                seen_ambiguous.add ( signature )
                report["impropers_ambiguous"].append ( list ( types4 ) )
            continue
        peripherals = [ psf.types[a] for a in quartet if a != central ]
        oop_key = key_outofplane ( psf.types[central], *peripherals )
        if ( oop_key in native["outofplane"] ) or ( oop_key in seen_additions ):
            continue
        prm_key = key_improper ( *types4 )
        value = ext.impropers.get ( prm_key )
        if value is None:
            wild_key = ( max ( types4[0], types4[3] ), _WILD, _WILD, min ( types4[0], types4[3] ) )
            value = ext.improperwilds.get ( wild_key )
        if value is None:
            if oop_key not in seen_reviews:
                seen_reviews.add ( oop_key )
                report["warnings"].append ( "No improper parameter found for {} -- skipped.".format ( "-".join ( types4 ) ) )
            continue
        kpsi, psi0 = value
        is_planar = abs ( ( ( psi0 + 180.0 ) % 360.0 ) - 180.0 ) < _ANGLE_TOLERANCE
        if not is_planar:
            if oop_key not in seen_reviews:
                seen_reviews.add ( oop_key )
                report["impropers_needs_review"].append ( { "types": list ( types4 ), "psi0": psi0, "kpsi": kpsi } )
            continue
        new_outofplane_rows.append ( [ oop_key[0], oop_key[1], oop_key[2], oop_key[3], kpsi ] )
        seen_additions.add ( oop_key )
        report["impropers_converted"].append ( { "types": list ( types4 ), "kpsi": kpsi } )

    # . Residue components (MM sequence library).
    say ( "Resolving residue(s)..." )
    new_components = { }
    for resname, info in psf.residues ( ).items ( ):
        report["residues"].append ( resname )
        key = resname.lower ( )
        if key in native["components"]:
            report["residues_skipped"].append ( resname )
            report["warnings"].append ( "A component named '{}' already exists in the base set -- the PSF's "
                                         "residue was NOT added (rename the residue to avoid the clash).".format ( resname ) )
            continue
        report["residues_added"].append ( resname )
        if info["instances"] > 1:
            report["warnings"].append ( "{} has {} copies in the PSF; only the first was used as the template "
                                         "(assumed identical).".format ( resname, info["instances"] ) )
        new_components[key] = { "Atom Fields": [ "Label", "Type", "Charge" ],
                                 "Atoms": [ [ label, atype, charge ] for ( label, atype, charge ) in info["atoms"] ],
                                 "Label": resname }

    if dry_run:
        return report

    # . Write everything.
    say ( "Writing the combined parameter folder..." )
    def _append ( name, rows ):
        if not rows: return
        mapping = dict ( native["data"][name] or { } )
        mapping["Parameter Values"] = list ( mapping.get ( "Parameter Values", [ ] ) ) + rows
        _dump ( os.path.join ( work_dir, _FILES[name] ), mapping )
    _append ( "atomTypes",   new_atom_type_rows )
    _append ( "bond",        new_bond_rows )
    _append ( "angle",       new_angle_rows )
    _append ( "ureybradley", new_ub_rows )
    _append ( "dihedral",    new_dihedral_rows )
    _append ( "outofplane",  new_outofplane_rows )
    _append ( "lj",          new_lj_rows )
    _append ( "lj14",        new_lj14_rows )
    if new_components:
        components_dir = os.path.join ( work_dir, "components" )
        os.makedirs ( components_dir, exist_ok = True )
        for key, mapping in new_components.items ( ):
            with open ( os.path.join ( components_dir, key + ".yaml" ), "w" ) as handle:
                handle.write ( "# . !MMSequenceComponent\n" )
                yaml.safe_dump ( mapping, handle, default_flow_style = None, sort_keys = False, width = 200 )
    with open ( os.path.join ( work_dir, "combine_provenance.json" ), "w" ) as handle:
        json.dump ( { k: v for k, v in report.items ( ) }, handle, indent = 1, default = list )
    return report


#=============================================================================
#  Report
#=============================================================================
def report_markdown ( report, title = "Combine CHARMM Parameters" ):
    lines = [ "# {}".format ( title ), "",
              "- Base set: `{}`".format ( report["base"] ),
              "- Parameter file(s): {}".format ( ", ".join ( "`{}`".format ( os.path.basename ( p ) ) for p in report["prm_paths"] ) ),
              "- Structure file: `{}`".format ( os.path.basename ( report["psf_path"] ) ) ]
    if not report["dry_run"]:
        lines.append ( "- Combined folder: `{}`".format ( report["output_dir"] ) )
    lines.append ( "" )
    lines.append ( "## Residues" )
    if report["residues_added"]:
        lines.append ( "Added: " + ", ".join ( report["residues_added"] ) + "." )
    if report["residues_skipped"]:
        lines.append ( "Skipped (name already in the base set): " + ", ".join ( report["residues_skipped"] ) + "." )
    lines.append ( "" )
    lines.append ( "## Atom types and Lennard-Jones" )
    lines.append ( "New atom types: {}.  Reused from the base set: {}.  New Lennard-Jones entries: {} (1-4: {}).".format (
            len ( report["atom_types_added"] ), len ( report["atom_types_reused"] ), report["lj_added"], report["lj14_added"] ) )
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
    lines.append ( "" )
    lines.append ( "## Impropers" )
    lines.append ( "- Converted (planar, psi0 ~= 0): {}.".format ( len ( report["impropers_converted"] ) ) )
    if report["impropers_needs_review"]:
        lines.append ( "- **Needs manual review** (non-planar psi0, not added):" )
        for entry in report["impropers_needs_review"]:
            lines.append ( "  - {} (psi0 = {:.2f} deg, Kpsi = {:.4f})".format ( "-".join ( entry["types"] ), entry["psi0"], entry["kpsi"] ) )
    if report["impropers_ambiguous"]:
        lines.append ( "- Ambiguous central atom (not added): " + "; ".join ( "-".join ( t ) for t in report["impropers_ambiguous"] ) + "." )
    if report["has_cmap"]:
        lines.append ( "" )
        lines.append ( "## CMAP" )
        lines.append ( "The PSF has CMAP cross-terms; these are not imported (out of scope for this tool)." )
    if report["warnings"]:
        lines.append ( "" )
        lines.append ( "## Warnings" )
        for warning in report["warnings"]:
            lines.append ( "- " + warning )
    return "\n".join ( lines ) + "\n"
