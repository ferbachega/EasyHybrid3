#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: DYFF-G2LJ -- GFN2-xTB-native Lennard-Jones for a DYFF system
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description (2026-11-25):
#      DYFF-1.0-EH (src/dyff-1.0eh) is its own, independently versioned
#      package: an extension of pDynamo3's generic, rule-based dyff-1.0 with
#      EasyHybrid's own atom types, residue library and Hessian-derived
#      bonded terms. It must keep working, and keep its own release cycle,
#      regardless of what happens here.
#
#      DYFF-G2LJ-1.0 (campaign working title "Method 10",
#      DYFF_validation/dyff_validation_Nov_17_2026/10_lj_hybridization/
#      report_method10.html) is a DIFFERENT entity built ON TOP of a DYFF-1.0-EH
#      system: it replaces the non-bonded (Lennard-Jones) term with one derived
#      ENTIRELY from the system's own GFN2-xTB calculation -- sigma from each
#      class's own polarizability (alpha(0)), epsilon from its dispersion
#      coefficient (C6) -- no UFF value anywhere, unlike DYFF-1.0-EH's own LJ
#      (pdynamo/data/forcefields/dyff/dyff-1.0-eh/lennardJonesParameters.yaml:
#      "LJ values copied from UFF"). Calibrated (heavy-atom sigma x1.2, every
#      hydrogen's epsilon x0.20) against the NCI Atlas (r=0.83-0.89, zero
#      further fit), FreeSolv structural RMSD, PL-REX protein-ligand (out of
#      sample) and an MD stability smoke test.
#
#      Deliberately kept OUT of src/dyff-1.0eh: it is a separate, independently
#      versioned potential that only CONSUMES a DYFF-1.0-EH system (bonded
#      terms, atom typing) -- it must never force a DYFF-1.0-EH correction to
#      wait on this, or vice versa. Lives here, in EasyHybrid's own
#      src/ehbackend/, the same "GUI-coupled bridge code" directory dyff-1.0eh's
#      own README says never belongs inside that package.
#
#      EXPERIMENTAL, not the default: liquid water over-binds ~2.4x with this
#      model (same report, "agua liquida") and that was never resolved, so
#      water oxygens keep the TIP3P Lennard-Jones (dyff_edits.water_lj) even
#      when DYFF-G2LJ is selected (see pDynamo2EasyHybrid.session.
#      define_MMModel's lj_model branch). Atoms whose class the table does
#      not cover (metals, lanthanides, boranes, an isolated/H2 hydrogen...)
#      simply keep their current DYFF-1.0-EH (UFF-derived) LJ.
#
#      Versioning (major.minor, read from the data file itself -- never
#      hand-copied into a message string): minor bump = the same 39 classes
#      recalibrated (e.g. a different scale factor, more averaged data);
#      major bump = a structural change (new classes, a different sigma/
#      epsilon relation, a different water/TIP3P interface).

import os

DYFF_G2LJ_FILE   = "dyff_g2lj.json"
DYFF_G2LJ_PREFIX = "g2lj:"
_DYFF_G2LJ_DATA  = None


def dyff_g2lj_data ( ):
    """ The whole shipped DYFF-G2LJ data file (pdynamo/data/dyff_g2lj.json):
        { "label", "version", "description", "classes": { class: { "sigma_A",
        "epsilon_kcal", "status", ... } } }. Loaded once. """
    global _DYFF_G2LJ_DATA
    if _DYFF_G2LJ_DATA is None:
        import json
        path = os.path.join ( os.path.dirname ( os.path.abspath ( __file__ ) ), "data", DYFF_G2LJ_FILE )
        _DYFF_G2LJ_DATA = json.load ( open ( path ) )
    return _DYFF_G2LJ_DATA

def dyff_g2lj_table ( ):
    """ { class: { "sigma_A", "epsilon_kcal", "status", ... } } -- the calibrated
        per-class table alone (dyff_g2lj_data()["classes"]). """
    return dyff_g2lj_data ( )["classes"]

def dyff_g2lj_label ( ):
    """ "DYFF-G2LJ-<version>", built from the data file's own "label"/"version"
        fields -- the one place that ever has to change after a recalibration,
        so every status message/report/export reads it from here instead of a
        hard-coded string. """
    data = dyff_g2lj_data ( )
    return "{}-{}".format ( data["label"], data["version"] )

_H_HALOGENS = ( "F", "Cl", "Br", "I" )

def _h_class ( partner_element ):
    """ A hydrogen's DYFF-G2LJ class, from the element of its one bonded heavy
        atom (None = isolated H) -- same rule as DYFF_validation/scripts/
        phase34_lib.py's h_class(): halide partners share "H~X", everything else
        is "H~"+partner ("H~H" for H-H, "H~none" for an isolated H -- neither is
        in the shipped table, so those atoms fall back to the DYFF-1.0-EH LJ). """
    if partner_element in _H_HALOGENS: return "H~X"
    return "H~" + ( partner_element or "none" )

def apply_dyff_g2lj ( system ):
    """ Gives every atom whose class is in the calibrated DYFF-G2LJ table its
        own LJ type -- heavy atoms by their own DYFF type string, hydrogens by
        _h_class() of their bonded heavy atom -- in the full and the 1-4 tables.
        `system` must already have a DYFF MM model (DYFF-1.0-EH or plain
        dyff-1.0: only the bonded terms/atom typing are reused, nothing
        DYFF-1.0-EH-specific). Atoms outside the table are left untouched, so
        they simply keep their current LJ. Returns the number of atoms changed.
        Call after DefineMMModel; unlike dyff_edits.soften_polar_hydrogens this
        does not require partial charges to already be set. """
    from pMolecule.MMModel import LJParameterContainer
    from pScientific import PeriodicTable
    state = system.mmState
    if state.ljParameters is None or state.atomTypes is None: return 0
    lj = state.ljParameters.__getstate__ ( )
    original_keys = list ( lj["parameterKeys"] )
    if any ( k.startswith ( DYFF_G2LJ_PREFIX ) for k in original_keys ): return 0
    table = dyff_g2lj_table ( )
    numbers = [ a.atomicNumber for a in system.atoms ]
    heavy_partner = [ None ] * len ( numbers )
    for i, j in system.connectivity.bondIndices:
        for h, x in ( ( i, j ), ( j, i ) ):
            if numbers[h] == 1 and numbers[x] != 1:
                heavy_partner[h] = PeriodicTable.Symbol ( numbers[x] )
    dyff_types = [ state.atomTypes[k] for k in state.atomTypeIndices ]
    classes = [ _h_class ( heavy_partner[i] ) if z == 1 else dyff_types[i]
                for i, z in enumerate ( numbers ) ]
    covered = { i: c for i, c in enumerate ( classes ) if ( table.get ( c ) or { } ).get ( "status" ) == "ok" }
    if not covered: return 0
    used = sorted ( set ( covered.values ( ) ) )
    scale14 = float ( getattr ( system.mmModel, "lennardJonesScale14", 0.5 ) )
    new_keys     = [ DYFF_G2LJ_PREFIX + c for c in used ]
    new_sigmas   = [ float ( table[c]["sigma_A"] ) for c in used ]
    new_epsilons = [ float ( table[c]["epsilon_kcal"] ) * 4.184 for c in used ]   # kcal/mol -> kJ/mol
    keys     = original_keys + new_keys
    epsilons = list ( lj["epsilons"] ) + new_epsilons
    sigmas   = list ( lj["sigmas"] )   + new_sigmas
    state.ljParameters   = LJParameterContainer.FromEpsilonSigma ( len ( keys ), epsilons, sigmas,
                                                                    analyticForm = lj["analyticForm"], parameterKeys = keys )
    state.ljParameters14 = LJParameterContainer.FromEpsilonSigma ( len ( keys ), [ scale14 * e for e in epsilons ], sigmas,
                                                                    analyticForm = lj["analyticForm"], parameterKeys = keys )
    index_of = { c: len ( original_keys ) + k for k, c in enumerate ( used ) }
    for i, c in covered.items ( ): state.ljTypeIndices[i] = index_of[c]
    return len ( covered )
