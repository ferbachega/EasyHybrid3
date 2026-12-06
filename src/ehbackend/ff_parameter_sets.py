#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: Parameter-set folder listing/validation shared by the OPLS and
#          CHARMM "Prepare <FF> System" windows (System > Force Field >
#          Define Force Field).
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
#      ehbackend.opls.prep.prepare_opls_system and ehbackend.charmm.prep.
#      prepare_charmm_system already accept any `parameter_set` that is
#      either a name under $PDYNAMO3_PARAMETERS/forceFields/<ff>/ or an
#      absolute folder path (parameter_set_path: os.path.isdir -> used as
#      is). This module only lists the built-in sets and validates a
#      user-picked folder, for the "Parameter set:" combobox (built-in sets
#      + "Import folder...") in prepare_opls_system.py / prepare_charmm_
#      system.py -- so a user can point at a pDynamo-format set they
#      extended by hand (e.g. with an externally parametrized ligand).
#

import os

# . Folders under forceFields/<ff>/ that hold scratch/source data rather
#   than a loadable MM sequence library -- skipped even though they have no
#   components/ sub-folder to rule them out by that check alone.
_SKIP = { "rawData", "out", "lennardJones", "bookSmallExamples", "tools", "__pycache__" }


def list_parameter_sets ( force_field ):
    """ [ ( name, absolute path ) ] for the built-in parameter-set folders
        under forceFields/<force_field>/ (pDynamo3's own, plus any the user
        already placed there by hand). A folder counts as a parameter set
        when it has atomTypes.yaml, same as MMAtomTyper.ReadData checks. """
    base = os.path.join ( os.getenv ( "PDYNAMO3_PARAMETERS" ) or "", "forceFields", force_field )
    sets = [ ]
    if os.path.isdir ( base ):
        for name in sorted ( os.listdir ( base ) ):
            if name in _SKIP: continue
            path = os.path.join ( base, name )
            if os.path.isfile ( os.path.join ( path, "atomTypes.yaml" ) ):
                sets.append ( ( name, path ) )
    return sets


def validate_parameter_set_folder ( path ):
    """ -> ( ok, message ). Mirrors what MMAtomTyper.ReadData actually reads
        from a parameter-set folder: atomTypes.yaml is required (both the
        CHARMM sequence-library style and the OPLS pattern style need it),
        and typing then needs either a components/ sub-folder (sequence
        library: CHARMM-style sets, matched by residue name/variant) or a
        patterns.yaml (connectivity-pattern typing: OPLS-style sets) -- a
        folder with neither would leave every atom untyped. The exact set
        of bonded/nonbonded parameter YAMLs alongside them differs per force
        field, and MMModel*.WithParameterSet fails with its own clear error
        if one of those is missing, so that part is not checked here. """
    if not path or not os.path.isdir ( path ):
        return False, "Not a folder: {}".format ( path )
    if not os.path.isfile ( os.path.join ( path, "atomTypes.yaml" ) ):
        return False, "No atomTypes.yaml: this does not look like a pDynamo parameter-set folder."
    has_components = os.path.isdir ( os.path.join ( path, "components" ) )
    has_patterns   = os.path.isfile ( os.path.join ( path, "patterns.yaml" ) )
    if not ( has_components or has_patterns ):
        return False, "No components/ sub-folder and no patterns.yaml: pDynamo would not be able to type any atom from this set."
    return True, "ok"
