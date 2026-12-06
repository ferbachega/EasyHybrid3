#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
#  EasyHybrid: Python interface for QC/MM and molecular simulations using pDynamo3
#  Module: DYFF-1.0-EH / DYFF-G2LJ-1.0 system preparation toolkit (EasyHybrid side)
#
#  Copyright 2022-2026 Fernando Bachega
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  Description (2026-11-25):
#      Thin wrapper around pdynamo.dyff_toolkit.prepare_system() (src/dyff-1.0eh, no
#      EasyHybrid dependency) adding the one thing that DOES live inside EasyHybrid:
#      the optional DYFF-G2LJ-1.0 non-bonded model (pdynamo.dyff_g2lj, src/ehbackend/,
#      a separate, independently versioned entity -- see that module's own docstring).
#      This is the function EasyHybrid's GUI code (session.py::define_MMModel,
#      main_window.py::_run_dyff_library) calls instead of each duplicating the
#      residue-library/xTB/model-building sequence inline.
#
#      Named differently from dyff_toolkit.py on purpose: both live under the same
#      merged `pdynamo` namespace package (src/ehbackend/ + src/dyff-1.0eh/pdynamo/), so a
#      same-named module in both directories would collide.


def prepare_system ( system, lj_model = "native", **kwargs ):
    """ pdynamo.dyff_toolkit.prepare_system(), plus the non-bonded model choice EasyHybrid
        itself adds: lj_model = "native" (default, dyff-1.0-eh's own UFF-derived LJ,
        polar hydrogens softened) or "g2lj" (DYFF-G2LJ-1.0, experimental -- see
        pdynamo.dyff_g2lj's own module docstring; water oxygens keep the TIP3P LJ either
        way). **kwargs: every other prepare_system() argument (parameter_set,
        type_overrides, high_spin_atoms, site_states, solvent, method, hessian,
        torsions, scan_torsions, total_charge, multiplicity, cm5_scale, ligand_charges,
        say, log_dir) -- see that function's own docstring.

        Returns the same report dict prepare_system() does, with "lj_model" set to the
        one actually used, and, when "g2lj": "n_g2lj" (atoms covered) and "g2lj_label"
        ("DYFF-G2LJ-<version>", read from the shipped table) added. Mutates `system` in
        place, same as prepare_system(). """
    from pdynamo.dyff_toolkit import prepare_system as prepare_base
    if lj_model not in ( "native", "g2lj" ):
        raise ValueError ( "lj_model must be native or g2lj, got {!r}.".format ( lj_model ) )
    report = prepare_base ( system, apply_native_lj = ( lj_model != "g2lj" ), **kwargs )
    report["lj_model"] = lj_model
    if lj_model == "g2lj":
        from pdynamo.dyff_edits import water_lj
        from ehbackend.dyff_g2lj import apply_dyff_g2lj, dyff_g2lj_label
        report["n_g2lj"] = apply_dyff_g2lj ( system )
        report["g2lj_label"] = dyff_g2lj_label ( )
        report["n_water"] = water_lj ( system )
    return report
