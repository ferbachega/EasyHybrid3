#!/usr/bin/env python3
"""Writes the input files of the FENEB validation tutorial (inputs/):
the pDynamo systems as .pkl and the extra coordinates as .pkl and .xyz.

    PYTHONPATH=<EasyHybrid>/src/pdynamo3-eh python3 scripts/make_inputs.py

Sources (all inside the EasyHybrid folder):
  cyclohexane      examples/tutorials/05_neb_cyclohexane/cyclohexane_chair.mol (+ twistboat.xyz
                   for its ring-torsion targets only), DYFF dyff-1.0-eh
  ALAD AMBER       src/pdynamo3-eh/examples/addOns/pyFENEB/data/alad_vacuum/amber_tutorial/
                   (ALAD.prmtop and starting structures of the authors' FENEB tutorial,
                   github.com/MALBECC/feneb)
  ALAD OPLS        examples/pkl/bALA_eq_OPLS.pkl and the C7eq/C7ax frames of
                   examples/validation/feneb_estrin2023/01_alad_vacuum/
"""
import os
import sys
from pathlib import Path

import numpy

import pBabel
from pBabel            import AmberCrdFileReader, AmberTopologyFileReader, ExportTrajectory, ImportSystem
from pCore             import Clone, Pickle, Unpickle
from pMolecule.NBModel import NBModelFull
from pScientific       import PeriodicTable

TUTORIAL = Path(__file__).resolve().parents[1]
REPO     = TUTORIAL.parents[2]
sys.path.insert(0, str(REPO / "examples" / "validation" / "feneb_cyclohexane"))
from _common import BuildEndpointsAndBand, BuildSystem     # . cyclohexane system, endpoints and band

def WriteXYZ(path, system, coordinates3, title):
    with open(path, "w") as handle:
        handle.write("{}\n{}\n".format(len(system.atoms), title))
        for i, atom in enumerate(system.atoms):
            symbol = PeriodicTable.Symbol(atom.atomicNumber)
            handle.write("{:2s} {:14.8f} {:14.8f} {:14.8f}\n".format(symbol, *[coordinates3[i, k] for k in range(3)]))

def Save(folder, name, system, coordinates3, title):
    Pickle(str(folder / (name + ".pkl")), Clone(coordinates3))
    WriteXYZ(folder / (name + ".xyz"), system, coordinates3, title)

# . 1. Cyclohexane (DYFF). ---------------------------------------------------------------------
out = TUTORIAL / "inputs" / "cyclohexane"
system = BuildSystem()
chair, twistBoat, band = BuildEndpointsAndBand(system)          # . system is left at the chair
system.coordinates3 = Clone(chair)
Pickle(str(out / "cyclohexane_DYFF.pkl"), system)
Save(out, "chair", system, chair, "cyclohexane chair (DYFF minimum)")
Save(out, "twistboat", system, twistBoat, "cyclohexane twist-boat (DYFF minimum, chair labelling, superimposed on the chair)")
carrier = Clone(system)
trajectory = ExportTrajectory(str(out / "initial_band.ptGeo"), carrier, log=None)
trajectory.WriteHeader()
for c3 in band:
    trajectory.owner.coordinates3 = c3
    trajectory.WriteOwnerData()
trajectory.WriteFooter(); trajectory.Close()

# . 2. Alanine dipeptide, AMBER (the authors' tutorial). ---------------------------------------
out    = TUTORIAL / "inputs" / "alanine_dipeptide_amber"
amber  = REPO / "examples" / "validation" / "feneb_estrin2023" / "01_alad_vacuum" / "amber_tutorial"
system = AmberTopologyFileReader.PathToSystem(str(amber / "1-REACTANTS_ALAD.prmtop"), log=None)
system.label = "alanine dipeptide (AMBER, MALBECC FENEB tutorial)"
system.DefineNBModel(NBModelFull.WithDefaults())
c7eq = AmberCrdFileReader.PathToCoordinates3(str(amber / "1-REACTANTS_start_ALAD_r_1.rst7"), log=None)
c7ax = AmberCrdFileReader.PathToCoordinates3(str(amber / "2-PRODUCTS_start_ALAD_r_1.rst7"), log=None)
system.coordinates3 = Clone(c7eq)
Pickle(str(out / "ALAD_AMBER_vacuum.pkl"), system)
Save(out, "C7eq_start", system, c7eq, "alanine dipeptide C7eq, starting structure of the authors' tutorial")
Save(out, "C7ax_start", system, c7ax, "alanine dipeptide C7ax, starting structure of the authors' tutorial")

# . 3. Alanine dipeptide, OPLS. ------------------------------------------------------------------
out    = TUTORIAL / "inputs" / "alanine_dipeptide_opls"
system = ImportSystem(str(REPO / "examples" / "pkl" / "bALA_eq_OPLS.pkl"), log=None)
frames = REPO / "examples" / "validation" / "feneb_estrin2023" / "01_alad_vacuum"
c7eq, c7ax = Unpickle(str(frames / "c7eq_frame.pkl")), Unpickle(str(frames / "c7ax_frame.pkl"))
system.coordinates3 = Clone(c7eq)
Pickle(str(out / "ALAD_OPLS_vacuum.pkl"), system)
Save(out, "C7eq", system, c7eq, "alanine dipeptide C7eq (OPLS relaxed-scan minimum)")
Save(out, "C7ax", system, c7ax, "alanine dipeptide C7ax (OPLS relaxed-scan minimum)")
print("inputs written to", TUTORIAL / "inputs")
